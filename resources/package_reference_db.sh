#!/usr/bin/env bash
# Package the reference database as a GitHub release file, so another
# machine (BLACKBOX) gets exactly this build with
# resources/fetch_reference_db.sh instead of rebuilding it, which would
# fetch a newer NCBI snapshot than the one the pipeline was validated
# against. Run once per database build, on the machine that holds it:
#
#   resources/package_reference_db.sh
#
# Writes resources/reference_db.sha256, the checksums of the database's
# files (commit it: downloads are checked against it), and
# resources/reference_db_release/coi_16s.tar.gz, which goes into the
# release named by config.yaml reference_db_release. A release rather than
# git itself: GitHub refuses files over 100 MB in git, while a release
# takes files of up to 2 GiB each.
set -euo pipefail
cd "$(dirname "$0")/.."

DBDIR="resources/reference_db"
NAME="coi_16s"  # makeblastdb -out name of the database (config.yaml reference_db)
MANIFEST="$PWD/resources/reference_db.sha256"
OUTDIR="resources/reference_db_release"
MAX_BYTES=2147483648  # GitHub's limit per release file (2 GiB)

die() { echo "$*" >&2; exit 1; }
TAG=$(sed -n 's/^reference_db_release:[[:space:]]*\([^[:space:]#]*\).*/\1/p' config/config.yaml)
[ -n "$TAG" ] || die "config/config.yaml sets no reference_db_release"
[ -f "$DBDIR/$NAME.njs" ] || die "no BLAST database $DBDIR/$NAME"
REPO=$(git remote get-url origin 2>/dev/null \
       | sed -E 's#^(https://github\.com/|git@github\.com:|ssh://git@github\.com/)##; s#\.git$##')

# The database's files: its FASTA and everything makeblastdb wrote for it.
files=()
for f in "$DBDIR/$NAME".*; do
    [ -f "$f" ] && files+=("$(basename "$f")")
done

if [ -f "$MANIFEST" ]; then
    echo "== checking $DBDIR against resources/reference_db.sha256 =="
    diff <(awk '{print $2}' "$MANIFEST" | sort) <(printf '%s\n' "${files[@]}" | sort) \
        || die "$DBDIR/$NAME.* are not the files in the manifest (<: manifest, >: here)"
    (cd "$DBDIR" && sha256sum --strict --quiet -c "$MANIFEST") \
        || die "$DBDIR differs from the manifest: a new build needs a new manifest and release tag"
else
    echo "== writing resources/reference_db.sha256 (${#files[@]} files) =="
    (cd "$DBDIR" && sha256sum "${files[@]}") > "$MANIFEST.tmp"
    mv "$MANIFEST.tmp" "$MANIFEST"
fi

mkdir -p "$OUTDIR"
ARCHIVE="$OUTDIR/$NAME.tar.gz"
echo "== packing ${#files[@]} files into $ARCHIVE =="
tar -C "$DBDIR" --sort=name --owner=0 --group=0 --numeric-owner \
    -czf "$ARCHIVE.tmp" "${files[@]}"
mv "$ARCHIVE.tmp" "$ARCHIVE"
size=$(stat -c %s "$ARCHIVE")
[ "$size" -lt "$MAX_BYTES" ] || die "$ARCHIVE is $size bytes, over GitHub's 2 GiB per file: split it"

read -r n_seqs built < <(python3 -c 'import json, sys
d = json.load(open(sys.argv[1]))
print(d["number-of-sequences"], d["last-updated"][:10])' "$DBDIR/$NAME.njs")

cat <<EOF
== done: $ARCHIVE ($(numfmt --to=iec "$size")) ==
To publish it (needs your GitHub login):
  1. Commit resources/reference_db.sha256 and push main.
  2. Open https://github.com/$REPO/releases/new
       tag:   $TAG (create it on publish, target main)
       title: Reference database $TAG
       notes: BLAST database $NAME, $n_seqs records, built $built (config.yaml
              reference_db). Get it with resources/fetch_reference_db.sh.
     Attach $ARCHIVE and publish the release.
  3. On the other machine: resources/fetch_reference_db.sh
EOF
