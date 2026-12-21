#!/usr/bin/env bash
# Fetch the reference database from this repository's GitHub release
# (made by resources/package_reference_db.sh) into resources/reference_db/,
# so every machine searches exactly the build the pipeline was validated
# against:
#
#   resources/fetch_reference_db.sh
#
# The release is config.yaml reference_db_release. Every file is checked
# against resources/reference_db.sha256 (tracked in git) before it goes
# in place, and nothing already in resources/reference_db/ is overwritten.
# An interrupted download resumes when run again. Needs curl, tar, gzip
# and sha256sum; downloads about 0.5 GB and needs about 4 GB of free disk
# while it runs.
set -euo pipefail
cd "$(dirname "$0")/.."

DEST="${REFDB_DIR:-resources/reference_db}"  # override for tests only
NAME="coi_16s"  # makeblastdb -out name of the database (config.yaml reference_db)
MANIFEST="$PWD/resources/reference_db.sha256"
WORK="${DEST}_download"

die() { echo "$*" >&2; exit 1; }
[ -f "$MANIFEST" ] || die "no resources/reference_db.sha256"
TAG=$(sed -n 's/^reference_db_release:[[:space:]]*\([^[:space:]#]*\).*/\1/p' config/config.yaml)
[ -n "$TAG" ] || die "config/config.yaml sets no reference_db_release"
REPO="${REFDB_REPO:-$(git remote get-url origin 2>/dev/null \
       | sed -E 's#^(https://github\.com/|git@github\.com:|ssh://git@github\.com/)##; s#\.git$##')}"
[ -n "$REPO" ] || die "can't tell which GitHub repository to fetch from: set REFDB_REPO=owner/name"
URL="${REFDB_URL:-https://github.com/$REPO/releases/download/$TAG/$NAME.tar.gz}"  # override for tests only
mapfile -t names < <(awk '{print $2}' "$MANIFEST" | sort)

# Already there? Then only check it; never overwrite another database.
present=0
for f in "${names[@]}"; do
    [ -e "$DEST/$f" ] && present=$((present + 1))
done
if [ "$present" -eq "${#names[@]}" ]; then
    echo "== $DEST already holds the database: checking it =="
    (cd "$DEST" && sha256sum --strict --quiet -c "$MANIFEST") \
        || die "$DEST holds a different database (files above). Move it aside and run again."
    echo "== all ${#names[@]} files match resources/reference_db.sha256: nothing to do =="
    exit 0
elif [ "$present" -gt 0 ]; then
    die "$DEST holds $present of the database's ${#names[@]} files. Move them aside and run again."
fi

mkdir -p "$WORK"
ARCHIVE="$WORK/$NAME.tar.gz"
if [ -s "$ARCHIVE" ] && tar -tzf "$ARCHIVE" > "$WORK/members" 2>/dev/null; then
    echo "== $ARCHIVE is already complete =="
else
    echo "== downloading $URL =="
    rc=0
    curl -fL --retry 5 --retry-delay 10 -C - -o "$ARCHIVE" "$URL" || rc=$?
    if [ "$rc" -eq 22 ]; then  # an HTTP error: no such file, or nothing left to resume
        die "the download was refused (error above): is release $TAG published with $NAME.tar.gz?" \
            "If $ARCHIVE had downloaded completely before, delete it and run again."
    elif [ "$rc" -ne 0 ]; then
        die "download interrupted: run again to resume"
    fi
    tar -tzf "$ARCHIVE" > "$WORK/members" \
        || { rm -f "$ARCHIVE"; die "the download is damaged and was deleted: run again"; }
fi
sort "$WORK/members" | diff -q - <(printf '%s\n' "${names[@]}") > /dev/null \
    || die "$ARCHIVE does not hold exactly the files listed in resources/reference_db.sha256"

echo "== unpacking and checking ${#names[@]} files =="
rm -rf "$WORK/unpacked"
mkdir "$WORK/unpacked"
tar -xzf "$ARCHIVE" -C "$WORK/unpacked" --no-same-owner
(cd "$WORK/unpacked" && sha256sum --strict --quiet -c "$MANIFEST") \
    || die "unpacked files differ from resources/reference_db.sha256 (above): delete $WORK and run again"
mkdir -p "$DEST"
for f in "${names[@]}"; do
    mv "$WORK/unpacked/$f" "$DEST/$f"
done
rm -rf "$WORK"
echo "== done: $DEST/$NAME, every file checked against resources/reference_db.sha256 =="
