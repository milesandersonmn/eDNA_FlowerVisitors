#!/usr/bin/env bash
# Compare this machine's OTU files (results/otus/) with the ones the
# pipeline produced on the workstation it was validated on, listed in
# resources/workstation_otus.tsv (checksum, OTUs and reads per file) for
# barcodes 53, 71, 79, 86 and 93:
#
#   resources/compare_otus.sh        # every listed barcode
#   resources/compare_otus.sh 93     # only these barcodes
#
# "same" means byte-identical. Otherwise it prints the OTU and read counts
# here and on the workstation: equal counts with a different checksum mean
# small sequence differences, other counts a different clustering. Exits 1
# if any file differs or is missing.
set -euo pipefail
cd "$(dirname "$0")/.."

LIST="resources/workstation_otus.tsv"
pattern="^results/otus/"
[ $# -gt 0 ] && pattern="^results/otus/($(IFS='|'; echo "$*"))/"

same=0; differ=0; missing=0
while IFS=$'\t' read -r file md5 otus reads; do
    if [ ! -f "$file" ]; then
        echo "MISSING  $file"
        missing=$((missing + 1))
    elif [ "$(md5sum < "$file" | cut -d' ' -f1)" = "$md5" ]; then
        same=$((same + 1))
    else
        read -r n s < <(awk -F'size=' '/^>/ {n++; s += $2} END {printf "%d %d\n", n, s}' "$file")
        echo "DIFFERS  $file: $n OTUs, $s reads here; $otus OTUs, $reads reads on the workstation"
        differ=$((differ + 1))
    fi
done < <(tail -n +2 "$LIST" | grep -E "$pattern" || true)

total=$((same + differ + missing))
[ "$total" -gt 0 ] || { echo "no files listed for: ${*:-any barcode}" >&2; exit 1; }
echo "$total files: $same same, $differ different, $missing missing"
[ $((differ + missing)) -eq 0 ]
