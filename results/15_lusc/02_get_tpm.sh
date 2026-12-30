#!/bin/sh
fid="$1"
out="tpm/$fid.tsv"
[ -s "$out" ] && exit 0
curl -sS --retry 3 --retry-delay 2 -m 300 "https://api.gdc.cancer.gov/data/$fid" 2>/dev/null \
  | awk -F'\t' -v id="$fid" '$1 ~ /^ENSG00000232442/ {print id"\t"$7}' > "$out"
