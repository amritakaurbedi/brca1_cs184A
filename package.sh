#!/usr/bin/env bash
# Build project.zip for Canvas submission.
#
# Copies from an explicit whitelist rather than copying the tree and deleting,
# so nothing untracked, cached or oversized can ride along. In particular the
# 79 MB chr17 FASTA under data/raw/genome/ is never named here.
#
# Usage:  bash package.sh

set -euo pipefail

STAGE=project
ZIP=project.zip
DATA_BUDGET_MB=5

rm -rf "$STAGE" "$ZIP"
mkdir -p "$STAGE"

# --- top level -------------------------------------------------------------
for f in README.md requirements.txt project.ipynb project.html; do
    [[ -f $f ]] || { echo "MISSING: $f" >&2; exit 1; }
    cp "$f" "$STAGE/"
done

# --- code ------------------------------------------------------------------
mkdir -p "$STAGE/src" "$STAGE/tests"
cp src/*.py "$STAGE/src/"
cp tests/*.py "$STAGE/tests/"

# --- data (genome deliberately excluded) -----------------------------------
mkdir -p "$STAGE/data/raw" "$STAGE/data/interim" "$STAGE/data/processed"
cp data/README.md             "$STAGE/data/"
cp data/raw/*.xlsx            "$STAGE/data/raw/"
cp data/raw/*.csv             "$STAGE/data/raw/"
cp data/raw/*.tsv             "$STAGE/data/raw/"
cp data/interim/*.csv         "$STAGE/data/interim/"
cp data/interim/*.vcf         "$STAGE/data/interim/"
cp data/processed/*.csv       "$STAGE/data/processed/"

# --- results (the notebook reads the bootstrap tables and figures) ---------
mkdir -p "$STAGE/results/tables" "$STAGE/results/figures"
cp results/tables/*.csv       "$STAGE/results/tables/"
cp results/figures/*.png      "$STAGE/results/figures/"

# --- checks ----------------------------------------------------------------
if find "$STAGE" -name '*.fa' -o -name '*.fa.fai' -o -name '*.fa.gz' | grep -q .; then
    echo "FAIL: a FASTA got into the bundle" >&2; exit 1
fi

DATA_KB=$(du -sk "$STAGE/data" | cut -f1)
printf 'data/    %5.1f MB  (budget %d MB)\n' "$(echo "$DATA_KB/1024" | bc -l)" "$DATA_BUDGET_MB"
if (( DATA_KB > DATA_BUDGET_MB * 1024 )); then
    echo "FAIL: data/ is over the ${DATA_BUDGET_MB} MB budget" >&2; exit 1
fi

# --- zip -------------------------------------------------------------------
zip -qr "$ZIP" "$STAGE" -x '*.DS_Store' -x '*__pycache__*' -x '*.ipynb_checkpoints*'

printf 'results/ %5.1f MB\n' "$(echo "$(du -sk "$STAGE/results" | cut -f1)/1024" | bc -l)"
printf '%s     %5.1f MB, %s files\n' "$ZIP" \
    "$(echo "$(du -sk "$ZIP" | cut -f1)/1024" | bc -l)" \
    "$(unzip -l "$ZIP" | tail -1 | awk '{print $2}')"
echo
unzip -l "$ZIP" | awk 'NR>3 && NF>3 {print $4}' | sed '/\/$/d' | sort
