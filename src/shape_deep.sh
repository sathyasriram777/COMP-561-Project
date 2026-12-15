#!/bin/sh
# Stage 7, Deep DNAshape. Runs from src/.venv, which pins numpy < 1.24 and
# tensorflow < 2.16 because deepDNAshape needs them.
# Usage: sh src/shape_deep.sh <windows.fa> <output dir>
#
# Do NOT use --output: with headerless input it writes one line of comma
# separated values instead of one line per sequence.
set -eu

FASTA="$1"
OUTDIR="$2"
VENV="$(dirname "$0")/.venv/bin/deepDNAshape"
LAYER=7

mkdir -p "$OUTDIR"
for FEATURE in MGW ProT Roll HelT; do
    echo "deepDNAshape $FEATURE layer $LAYER"
    "$VENV" --file "$FASTA" --feature "$FEATURE" --layer "$LAYER" \
        > "$OUTDIR/deep_$FEATURE.txt" 2> "$OUTDIR/deep_$FEATURE.err"
done
