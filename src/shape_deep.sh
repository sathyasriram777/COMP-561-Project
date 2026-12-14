#!/bin/sh
# Stage 7, Deep DNAshape.
# Usage: sh src/shape_deep.sh <windows.fa> <output dir>
#
# Runs from src/.venv, which pins numpy below 1.24 and tensorflow below 2.16
# because deepDNAshape needs them. Nothing else is installed there.
#
# FASTA input with stdout redirected. Do NOT use --output: with headerless
# input it writes a single line of comma separated values instead of one line
# per sequence. INSTRUCTIONS.md stage 7.
#
# --layer 7 is fixed. A sweep across layers is out of scope unless asked for
# as a labelled sensitivity check.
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
