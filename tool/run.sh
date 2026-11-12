#!/bin/sh
# Coverlace -- metagenome contig binner
# usage: run.sh <contigs.fna> <depth.tsv> <bams_manifest|-> <out.tsv> <threads>
set -e
here=$(cd "$(dirname "$0")" && pwd)

if [ ! -f "$here/libbincore.so" ]; then
    sh "$here/build.sh" >&2 || true
fi

threads=${5:-8}
export OMP_NUM_THREADS="$threads"
export OPENBLAS_NUM_THREADS="$threads"
export MKL_NUM_THREADS="$threads"
export NUMEXPR_NUM_THREADS="$threads"
export VECLIB_MAXIMUM_THREADS="$threads"

py=python3
command -v python3 >/dev/null 2>&1 || py=python

exec "$py" -I -u "$here/coverlace.py" "$1" "$2" "$3" "$4" "$threads"
