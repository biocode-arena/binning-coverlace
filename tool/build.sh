#!/bin/sh
# Build the native helper library for Coverlace.
set -e
here=$(cd "$(dirname "$0")" && pwd)
cc=${CC:-gcc}
"$cc" -O3 -std=c11 -fPIC -shared -funroll-loops -ffast-math \
      -o "$here/libbincore.so" "$here/bincore.c" -lpthread -lm
echo "built $here/libbincore.so"
