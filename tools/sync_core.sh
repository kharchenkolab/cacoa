#!/usr/bin/env bash
# Copies the core (core/include, core/src) into r/src/core so that the R package is self-contained for R CMD build and CRAN.
# r/src/core is never committed (.gitignore). Usage: bash tools/sync_core.sh   (from anywhere); then R CMD build r
set -e
here=$(cd "$(dirname "$0")/.." && pwd)
rm -rf "$here/r/src/core"
mkdir -p "$here/r/src/core"
cp -r "$here/core/include" "$here/core/src" "$here/r/src/core/"
echo "core copied into r/src/core ($(ls "$here/r/src/core/src" | wc -l) source files)"
