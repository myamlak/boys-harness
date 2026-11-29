#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
: "${BOYS_ROOT:?set BOYS_ROOT to a boys checkout at v5.3.2}"
CERT_HARNESS_CELLS="$here/harness_cells_pair.csv" \
BOYS_ROOT="$BOYS_ROOT" \
python -I "$here/certify_cells.py"
