#!/bin/sh
set -e
here="$(dirname "$0")"
python3 "$here/verify.py" "$here/../results/maxima.json" "$here"/../results/cells/group*.json "$here/controls.json"
