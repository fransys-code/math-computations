#!/bin/bash
# Second computation of the sides N <= B: exact modular arithmetic, own graph generator (no plantri). Needs AVX-512.
# usage: ./run.sh WORKDIR [K=25] [B=832] [THREADS=8]     (K between 9 and 25)
# Resumable: finished parts are kept in WORKDIR.
set -euo pipefail
D="$1"; K="${2:-25}"; B="${3:-832}"; TH="${4:-8}"; HERE="$(dirname "$(readlink -f "$0")")"
[ "$K" -ge 9 ] && [ "$K" -le 25 ] || { echo "K must be between 9 and 25"; exit 1; }
[ "$B" -le 832 ] || { echo "B must be at most 832"; exit 1; }
mkdir -p "$D/g"
g++ -O3 -march=native -std=c++17 -fopenmp -w -o "$D/graphs3c" "$HERE/graphs3c.cpp"
g++ -O3 -march=native -std=c++17 -fopenmp -w -o "$D/modp" "$HERE/modp.cpp"
[ -e "$D/g/done$((K+1))" ] || { "$D/graphs3c" $((K+1)) "$D/g" "$TH"; touch "$D/g/done$((K+1))"; }
"$D/modp" "$K" "$TH" "$B" "$D/g" "$D/lists"
for k in $(seq 1 "$K"); do s=$(sort -n "$D/lists/S$k.txt" | xargs); echo "$k:${s:+ $s}"; done > "$D/sides_by_order.txt"
echo "written: $D/sides_by_order.txt"
