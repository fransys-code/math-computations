#!/bin/bash
# Sizes N <= B of the squares that can be cut into exactly k squares (gcd 1), for every k <= K.
# usage: ./run.sh PLANTRI_BINARY WORKDIR [K=25] [B=832] [THREADS=8]     (K between 9 and 25)
# Resumable: finished parts are kept in WORKDIR/part.
set -euo pipefail
PL="$1"; D="$2"; K="${3:-25}"; B="${4:-832}"; TH="${5:-8}"; HERE="$(dirname "$(readlink -f "$0")")"
[ "$K" -ge 9 ] && [ "$K" -le 25 ] || { echo "K must be between 9 and 25"; exit 1; }
mkdir -p "$D/g" "$D/P" "$D/part"; D="$(readlink -f "$D")"
g++ -O3 -march=native -std=c++17 -fopenmp -o "$D/perk" "$HERE/perk.cpp"
# 3-connected planar graphs with m edges and n vertices, n <= number of faces (duals are added by perk)
for m in $(seq 6 $((K+1))); do for n in $(seq $(((m+8)/3)) $((m/2+1))); do
  [ -e "$D/g/m${m}_n$n.pc" ] || { "$PL" -p -e$m $n "$D/g/tmp" 2> "$D/g/m${m}_n$n.log"; mv "$D/g/tmp" "$D/g/m${m}_n$n.pc"; }
done; done
F=$((K-4))
for j in $(seq 1 $F); do [ -e "$D/P/P$j.txt" ] || "$D/perk" gen $j $TH $B "$D" 1 1; done          # all rectangles
tg(){ [ -e "$D/TG_k$1_$2_$3.txt" ] || "$D/perk" tg $1 $TH $B "$D" 1 1 $2 $3; }                     # rectangles of ratio p/q
for r in "1 1" "1 2" "2 1" "1 3" "3 1" "2 3" "3 2"; do tg $((K-3)) $r; done
python3 "$HERE/make_partial.py" "$D" $((K-3)) 1/1 1/2 2/1 1/3 3/1 2/3 3/2
for r in "1 2" "2 1"; do tg $((K-2)) $r; done
python3 "$HERE/make_partial.py" "$D" $((K-2)) 1/2 2/1
for k in $(seq $((K-3)) $K); do [ -e "$D/S$k.txt" ] || "$D/perk" sq $k $TH $B "$D" 1 1; done        # squares
for k in $(seq 1 $K); do
  if [ $k -le $F ]; then s=$(awk '$1==$2{print $1}' "$D/P/P$k.txt" | sort -n | xargs); else s=$(awk '{print $1}' "$D/S$k.txt" | sort -n | xargs); fi
  echo "$k:${s:+ $s}"
done > "$D/sides_by_order.txt"
echo "written: $D/sides_by_order.txt"
