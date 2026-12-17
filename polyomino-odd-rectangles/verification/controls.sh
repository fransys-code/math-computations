#!/bin/bash
D="$(dirname "$(readlink -f "$0")")"
OI="$D/../search/oi"
T="$(mktemp -d)"
fail=0
ctl() {
  "$OI" "$1" 0 1 "$2" "$T/c.hits" > /dev/null 2>&1
  if grep -q "\"k\":$2,\"a\":$3,\"b\":$4,\"shape\":\[$5\]" "$T/c.hits" && python3 "$D/verify_tilings.py" "$T/c.hits" > "$T/v.txt"; then
    echo "CONTROL OK   : $6"
  else
    echo "CONTROL FAIL : $6"; fail=1
  fi
}
ctl 3 15 5 9 '"#.","##"' "L-tromino, 15 copies, 5x9"
ctl 5 21 7 15 '"##.","###"' "P-pentomino, 21 copies, 7x15"
ctl 5 10 5 10 '".#..","####"' "Y-pentomino, 10 copies, 5x10"
ctl 4 2 2 4 '"#..","###"' "L-tetromino, 2 copies, 2x4"
"$OI" 12 0 1 5,7,9 "$T/a.hits" > "$T/a.json"
tot=0; fx=0
for t in 0 1 2 3 4 5 6; do
  "$OI" 12 $t 7 5,7,9 "$T/b$t.hits" > "$T/b$t.json"
  tot=$((tot + $(grep -o '"free":[0-9]*' "$T/b$t.json" | cut -d: -f2)))
  fx=$((fx + $(grep -o '"triples":[0-9]*' "$T/b$t.json" | cut -d: -f2)))
done
if [ "$tot" = "63600" ] && [ "$fx" = "$(grep -o '"triples":[0-9]*' "$T/a.json" | cut -d: -f2)" ]; then
  echo "CONTROL OK   : split into 7 tasks = single run (n=12, 63600 free shapes)"
else
  echo "CONTROL FAIL : task split (n=12) free=$tot"; fail=1
fi
rm -rf "$T"
exit $fail
