#!/bin/bash
# rslot.sh - Limits the number of concurrent R jobs (SK_RSLOTS).
# Part of the code for: Does tertiary education outweigh screening uptake in the district geography of Korean breast cancer care?. License: MIT.
N=${SK_RSLOTS:-3}; D=${TMPDIR:-.}/rslots_brca; mkdir -p "$D"
while :; do
  for i in $(seq 1 "$N"); do
    if mkdir "$D/s$i" 2>/dev/null; then
      echo $$ > "$D/s$i/pid"; trap 'rm -rf "$D/s'$i'"' EXIT INT TERM
      nice -n 10 "$@"; exit $?
    fi
    p=$(cat "$D/s$i/pid" 2>/dev/null); [ -n "$p" ] && ! kill -0 "$p" 2>/dev/null && rm -rf "$D/s$i"
  done
  sleep 5
done
