#!/bin/bash
cd "$(dirname "$0")"
for p in part1 part2 part3 part4 part5 part6 part7_boundcases part8 part9 part10 part11 part12 part13 part15 part16_traces; do
  echo "=== $p $(date +%T)"; python3 $p.py > logs/$p.log 2>&1 || { echo "FAILED $p"; tail -20 logs/$p.log; exit 1; }
done
echo "=== done $(date +%T)"
