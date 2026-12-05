#!/bin/bash
cd "$(dirname "$0")"
for p in part1 part2 part3 part4 part5 part6 part7_boundcases part8 part9 part10 part11 part12 part13 part15 part16_traces; do
  echo "=== $p $(date +%T)"; python3 $p.py > logs/$p.log 2>&1 || { echo "FAILED $p"; tail -20 logs/$p.log; exit 1; }
done
python3 make_figs.py > logs/make_figs.log 2>&1
python3 part32_fig_fault_demo.py > logs/part32.log 2>&1   # figure 6 of the paper (replaces the older demo of make_figs.py)
echo "=== done $(date +%T)"
