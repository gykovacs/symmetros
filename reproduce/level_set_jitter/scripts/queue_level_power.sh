#!/bin/bash
# The statistics paper's level and power studies, in order (each resumes where it stopped; partial results as they arrive):
#   1. the statistics demonstration (stats_demo.py)
#   2. level: the ten families at 30-3000 objects (03_level) and the dense families (31_dense), for every compared form
#   3. power: every level family with a planted system (33_power_families), for the gap-tree forms and the two cell sizes
cd "$(dirname "$0")"; P=${PROCESSES:-14}
run() { echo "== $* $(date '+%d %H:%M')"; python3 -W ignore "$@" --processes $P > "../results/log_$(echo "$*" | tr ' /"' '___' | cut -c1-80).txt" 2>&1; echo "   exit $? $(date '+%H:%M')"; }
run stats_demo.py
for v in "gap mirror" "gap dihedral" "gap permutation" "cells quarter octave" "cells 1 octave" "not blind"; do
  run run.py 03_level.py --variant "$v"
  run run.py 31_dense.py --variant "$v"
done
for v in "gap mirror" "gap dihedral" "gap permutation" "cells quarter octave" "cells 1 octave"; do
  run run.py 33_power_families.py --variant "$v"
done
echo "all done $(date '+%d %H:%M')"
