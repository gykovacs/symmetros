#!/bin/bash
# the published records under every form this paper compares (first system, 1999 copies) -> ../results/read_<form>.json
cd "$(dirname "$0")"
for v in "gap mirror" "gap dihedral" "gap permutation" "cells quarter octave" "cells 1 octave" "not blind" "one move"; do
  echo "== $v $(date +%H:%M)"; python3 -W ignore run.py 01_read.py --systems 1 --variant "$v" --processes 14 > "../results/log_read_$(echo "$v" | tr " /" "__").txt" 2>&1; echo "   exit $?"
done
echo "done $(date +%H:%M)"
