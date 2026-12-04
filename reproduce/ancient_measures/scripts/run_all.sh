#!/bin/bash
# Every number, table and figure of the paper and its supplement, from the data (the declared form, Config(): level-set jitter, serial copies
# with 10 moves each; the declared line set lines.SETS['core']; the records built by symmetros/datasets/build_records.py in the package).  No seed studies.
# Every study writes its results as they arrive (results/*.partial.jsonl) and resumes where it stopped.
# usage: bash run_all.sh STAGE [--processes N]
#   check    the published records, first and further systems, at 199 copies (a check run; results moved to results/check199/)
#   read     the published records, first and further systems, at 1999 copies
#   power    level and power (199 copies) and the further step on simulated records
#   rest     every other study of the published records (1999 copies), then the tables and figures
#   all      read, power, rest, in this order (check is a separate smoke run: it moves its results aside)
# THE ORDER: read -> power -> rest.  rest reads the results of read (01_read) and power (21_record_facts reads the level of pattern
# jitter; 42_power_compare and 40_paper_figures read level, dense, power_families, copy_level, each with _pattern_jitter); it refuses to
# start while one of them is missing (each study resumes, so a stopped stage is simply run again).
# NOT RUN HERE: 12_cqa_reference.py (the jitter test against the published CQArchaeo code, a supplementary table) needs the external
# spreadsheet, which is not redistributable: python3 12_cqa_reference.py --data <the spreadsheet> (see README).
set -euo pipefail
cd "$(dirname "$0")"
STAGE="${1:?stage: check | read | power | rest | all}"; shift; ARGS=("$@")
run() { echo "== $* $(date '+%d %H:%M')"; python3 -W ignore "$@"; }
need() {                                                        # the results a stage reads: stop if one is missing
  local miss=()
  local suf=""; for a in "${ARGS[@]}"; do [ "$a" = "--quick" ] && suf="_quick"; done      # (a --quick run writes <name>_quick.json)
  for f in "$@"; do [ -f "../results/$f$suf.json" ] || miss+=("$f$suf"); done
  if [ ${#miss[@]} -gt 0 ]; then echo "stage $STAGE: missing results/${miss[*]/%/.json} -- run the earlier stages first (read, power)"; exit 2; fi
}
READ_OUT=(read)
POWER_OUT=(power_families power_families_pattern_jitter dense dense_pattern_jitter copy_level copy_level_pattern_jitter told written
           level level_bell level_ragged level_pattern_jitter systems)

stage_check() {
  run 01_read.py --quick "$@"                                   # a smoke run (19 copies, 3 records)
  run 01_read.py --B 199 --B_further 199 "$@"
  mkdir -p ../results/check199 && mv ../results/read.json ../results/read.partial.jsonl ../results/check199/
}
stage_read() {
  run 01_read.py "$@"                                           # 1999 copies, first and further systems
}
stage_power() {
  run 33_power_families.py "$@"                                 # power: every level family with a planted system, as drawn (Fig. 5b, S4)
  run 33_power_families.py --variant "pattern jitter" "$@"      # the same records, pattern jitter
  run 31_dense.py "$@"                                         # the level of the dense families (where pattern jitter freezes), this test
  run 31_dense.py --variant "pattern jitter" "$@"              # the same records, pattern jitter
  run 13_copy_level.py "$@"                                     # level: every record replaced by one of its own copies
  run 13_copy_level.py --variant "pattern jitter" "$@"
  run 18_told.py "$@"                                           # the quantogram tests told an expected unit, beside this test told the same
  run 15_written.py "$@"                                        # the condition of use: values written coarsely
  run 03_level.py "$@"                                          # level on generated records: robustness
  run 03_level.py --shape bell "$@"
  run 03_level.py --shape ragged --only "L6@900;mixed@900;RC@900;H2r@900" "$@"
  run 03_level.py --variant "pattern jitter" "$@"
  run 05_systems.py "$@"                                        # the further step on simulated records
}
stage_rest() {
  need "${READ_OUT[@]}" "${POWER_OUT[@]}"
  run 21_record_facts.py "$@"                                   # the descriptive numbers from the data
  run 19_scatter.py "$@"                                        # the scatter of weights about their denominations
  run 01_read.py --systems 1 --variant "pattern jitter" "$@"    # pattern jitter on the same records
  run 23_inscribed_pounds.py "$@"                               # Roman Britain: the pound the inscriptions imply
  run 02_stability.py "$@"                                      # other bin widths
  run 06_sensitivity.py "$@"                                    # one setting at a time
  run 07_levels.py "$@"                                         # regional series; the documented unit given
  run 09_placebo.py "$@"                                        # placebo line sets
  run 10_surrogates.py "$@"                                     # each record's own system-free surrogates
  run 11_carriers.py "$@"                                       # the lines that carry each reading
  run 16_mixtures.py "$@"                                       # a further system on mixtures of two published records
  run 08_baselines.py "$@"                                      # the four quantogram tests
  run 26_leads.py "$@"                                          # leads: the records split by fields of their sources
  run 27_unit_intervals.py "$@"                                 # the units named with their resampling intervals
  run 32_unit_coverage.py "$@"                                  # the calibration of the intervals' widening (coverage on planted units)
  run 42_power_compare.py                                       # the power grid of every test (the paper's comparisons)
  run 24_europe_published_sample.py                             # Europe on the published samples (Ialongo 2025; Lago et al. 2024)
  run 36_published_thresholds.py                                # the published thresholds of the shekel range (Ialongo 2025)
  run 35_agreement_chance.py                                    # the chance that random units agree with the documented ones
  run 41_paper_tables.py
  run 40_paper_figures.py
}

case "$STAGE" in
check) stage_check "$@";;
read)  stage_read "$@";;
power) stage_power "$@";;
rest)  stage_rest "$@";;
all)   stage_read "$@"; stage_power "$@"; stage_rest "$@";;
*) echo "unknown stage $STAGE"; exit 1;;
esac
python3 -W ignore - "$STAGE" <<'PY'                              # the provenance of the results: this repository's commit, the package's version and commit
import json, os, subprocess, sys, datetime
import symmetros
git = lambda *a, cwd=None: subprocess.run(['git', *a], capture_output=True, text=True, cwd=cwd).stdout.strip()
pkg = os.path.dirname(os.path.dirname(os.path.abspath(symmetros.__file__)))   # the package's checkout (empty fields for an installed release)
p = os.path.join('..', 'results', 'provenance.json'); P = json.load(open(p)) if os.path.exists(p) else {}
P[sys.argv[1]] = dict(commit=git('rev-parse', 'HEAD'), uncommitted_changes=bool(git('status', '--porcelain', '--', '..')), version=symmetros.__version__,
                      package_commit=git('rev-parse', 'HEAD', cwd=pkg), package_uncommitted_changes=bool(git('status', '--porcelain', cwd=pkg)),
                      finished=datetime.datetime.now().isoformat(timespec='minutes'))
json.dump(P, open(p, 'w'), indent=1)
PY
echo "== stage $STAGE done $(date '+%d %H:%M')"
