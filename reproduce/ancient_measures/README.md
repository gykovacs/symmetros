# Blind detection of unit systems in records of ancient measures: reproduction

The scripts that produce every number, table and figure of the paper and its supplement, the results they saved, and the tables and
figures they write. The manuscript itself is not part of this repository.

| folder | content |
|---|---|
| `scripts/` | one script per result; `run_all.sh` runs them in order |
| `results/` | what the scripts saved (one `<study>.json` a study) |
| `output/` | the tables (`tab_*.tex`) and figures (`figures/`) the paper and its supplement include |

## Setup

From the root of this repository:

```bash
pip install -e ".[reproduce]" && pip install -r reproduce/requirements.txt   # the package and the exact library versions of the results
pytest reproduce/ancient_measures/scripts/test_reproduce.py                    # the scripts' own helper
```

## Reproducing

The tables and figures from the saved results (about ten minutes):

```bash
cd reproduce/ancient_measures/scripts
python 41_paper_tables.py && python 40_paper_figures.py      # -> ../output/
```

Every study from scratch:

```bash
bash run_all.sh check      # the published records at 199 copies (a check run)
bash run_all.sh read       # the published records at 1999 copies, first and further systems
bash run_all.sh power      # level and power (199 copies), the further step on simulated records
bash run_all.sh rest       # every other study, the tables and the figures (needs read and power)
bash run_all.sh all        # read, power, rest, in this order
```

Each study writes `results/<study>.partial.jsonl` as results arrive and `results/<study>.json` at the end; run again, it continues where
it stopped. Every row carries the study's signature (the package version, the form of the method and the script's settings), and a
study refuses to resume from rows of another signature. Each stage records the commit and the package version in
`results/provenance.json`. Wall times on a 16-core machine with 15 processes: the published records about 50 min, level 1.5 h, the
power families 2.1 h, the dense families more than 1 h, the quantogram tests on every record about 9 h. Simulated records are fixed
functions of (family, record number), and every seed is a fixed function of the record.

| script | result |
|---|---|
| 01_read | the systems of each record, first and further |
| 02_stability · 06_sensitivity | other bin widths; one setting at a time (line sets, cells, the unit grid, where the grid starts) |
| 03_level · 13_copy_level | level on generated records and on records replaced by one of their own copies |
| 05_systems · 16_mixtures | the further step on simulated records and on mixtures of two published records |
| 07_levels | the region's own lines; the documented unit given |
| 08_baselines · 18_told | the four quantogram tests on the same records, blind on every mass; near an expected unit on simulated records |
| 09_placebo · 10_surrogates · 11_carriers | placebo line sets; each record's own surrogates; the lines that carry each reading |
| 15_written · 19_scatter · 21_record_facts | coarsely written values; the scatter of weights; descriptive numbers |
| 23_inscribed_pounds · 24_europe_published_sample | Roman Britain's inscribed pound; Bronze Age Europe on the published samples |
| 26_leads · 27_unit_intervals · 32_unit_coverage | records read in parts; the units with their intervals; the calibration of the intervals' widening |
| 31_dense | the level of the dense families (a dense bulk with a tail of heavier piles), where pattern jitter freezes |
| 33_power_families · 42_power_compare | power: every level family with a planted system, as drawn; the power grid of every test |
| 35_agreement_chance · 36_published_thresholds | the chance that random units agree with the documented ones; the published Monte Carlo thresholds of the European shekel range |
| 40_paper_figures · 41_paper_tables | the figures and tables of the paper |
| 43_readme_leads | the package README's figure of the records read in parts |
| 12_cqa_reference | the jitter test against the published CQArchaeo code: not run by `run_all.sh`; needs Lago's code (`--ref`, or put it in `reference/lago_nhb_repo/` here) and the spreadsheet (`--data`), neither redistributed |
