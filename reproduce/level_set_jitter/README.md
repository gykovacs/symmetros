# Level-set jitter: a conditional null for lattices in clustered point sets: reproduction

The scripts that produce every number, table and figure of the paper, the results they saved, and the tables and figures they write.
The manuscript itself is not part of this repository.

| folder | content |
|---|---|
| `scripts/` | `tables.py` (every table and quoted number, into `results/sim_numbers.json`), `figures.py`, `size_adjusted.py`, `records_table.py`; the studies `compare_nulls.py`, `stats_demo.py`, `adversarial.py`, `pj_scaled.py`, `fibre.py`, `blind.py`, `timing.py`; `run.py` (a study of `../ancient_measures/scripts/` under one of the compared forms); `queue_level_power.sh` and `readings.sh` (every such run, in order) |
| `results/` | what the scripts saved |
| `output/` | the tables (`tab_*.tex`) and figures (`figures/`) the paper includes |

The level, dense, power and reading studies under the declared form and pattern jitter are those of `../ancient_measures/`
(`01_read.py`, `03_level.py`, `31_dense.py`, `33_power_families.py`); `tables.py`, `size_adjusted.py` and `records_table.py` read
their results there, and `run.py` runs the same scripts under the other forms.

## Reproducing

From the root of this repository, after `pip install -e ".[reproduce]" && pip install -r reproduce/requirements.txt`:

```bash
cd reproduce/level_set_jitter/scripts
python size_adjusted.py && python tables.py      # tables and numbers from the saved results (seconds)
python records_table.py && python figures.py     # the table of published records; the figures (byte for byte)
```

Rerunning a study from scratch (for example `python run.py 03_level.py --variant "gap dihedral"`, or `python adversarial.py`) takes
minutes to hours on a multi-core machine; every study writes its results as they arrive and resumes where it stopped.
