# Reproducing the papers

One folder a paper. Each holds the scripts that produce every number, table and figure of the paper (`scripts/`), the results they
saved (`results/`), and the tables and figures the manuscript includes (`output/`). The scripts run against the package in this
repository; each paper's results were produced with the package version named below, and a study refuses to resume from rows of
another version.

| folder | paper | package |
|---|---|---|
| [`ancient_measures/`](ancient_measures/) | Blind detection of unit systems in records of ancient measures | 1.8.0 |
| [`level_set_jitter/`](level_set_jitter/) | Level-set jitter: a conditional null for lattices in clustered point sets | 1.8.0 |

```bash
pip install -e ".[reproduce]"                  # from the root of this repository
pip install -r reproduce/requirements.txt      # the exact library versions the results were produced with (environment.txt)
```

The results of finished studies are committed as `<study>.json`; while a study runs it also writes `<study>.partial.jsonl` (not
committed). Every script writes only into its own paper's folder, except `ancient_measures/scripts/43_readme_leads.py`, which draws a
figure of this repository's README.
