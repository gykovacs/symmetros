# The inset_weights record

**Rule.** The record is the ADS catalogue of Hadley, Richards, Randerson & Hiett 2025 (doi:10.5284/1144245, CC BY 4.0;
`hadley_etal_2025_inset_lead_weights_catalogue_ads.csv`, 392 rows): every row with a mass in `Weight (g)`, catalogue order. The
catalogue has no condition or identification field ("filled", "unclear" are `Type` values), and its scope is Britain and Ireland, so
its `County or broad area` column is not cut (the England set of Hadley et al. 2026 is their analysis, not the table's). Result:
**340 rows, 340 read** (England 238, unknown find-spot 35, Ireland 43, Northern Ireland 7, Scotland 10, Wales 6, Isle of Man 1).
Built by `../build_records.py`.
