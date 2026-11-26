# The Ebla Early Bronze Age record

**Rule.** The record is Dataset S01 of Ialongo, Hermann & Rahmstorf 2021 (PNAS 118(27) e2105873118;
`ialongo_hermann_rahmstorf_2021_pnas_sd01_balance_weights.csv`) as released: the 73 rows of the site "Ebla EBA", group = site. S01
has no condition or identification column, and the states that Ascalone & Peyronel's catalogue (2006, MSAE VII) gives (pebbles Cat.
77-79, cylinders Cat. 61-65 "peso (?)", the fragment Cat. 4) are not S01 fields, so no row is removed. Result: **meso_eba_ebla 73
rows, 73 read**. Built by `../build_records.py`. The row-by-row match of these rows to the catalogue (catalogue number, printed
mass, condition, phase, page, Archi 1987 Table I) is `ebla_eb_catalogue_match_archi1987.csv`; its `decision` column records
whether Ascalone & Peyronel's quantitative tables count the row. It describes the record and does not select from it.
