# Early Bronze Age rings, ribs and axe blades (Central Europe)

**Source.** Kuijpers, M. H. G. & Popa, C. N. (2021). The origins of money: calculation of similarity indexes demonstrates the earliest development of commodity money in prehistoric Central Europe. *PLOS ONE* 16(1), e0240462. doi:10.1371/journal.pone.0240462. Data: S2 Appendix, "All rings, ribs and axe blades used for the analysis", doi:10.1371/journal.pone.0240462.s002 (XLSX).
**Licence.** CC BY 4.0 (PLOS ONE).
**Download.** https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0240462.s002&type=supplementary -> `raw/kuijpers_popa_2021_S2.xlsx` (downloaded 2026-11-09).
**Measured.** Mass in grams of complete(?) ring ingots (Ösenringe), rib ingots (Rippenbarren) and axe blades from EBA hoards (c. 2150-1700 BC), Germany, Austria, Czechia, Poland etc. Values from the literature (Lenerz-de Wilde documentation, Kienlin 2008, ...) and own measurements; mostly to 0.1 g, many to 1 g or 5 g (axes).
**Claimed unit.** Not a unit with fractions: the paper claims a mass *standard* — 70 % of rings indistinguishable (Weber fraction) from 195.5 g; ribs and axe blades less standardised. Lenerz-de Wilde (1995) earlier argued for a ~ 192-200 g ring standard. The claim is of one standard (one hump), not of multiples and fractions.

| file | n | content |
|---|---|---|
| bronze_rings_ribs.csv | 4419 | mass, group (= find location/hoard), type (Ring/Rib) |
| bronze_rings.csv | 2639 | rings only |
| bronze_ribs.csv | 1780 | ribs only |
| bronze_axe_blades.csv | 999 | mass, group (= hoard), type (axe type) — sheet "Axe blades" (column spelled "Weigth (g)" in the source) |

**Cleaning.** Parsed with pandas; columns renamed only; no rows dropped (no missing masses). The source does not flag fragments in the ring/rib sheet; the paper says incomplete objects were excluded from the analysis.
**Independence.** No object in common with the other records (the European record holds Middle and Late Bronze Age balance weights).
