# Roman Britain: inscribed weights (RIB II 2412)

**Source.** *The Roman Inscriptions of Britain* II, fasc. 2 (Frere & Tomlin eds., 1991), RIB 2412.5-119 "Inscribed steelyards, scale-pans and weights"; online edition https://romaninscriptionsofbritain.org/instrumentum/2412 , items https://romaninscriptionsofbritain.org/inscriptions/2412.N .
**Licence.** "The texts of RIB and the TEI XML from which they are derived are published under a Creative Commons Attribution 4.0 International License" (site Terms of Use, read 2026-11-09).
**Raw.** `raw/rib_2412_weights_scraped_all.csv`: the 115 weight entries (2412.5-119) scraped 2026-11-09 from the item pages (fields: Dimensions, Type of object, Material, Site, edition text). `online/`: the item pages
(`i<N>.html`), the introduction to 2412 (`intro.html`, `intro.txt`) and the fields read from them (`items.json`), downloaded 2026-11-21.
**Measured.** Mass (g, as given, mostly to 0.01 g; old imperial-unit conversions) of lead, bronze and stone weights from Roman Britain (1st-4th c. AD) bearing marks of denomination (dots = unciae, S = semis, numerals = librae/unciae). Listed by the editors in increasing weight except find groups (Charterhouse, Holditch, Melandra Castle, Templebrough).
**Claimed unit.** Roman libra 327.45 g (alternatively 325.5 g), uncia = 1/12 libra (27.3 g); a lighter "pound" of ~256 g suggested for 2412.93/94/119; editors note deviations up to ~10 %. Marks give the intended denomination of each piece.

| file | n |
|---|---|
| rib_roman_weights.csv | 104 (entries with a stated mass; columns mass, rib, type, material, site, marking, condition, dimensions) |

**Cleaning.** Mass = first "weight [(year)] X gm" in the Dimensions field. Left out, 11 of the 115: seven with no mass (2412.9-12, lost and never weighed; 2412.53, "weight not recorded"; 2412.60 and 2412.101, no weight in the dimensions) and four with only an approximate one (2412.74, "just under 3½ ounces"; 2412.109, "c. 907 gm"; 2412.115, "c. 1247 gm"; 2412.116, "c. 1928 gm"); checked against the item pages. `condition` holds damage notes where given (14 rows) (the three that state loss or breakage are left out of the record, below). Uninscribed 2412.5 kept (part of a set). The `marking` text is the RIB continuous edition (mapped to denominations in `denominations.csv`).

**Denominations (`denominations.csv`, read from the marks, coded against the RIB online item pages).** Columns: `mark` the code used; `shows` what the object
carries (the diplomatic text of the online edition); `editors` the editors' reading (their translation, or the continuous edition
where no translation is given) — the units in round brackets there, e.g. "II (librae)", "three dots (unciae)", are the editors'
expansion, not on the object. Codes: `uN` N unciae and `lN` N librae, only where the object states the unit (the uncia sign 𐆑, the
letters L / l(ibra), ΛΑ = λ(ίτρα) ά, P = p(ondo), DV = du(pondius), U(ncia)(?) on 2412.37); `?N` a bare numeral or N dots/punch-marks
with no stated unit, unciae or librae decided by mass (the one whose implied pound lies in 240-400 g; neither or both: left out);
`s` semis and `su` semuncia (the letter S, by mass as read by the editors); `sic` sicilicus (𐅀); `sept` septunx (S I). The four-dot
sign ⸬ of 2412.38 (editors: triens, "Four (unciae)") is coded `?4`. Left out: uninscribed pieces, symbols, names (2412.73), unclear
(2412.21-24, 27, 29, 47, 49, 55-57, 92, 103, 113). Of the 80 weights the rule keeps (implied pound 240-400 g), 55 have the unit
decided by mass and 25 carry it (unit sign, letter or a fraction sign S/𐅀/S I); wherever the editors give a unit, the mass decides
the same one. Used by reproduce/23_inscribed_pounds.py.

**The record.** `data/records/rib_roman_weights.csv` = the 104 entries above (a mass stated in `Dimensions`, the "c." estimates out) less the three whose item-page `Condition` field states loss or breakage: 2412.17 (55.40 g, "the loss of perhaps one-fifth"), 2412.93 (251.23 g, "parts of the rim broken away"), 2412.102 (401.10 g, "iron suspension-loop missing"): **101**, built by `data/build_records.py`.
