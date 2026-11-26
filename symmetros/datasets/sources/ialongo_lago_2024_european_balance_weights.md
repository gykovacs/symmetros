# The European record: balance weights of Ialongo & Lago 2024 / Ialongo 2025

Source: Ialongo, N. & Lago, G. (2024). Consumption patterns in prehistoric Europe are consistent with modern economic
behaviour. *Nature Human Behaviour* 8, 1660-1675, doi:10.1038/s41562-024-01926-4, Supplementary Data 2
(`41562_2024_1926_MOESM4_ESM.xlsx`, sheet `Sheet1`; the same 714 rows are sheet `SI_02_WeightsDB` of Supplementary Data 1).
It is the database of Ialongo, N. (2025), *Weights and Balances in Bronze Age Europe* (Weight and Value 4, Georg Olms;
doi:10.5771/9783487170558, CC BY-SA 4.0), published as Ialongo, N. (2024), Ialongo_2024_book_supplement_Bronze_Age_Weights_Database,
Zenodo doi:10.5281/zenodo.13903718 (CC BY 4.0).
Code: `ialongo_lago_2024_european_balance_weights.py` (run from the package root; needs the xlsx in
`data/external/ialongo_lago_2024/` and the book PDF). Per-row decisions: `ialongo_lago_2024_european_balance_weights.csv`.
The earlier published sample, the Europe group of Dataset S01 of Ialongo, Hermann & Rahmstorf 2021 (system 'Europe', 222 rows),
is read from S01 directly where it is compared (`reproduce/24_europe_published_sample.py`).

## What the database holds

* 714 rows: 18 balance beams and 696 balance weights from 207 sites, c. 2300-700 BCE (NHB p. 1668; book pp. 11, 26, 73).
* Columns of Supplementary Data 2: type (weight / balance beam), site, country, coordinates, site type, phase (NHB phases 1-3),
  "Mass (complete and reconstructed objects)", order of magnitude (shekel / mina). No object number, no condition, no form.
* 611 weights have a mass: 244 of the shekel range, 367 of the mina range (NHB Extended Data Fig. 1).
* The row order is the catalogue number of the book (cat. no. 1-714, book ch. 5, pp. 73-137: "The numbering of the objects is
  incremental, starting with 1 and ending with 714", p. 73). Checked: all 611 masses agree with the catalogue (to its two printed
  decimals; the database keeps the unrounded 3D-reconstructed values, as Dataset S01 did), and the sites agree.
* The catalogue gives for each object its type and variant, set membership, "state of preservation, i.e., complete/fragmented",
  material, and "mass in grams, either complete or reconstructed (in round brackets: original mass if the weight was
  reconstructed)" (p. 73). These are parsed into the CSV.
* Selection in the book: "The statistical analyses were conducted only on complete and reconstructed weights. For previously
  published weights, the mass values used for the analyses are the ones given in the original publications. [...] Chipped
  weights were subject to 3D scanning, and were digitally reconstructed [...] only applied in case of limited damage, and only
  when the original shape of the object could be easily reconstructed" (p. 53). Identification as a balance weight rests on
  recurrent canonical types found in sets, a mass range of at least an order of magnitude, and suitable materials (pp. 10-11);
  no object carries a certainty grade, and the book states that "one can never be absolutely sure that all the identified
  objects are [...] actually balance weights" (p. 11). Pebble weights are outside the database (p. 11).
* The PNAS 2021 rule is the same in words: "objects with known mass that are either complete or that could be reconstructed via
  three-dimensional (3D) scanning" (Ialongo, Hermann & Rahmstorf 2021, p. 6).

## The rule (the authors' own selection)

A row is kept when it is a balance weight with a mass in the database column "Mass (complete and reconstructed objects)":
**611 weights, 598 of them above 0.5 g** (244 of the shekel range, 367 of the mina range; range 0.16-5050 g). This is the set
Ialongo himself counts and analyses:

* the database's own column heading classes every mass in it as of a complete or reconstructed object;
* the book's type summaries, "objects with known mass (complete/reconstructed)", are the with-mass counts of the database
  (Parallelepiped 108, Disc 78, Truncated pyramid 2, Cone 1, Double cone 2, Octahedron 2, Cylinder 8, Sphere 24, Truncated
  cone 2, Sphendonoid 11, Kannelurensteine 305, Piriform 49, Other hanging weights 13; pp. 74-136). The one disagreement is
  the Cube summary (p. 85: 8 objects, 8 with a mass, "stone (2), lead (6)"), where the catalogue itself has six cubes, cat.
  164-169 (2 stone, 4 lead), all with a mass: a slip of the summary, not of the selection;
* p. 53: "The statistical analyses were conducted only on complete and reconstructed weights. For previously published
  weights, the mass values used for the analyses are the ones given in the original publications."

The 30 weights the catalogue describes as "Fragmented" with the published mass and no reconstruction stated (cat. 51, 304,
305, 316 and 26 mina-range Kannelurensteine and piriform weights from Cardarelli et al. 2001) are therefore in the
record: Ialongo counts them as complete/reconstructed and analyses them at their published masses.

Left out: the 18 balance beams and the 85 weights without a mass (fragments not reconstructed, lost objects, objects fused by
corrosion), as in the database. No period or region is cut: the record is the whole of Bronze Age Europe as the database covers
it, as the PNAS Europe group was. The CSV's `condition` column (complete 508, reconstructed in 3D 57, reconstructed with the
preserved mass stated 5, pin pieces 3, shapeless 8, fragmented 30) is information only; it does not select.

`records/europe.csv`: column `mass` (the database value) and `group` (the find site, by the book's site number; 174 groups),
catalogue order.

## Overlap with the PNAS 2021 Europe group (222)

213 of the 222 are in the database with the same site and mass, and all 213 are in the record (cat. 51 Monte S. Antonio
107.6 g, 304 Horušany 16.8 g and 305 Singen 10.59 g among them, catalogued "Fragmented" with no reconstruction stated). Nine are not in the database
at the PNAS mass: Coppa Nevigata 23.0 and 38.5 g, unknown (Germany?) 23.61 and 58.93 g, Schlieben 25.89 g, Casinalbo 56.76 g,
Fort Harrouard 153.0 g, Kr. Spremberg 224.71 g, Zürich-Wollishofen 731.5 g (re-weighed, reclassified or dropped between
the two publications; the book does not say which). Of the 611, 213 are PNAS objects and 398 are new (361 of them of the
mina range: the PNAS Europe group was almost all of the shekel range, 204 of its matched objects).

## Licence

The database is CC BY 4.0 on Zenodo (doi:10.5281/zenodo.13903718); the book is CC BY-SA 4.0. The NHB article is published
under exclusive licence to Springer Nature and its supplementary files carry no licence of their own, so they stay git-ignored;
the parsed values can be committed with attribution under the Zenodo CC BY 4.0 licence. The script parses the catalogue text
of the book but does not write it (no `entry_book` column), so the CSV stays under CC BY with attribution.
