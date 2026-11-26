# Parsed source tables

The source tables of the records, as parsed, one row per object. The tables of Dataset S01, the Nippur register, the Erechtheion
blocks and the European database are described in `../SOURCES.md` and in `nippur_selection.md`, `ebla_eb_selection.md`,
`ialongo_lago_2024_european_balance_weights.md`; the folders `agora_lead_weights/`, `bronze_rings_ribs/` and `rib_roman_weights/`
hold the downloads and parses of those records, each with its README; `petrie_1926_gezer_weights_parsed.csv` is the transcription
made by `../petrie_pipeline/`. The other parsed tables:

## hafford_2012_ur_weights_parsed.csv

Hafford, W. B. 2012, Weighing in Mesopotamia: the balance pan weights from Ur, *Akkadica* 133, 21-65, appendix pp. 55-65
(PDF pages 35-45 of the literature copy): the unbroken weights, one row per object, sorted by mass as printed. **328 rows**, 320 of
them above 0.5 g (the record's `lo`; the eight lighter ones are complete tiny weights, 0.14-0.49 g, kept in the CSV and cut by
`records.json`). `records/ur.csv` is the `mass_g` column, all rows, in order.

Made by `../hafford_ur_pipeline/parse.py` (pdftotext -layout of the PDF's OCR text layer, one regular expression on the
Type | Mass | Unit | Resultant shekel core of each row). Every page was compared with the scan: the ruled rows per page
(30, 33, 32, 32, 33, 33, 33, 33, 32, 37) match the parsed rows, and mass / unit was checked against Hafford's shekel column on
every row. Columns: museum, field (Woolley's U-number, or 1856/1859 Muqayyar, Hall 1919), type, mass_g, unit (Hafford's
fraction or multiple), shekel (his resultant shekel, as printed), rest = provenance | material | condition (pr precision,
ch slight chip, fl natural flaw, pierced, grooved).

Corrections against the print: one printing error, 1929 10-17 464 (U13035D?) printed mass "60", read 6.00 g (2/3 shekel at his
9.00, sorted between 5.88 and 6.09). OCR slips fixed from the scan: field numbers (UI -> U1, U13O35B, U15O5, U1515L9 =
U15151.9, UI 642 IF?? = U16421F??, U16239O, U16229O), museum numbers (Bl -> B1, IM 48221d, 92-4-249l), units 1/8, 1/6, 1/5,
'Pr' -> 'pr', 'prfl' -> 'pr fl', wrapped provenances joined. Hafford's own arithmetic slips in the shekel column are kept
(e.g. 0.14 g at 1/60 printed 8.20).

Hafford counts 327 unbroken weights (pp. 33, 37); his appendix prints 328 rows, no duplicate object among them. His other
counts also differ by one or two from the appendix (227 unbroken sphendonoids in Table 5 against 229, or 234 with
'sphendonoid?'; 168 precision weights against 166 marked pr; 49 ducks agree), so the text's counts and the printed appendix
come from slightly different states of his database; the 328 rows are what he published.

Inscribed or marked: 29 of the 32 weights of his Table 7 (p. 41) are appendix rows (the other three, U.7530, U.7825, U.901,
were not weighed by him and are not in the appendix), all above 0.5 g; with U.17671 (scratches) and U.16429A (defaced) the
appendix holds 31 of his 51 inscribed weights.

## pedersen_2008_kaupang_weights_parsed.csv

Pedersen, U. 2008, Weights and balances, in Skre, D. (ed.), *Means of Exchange* (Kaupang Excavation Project 2), pp. 119-195,
Appendix 1, Weights from the settlements of Kaupang and Huseby, pp. 180-191 (PDF pages 182-193; six spreads, the left page
museum no. .. change, the right page decoration .. main context). **414 rows**: 410 Kaupang (31 from the 1956-74 excavations,
379 from 1998-2003; 408 with a weight, the two oblate spheroids C52505/73 and C52505/1301 have none) and 4 Huseby (a separate
site, about 1 km away). Pedersen's own total is 410 (Kaupang), materials 338 lead, 55 copper alloy, 17 copper alloy/iron;
the parse agrees.

Made by `../pedersen_kaupang_pipeline/parse.py` (the PDF is born digital: pdftotext -layout for the left pages, pdfplumber
word positions for the right pages, joined by the rows' vertical position). Columns: page (printed, left), site, section,
museum, intrasis (for 1956-74, Blindheim's preliminary catalogue number, as printed in that column), material, type (a printed
'?' kept, e.g. 'Biconical?'), subtype, uncertain, irregular (X), mass_g, change (Little / Some / Much, a printed '?' kept),
decoration, L/W/Ht/diam/diam base/diam top in cm (prefixes Max:, Base:, Ca. kept), context, main context. Three right-page
cells that the print runs together were set from the page images (C52516/365 context; C52517/2168 and C52517/2734
decoration | L). C52505/1875's weight, printed 77, is 77 g (checked on the page image).

Record: `records/kaupang.csv` = the Kaupang rows with a weight less those marked X in `uncertain` (Pedersen's column for doubtful
weights; 376, 375 above 0.5 g), every change grade, table order, built by `../build_records.py`.

The parse reproduces Pedersen's own counts of his well-preserved weights, the rows whose change is printed exactly "Little" (192;
"Little?" excluded): "the 192 well-preserved weights from Kaupang (Fig. 6.18)"
(p. 144); Fig. 6.18, N(0-28 g) = 182, N(0-6 g) = 86, the ten off the graph 28.2, 31.40, 32.11, 33.56, 36.3, 37.21, 37.69,
42.63, 50.29, 98.78 g; Fig. 6.19 (uncertain and irregular excluded) 141 and 66 and the five off the graph 31.40, 32.11, 37.21,
37.69, 98.78; Fig. 6.20 (lead, N = 176 plotted + the ten off the graph = 186). With "Little?" included the counts would be
198 / 188 / 88. His definition (pp. 139-140): "well-preserved" is relative, "used for weights without other signs of damage
than a slightly corroded surface".

## barnatt_moir_1984_stone_circle_diameters_parsed.csv

Barnatt, J. & Moir, G. 1984, Stone circles and megalithic mathematics, *Proceedings of the Prehistoric Society* 50, 197-216,
appendix pp. 213-216 (PDF pages 18-21): **every row, 267** (the 267 sites of their Table 1, p. 200), all eight columns: index
number (after Thom), site, shape as proposed by Thom (C circle; CA, CB, CD flattened types A, B, D; CE ellipse; CI, CII eggs
types I, II; CP complex; SP special; 'X/Y' where two shapes are printed), megalithic-yard class (A accepted = five or more
undisturbed uprights; B borderline = three or four; R rejected; '—' not in the analysis; definitions p. 198), geometry analysis
(A/R), criterion for rejection, diameter in feet from Thom 1955 (column 7), diameter in feet from Thom 1967 = MSB (column 8).
Both diameters are Thom's; Barnatt & Moir give no survey values of their own. Derived columns: shape_msb (the first printed
shape), circle (shape_msb = C), in_1955, in_msb, in_msb_star (in MSB and not one of the diameters common to 1955, p. 201).

Made by `../barnatt_moir_pipeline/parse.py` (pdfplumber word positions of the PDF's OCR text layer into the eight columns, one row
per index number; the OCR slips listed in its FIX table read off the page images at 220 dpi, and every row compared with the
images). The parse reproduces Barnatt & Moir's Table 2 (p. 201) exactly, which is asserted by the script:

| set | class A circles | class A non-circular | class B |
|---|---|---|---|
| 1955 (column 7) | 19 | 9 | 8 |
| MSB* (MSB without the 24 diameters common to 1955) | 40 | 21 | 26 |
| MSB (column 8) | 54 | 27 | 30 |

The rule "circle = the first printed shape is C" is what reproduces these counts: C/CE (Castlehowe Scar), C/CB (Temple Wood) are
circles, CB/C (Garrol Wood), CB/CE (South Ythsie), CB/CI (Twelve Apostles), CI/CII (Cerrig Duon) are not; for the rows with a 1955
diameter only, the first shape is Thom's 1955 shape (the five 'reinterpreted as ellipses', p. 201: Cholwichtown, Nine Stones,
Stanton Drew NE, Loch Roag, Cnoc Fillibhir; Wet Withens is the one 'not considered').

`records/stone_circles_A.csv` = column 8 (Thom 1967), in tenths of a foot, of the class A circles with an MSB diameter, appendix
order: **54**, Barnatt & Moir's 'Circles, 5 or more uprights (Class A)', MSB column of Table 2, the set on which they test the
megalithic fathom q = 5.44 ft with Kendall's statistic (phi = 1.52, not significant; pp. 201-202). Their test uses Thom's MSB
diameters (column 8), so the record does too (e.g. Loupin Stanes E 37.7 ft, not 38.7 from 1955; that site is CA and not in the
record).

## hadley_etal_2025_inset_lead_weights_catalogue_ads.csv: the record inset_weights

Hadley, D. M., Richards, J. D., Randerson, M. & Hiett, R. 2025, Illustrated Artefact Catalogue of Viking Inset Lead Weights
from Britain and Ireland, ADS doi:10.5284/1144245 (CC BY 4.0): 392 rows, 340 with a mass. `records/inset_weights.csv` is every
catalogue row with a mass, catalogue order: **340**, built by `../build_records.py` (rule in `hadley_inset_selection.md`).

Hadley et al.'s own counts follow from the catalogue when its 35 rows of unknown find-spot (county 'Unknown' 34, empty 1;
sources 'Gary Johnson' 18 + 1, 'Other' 16, i.e. collections and dealers) are counted with England: "the 273 weights from
England for which we have a recorded mass" (sec. 6) = 238 with an English county + 35 unknown, mean 44.4 g (theirs 44 g),
heaviest 437 g (theirs 437 g); their England type counts (sec. 7: other metal 76, coin 63, filled 10, decorated metalwork 137,
glass/pottery/other 26) match England + unknown (76, 63, 10, 135, 25). Their England total includes the 8 filled weights with a
mass; the filled weights, lead encased in decorated metalwork or cowrie shells, they call "a different category of weight"
(sec. 3). The rest of Britain and Ireland has 67 rows with a mass in the catalogue (Ireland 43, Northern Ireland 7, Scotland 10,
Wales 6, Isle of Man 1), against their 53 ("ranging from 5.28g to 238.9g", the catalogue's extremes too); the catalogue (cut-off
1 January 2026) holds more than the paper counted. Their peak analysis (Figs 12-14) is on the England set only.
