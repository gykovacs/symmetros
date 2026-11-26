# The records

The records, each a CSV in `records/` with one column `mass` (and `group`, the recording source, where the publication gives it); `records.json` holds for each the range the reading takes (`lo`, `hi`), the smallest spacing tried (`qmin`), the unit of measurement and the source. `sources/` holds the published tables the records were drawn from, as parsed.

| record | n | from |
|---|---|---|
| nippur | 233 | Hafford 2013, Nippur balance pan weights, Open Context doi:10.6078/M7FT8HZG (CC BY 4.0): the register filtered by its own fields, `Has type [Label]` = weight and the free-text `Condition` not stating breakage with a loss or a missing part (the two repaired whole pieces kept); no period cut; register order (sources/nippur_selection.md) |
| meso_mba, aegean_eba, aegean_lba, harappa | 953, 112, 393, 408 | Ialongo, Hermann & Rahmstorf 2021, PNAS 118(27) e2105873118, Dataset S01 (open access), by region and period, groups as released |
| meso_eba_ebla, meso_eba_diyala | 73, 113 | Dataset S01, the Early Bronze Age rows by its site column ('Ebla EBA'; Tell Asmar + Khafajeh), as released: S01 has no condition or identification column (sources/ebla_eb_selection.md) |
| europe | 611 | Ialongo & Lago 2024, Nature Human Behaviour 8, 1660-1675, Supplementary Data 2 (= Ialongo 2025 database, Zenodo doi:10.5281/zenodo.13903718, CC BY 4.0): every balance weight with a mass in the column 'Mass (complete and reconstructed objects)' (the database has no condition column); the column group is the find site. Details: sources/ialongo_lago_2024_european_balance_weights.md |
| meso_mba_rest | 493 | meso_mba without its Ur and Nippur rows (those are the records ur and nippur, Hafford's site publications): the three records disjoint |
| two_hn | 641 | CONSTRUCTED: the union of every Indus weight (Dataset S01, the Indus Valley group, 408) and every Nippur weight (the record nippur, 233), no subsampling and no mass limit; the column group gives each object's source. An illustration of a record with two systems; not a published record (data/build_records.py) |
| rib_roman_weights | 101 | Frere & Tomlin (eds) 1991, The Roman Inscriptions of Britain II.2, RIB 2412.5-119 (inscribed weights), online edition (CC BY 4.0): the entries with a mass stated in the item page's `Dimensions` ('c.' estimates out), less the three whose `Condition` field states loss or breakage (2412.17, .93, .102). Details: sources/rib_roman_weights/README.md |
| agora_lead_weights | 50 | Lang & Crosby 1964, The Athenian Agora X, pp. 13-14: the marked lead weights, the tampered pieces left out. Details: sources/agora_lead_weights/README.md |
| bronze_rings_ribs | 4419 | Kuijpers & Popa 2021, PLoS ONE 16(1) e0240462, dataset (CC BY): ring and rib ingots; the column `group` is the hoard. Details: sources/bronze_rings_ribs/README.md |
| erechtheion | 21 | Pakkanen 2007, Table 1, p. 103: the block dimensions of the Erechtheion named in feet in IG I3 474 (cm; the source file's name refers to Pakkanen 2013, which tabulates the same blocks) |
| stone_circles_A | 54 | Barnatt & Moir 1984, PPS 50, appendix pp. 213-216: Thom's 1967 (MSB) diameters of the 54 class A circles (five or more undisturbed uprights, p. 198; Table 2, p. 201), tenths of a foot (barnatt_moir_pipeline/parse.py), details in sources/README.md |
| ur | 328 | Hafford 2012, Akkadica 133, 21-65, appendix pp. 55-65: the unbroken balance pan weights from Ur, all 328 printed rows (320 above 0.5 g; hafford_ur_pipeline/parse.py), details in sources/README.md |
| inset_weights | 340 | Hadley, Richards, Randerson & Hiett 2025, Viking inset lead weights from Britain and Ireland, ADS doi:10.5284/1144245 (CC BY 4.0): every catalogue row with a mass in `Weight (g)` (no condition or identification field; the catalogue's scope, Britain and Ireland, not cut by county); sources/hadley_inset_selection.md |
| kaupang | 376 | Pedersen 2008, Weights and balances, in Skre (ed.) Means of Exchange (Kaupang 2), Appendix 1: the rows with `site` Kaupang and a weight, less those marked X in his `Uncertain` column (32 doubtful weights); every `Change` grade; table order (375 above 0.5 g); details in sources/README.md |
| petrie_gezer | 174 | Petrie 1926, Ancient Weights and Measures, p. 21 and plate XLIX: the register of the weights from Gezer (Macalister's weighings), in grains; our transcription of the plate (petrie_pipeline/), every row accepted only when it reproduces Petrie's own arithmetic (grains / multiple = unit), the rows failing that check left out (sources/petrie_1926_gezer_weights_parsed.csv) |

All tables are as published, parsed to one row per object.

The rule: a record is its source table as published, filtered only by that table's own object-level fields (condition; identification as a weight or as doubtful; period or region where the table has such a column and the record is defined by it), plus the record's floor (`lo`, read as mass > lo); compiled datasets (Dataset S01) are the source table, groups as released. `build_records.py` builds nippur, two_hn, meso_eba_ebla, inset_weights, kaupang and rib_roman_weights from their source tables and asserts their counts.

# Selection notes by record

Details of the sources and their selection that the record notes of the supplement (S8, "The published records, one by one") do not carry. Page references are to the source named under each heading.

### Ur

Hafford 2012, Akkadica 133, appendix pp. 55-65. The appendix prints 328 rows; Hafford counts 327 (pp. 33, 37), and no duplicate row was found. The pieces in the Iraq Museum were weighed by T. Akrawi (p. 25), and Hafford includes those she judged unbroken (p. 33). Of the 191 rows with a find-spot, 45 (24 %) are from outside the site: 38 (one queried) from Diqdiqqeh, a suburb of Ur, and 7 from Reijibeh, some six miles south-west of Ur (pp. 46-47); Hafford counts 78 of the 299 weights with a recorded context, 26.1 % (p. 46). The contexts span Early Dynastic to Neo-Babylonian (pp. 45, 47).

### Nippur

Hafford 2013, the Nippur register in Open Context, 299 rows. Of the rows whose type is not weight, the others are cubes, eggs, pebbles, plumb bobs and other objects. Of the rows whose condition text mentions breakage, two repaired whole pieces, 'broken and glued' and 'broken, pieces preserved', are kept. The register is defined by site, not period, and the three rows from first-millennium or later contexts are kept. The pieces in the Iraq Museum, which Hafford could not study himself (Hafford 2005, p. 347), are in it, weighed by T. Akrawi, as the register's field 'Weighed by' records.

### Bronze Age Europe

Ialongo & Lago 2024 / Ialongo 2025 database. The database has no condition column; 30 of the weights are described as fragmented in the book's catalogue, not in the database, and are kept at their published masses, as Ialongo analyses them (Ialongo 2025, p. 53).

### Erechtheion

Pakkanen 2007, Table 1, p. 103. Pakkanen also analyses 52 measured dimensions, of which only 14 are multiples of his half foot of 0.162 m (Table 3; p. 113), and derives his foot length from the quantogram of the 21 named dimensions (p. 109); the prior consensus was a Doric-Pheidonic foot of 0.326-0.328 m (p. 97).

### Kaupang

Pedersen 2008, Appendix 1, 414 rows. The four rows from Huseby are left out by the site field. The 32 weights left out are those his column for uncertain identification marks, at every grade of his column of change by corrosion and secondary damage (p. 139), which has no value for complete. Pedersen's 192 well-preserved weights are those whose change he records as little (pp. 139-140, 144-145, Figs 6.18-6.20). In his words, 'the strong concentration of weights around 8 g (± 0.3 g)' is the ertog, a third of 'a principal standard comparable with Brøgger's later øre of c. 24 g' (p. 144). He notes that the weights are metrological stray finds, most of them metal-detected from the plough soil (pp. 144-145). The width of the þveiti, 4 g ± 0.25 g, is the width he gives the concentration in the well-preserved weights, so the unit was found in objects of this record.

### Mesopotamia, the other Middle Bronze Age sites

Dataset S01 of Ialongo, Hermann & Rahmstorf 2021, the Middle Bronze Age group of the Mesopotamian system less its Ur and Nippur rows: a record of our construction, so that it shares no object with the records of Ur and Nippur. The 94 Ebla weights are the certain, intact Middle Bronze Age weights of Ascalone & Peyronel 2006 (Tab. 4.1); the 170 from Ishchali were recorded by Rahmstorf and Ialongo and previously unpublished according to Ialongo et al. 2021 (p. 6); the 161 from Kültepe are as compiled from Kulakoğlu 2017; the 63 from Larsa are of the 67 weights of one goldsmith's jar (Arnaud 1979; Ascalone & Peyronel 2006, p. 455).

### Aegean Late Bronze Age

Dataset S01, the Late Bronze Age group of the Aegean system. Of the weights of Cape Gelidonya, Alberti 2003 (pp. 625-626) writes that they appear all to be tared on the shekel ('apparentemente tarati tutti su piede s').

### Indus sites

Dataset S01, the Indus Valley group, after Hendrickx-Baudot 1972; no further selection.

### Roman Britain, inscribed weights

RIB II 2412.5-119, the online edition (from which the quotations below are taken). Of the 115 entries, seven state no mass and four only an approximate one ('c.'), an estimate, which we leave out. The three left out by their condition field: 2412.17 (a loss of one-fifth), 2412.93 (the rim broken away), 2412.102 (the iron loop missing). The editors' own analysed set, the weights they count as under- or overweight, names no items.

The lighter standard. The editors discuss a 'Celtic' or 'Neath' pound of about 309 g (introduction to 2412). Beside the Neath weight, 2412.96 of this record (309.1 g, marked I), they name eight weights where 'use of this lighter standard might be suspected' (2412.35, 74, 75, 94, 95, 109, 110, 114), two of which, 2412.74 and 109, are not in the record, their masses being approximate; their notes on 2412.35, 74, 75, 95, 109, 110 and 114 give the deficits against a pound of 309 g; for 2412.96 itself the view is 'with only slight hesitation' rejected (item note). They conclude that 'the existence and use of the "Neath standard" can by no means be asserted with confidence on this evidence, although its existence remains a possibility'. Among its grounds they also list iron currency bars of about two such pounds, 618 g, but dismiss them ('they throw no light upon the value of a "Celtic pound"'). Against the libra of 327.45 g they count at least 57 weights underweight, by 4.72 % on average, and 24 overweight, so that a lighter lattice may be libra weights made or worn light.

The marks. Most marks are bare numerals or dots of unstated unit (the 'librae' and 'unciae' of the online edition are the editors' expansions): for these we decided the unit by mass, for 55 of the 80 marked weights used (sources/rib_roman_weights/denominations.csv; reproduce/23_inscribed_pounds.py), and for 11 of the 13 whose marks imply a pound of 305-311 g (2412.31, 35, 43, 46, 61, 69, 71, 78, 96, 110, 114; 2412.110 is also corroded); only 2412.70 (the uncia sign and III) and 2412.81 (S) carry their unit. Read so, the 14 marked weights on the further step's lattice (311.9 g) imply a pound of 309.3-314.3 g (middle half; median 312.8 g), the other 66 marked weights a median of 321.0 g (results/inscribed_pounds.json).

### Athenian Agora, marked lead weights

Lang & Crosby 1964, pp. 13-14. Lang also leaves out LW 49 and the drachm pieces LW 59-61 (p. 14), and treats the lead weights of the Roman system separately (pp. 2, 23-24). Her range of the Solonian stater is partly inferred from these weights: 'more than one-third of all Athenian weights marked with both symbol and legend are based on staters which fall within this range' (p. 4). Three references for the unit are given in the supplement: her range, 882-924 g; her tabulated stater on the standard of 105 coin didrachms, 915.6 g; and the median of the catalogue's stater column, 931.5 g.

### Gezer

Petrie 1926, p. 21, pl. XLIX, our transcription. The weighings are Macalister's (1912), which Petrie took as minima, no allowance having been made for chipping or wear (p. 43). Petrie had already left out a few of the smallest, 'of which the fraction is doubtful' (p. 21).

### Stone circles of class A

Barnatt & Moir 1984, appendix pp. 213-216, 267 rows. Eight of the 54 diameters are printed to whole feet (Studfold 110, Castlehowe Scar 21, Raedykes S 60, Girdle Stanes 131, Pobull Fhinn 124, Loch a Phobuill 139, Croft Moraig 41, Penbedw Hall 116); in tenths of a foot they are read as values to 0.1 ft.

The yard's derivation and its critics. Thom first announced the yard on 52 diameters (Thom 1955), as Barnatt and Moir note (pp. 199, 201), and gave it as 2.720 ± 0.003 ft from the 145 diameters he held to be known to ±1 ft or better, many of these among them (Thom 1967, pp. 36, 43). On Thom's circle diameters (Tables 5.1, 5.2), Kendall 1974 (pp. 250-252), following Huber, showed that a single lump on a smooth background can produce as high a peak: with Huber's 12 diameters removed a lower peak remained at q = 5.450, 3.23 against 4.03, 'not particularly impressive' (p. 250), and with the lump added to smooth simulations the significance was 'completely eroded' (p. 252). Freeman 1976 (p. 20) confirmed Kendall's conclusion that the evidence 'resides almost entirely in the data from Scotland', and found that two other values fit 'almost as well as the yard'. Barnatt and Moir tested the yard on Thom's diameters themselves: their 54 class A circles score 1.52 at the fathom of 5.44 ft (Kendall's score; Table 2, p. 201), and combined with the sites of class B the score is 'not statistically significant' (p. 202); for the 40 circles not in Thom's 1955 set and the 26 sites of class B they find 'no support whatsoever' (p. 202). The support comes from the 27 non-circular rings, whose diameters follow Thom's geometric constructions, into which, they note, it is possible that Thom 'unconsciously incorporated' the unit (p. 203); they call that result 'extremely significant' but conclude that the evidence 'cannot be cited as proof' (p. 203), and judged the evidence for the yard 'equivocal' (pp. 197, 203). The told-the-yard reading of the supplement (p = 0.013) is therefore partly circular: the yard was derived largely from diameters that include these circles, and a told-unit p-value on largely the derivation set is what that derivation leads one to expect.

### Diyala

Dataset S01, the Early Bronze Age rows of Tell Asmar and Khafajah, recorded by Rahmstorf and Ialongo and previously unpublished according to Ialongo et al. 2021 (p. 6). Of the 13 inscribed weights, one, of 185.73 g coded 3, implies 61.9 g; the median of 8.33 g on the 11 whose implied unit lies within 8 % of the documented 8.3-8.4 g leaves out that weight and the one of 364.82 g coded 40, which implies 9.12 g.

### Viking inset lead weights

Hadley et al. 2025, ADS catalogue, 392 rows. The catalogue has no condition or identification field ('filled' and 'unclear' are values of its type), and its scope, Britain and Ireland, is not cut by county. Its free-text Description identifies a few rows as incomplete weights (DUR-1CC929, NMS-8F3C0C), a detached inset fragment with traces of lead (SWYOR-1D8C12), a possible shrine mount filled with lead (SUR-307155) and a hollow copper-alloy mask casting (BM 1870,0609.1); the description is not a field of condition or identification, and these rows are kept, as every row with a mass is. Hadley et al. 2026 (sec. 6, Figs 12-14) analyse 'the 273 weights from England for which we have a recorded mass', 238 with an English county and 35 of unknown find-spot; the record also holds those from Ireland (43), Northern Ireland (7), Scotland (10), Wales (6) and the Isle of Man (1), and the filled weights, lead encased in metalwork, which they set aside as a different category (sec. 3).

### Ebla

Dataset S01, the 73 rows of 'Ebla EBA' as released. Its source, Ascalone & Peyronel 2006, counts 64 of them in its quantitative tables (Tab. 3.1, pp. 82-84, and Tab. 3.30, p. 122), keeping out of its evaluations the pebbles Cat. 77-79 (p. 82) and the cylinders Cat. 62-63 (p. 123); these, with the dataset's other rows outside its tables (cylinders and the fragment Cat. 4, 50.9 g), are in the record, which follows the dataset. Seven carry marks or an inscription: Cat. 5 six incisions and Cat. 48-52 the marks of one to three minas (pp. 521, 532-534), and Cat. 75 (1107 g) a cuneiform inscription (p. 540; Archi 1987, Table I, no. 27), which the dataset does not record. Ialongo 2025 (p. 50) argues that the 'Syrian', 'Mesopotamian' and 'Levantine' units are one shekel, perceived within one interval, and the 'Anatolian' unit a false positive. Ascalone & Peyronel 2006 (pp. 84-86, Tab. 3.2) spread these weights over six standards, and find the Early Bronze Age lots too small and too little significant for mathematical models such as Kendall's (p. 84, n. 39); no test can separate them here.

### Aegean Early Bronze Age

Dataset S01, the Early Bronze Age group of the Aegean system. Rahmstorf 2003 grounds the unit of 9.4 g first on the marks of three spools from Tiryns (p. 294), and on three further grounds: parallels for the marks in the Late Bronze Age, clusters of heavy weights, and the same unit at Troy and Poliochni (p. 295). For the spools that do not fit it he notes that 'more evidence is needed' (pp. 294-295).

### Central Europe, ring and rib ingots

Kuijpers & Popa 2021, the sheet of rings and ribs, 4419 rows, no condition column; no further selection.

### The constructed record (Indus and Nippur, mixed)

Our construction: the union of the records harappa and nippur (data/build_records.py); see the table above.


### Aegean LBA, read in parts (Alberti's distinction)

The split of the Aegean Late Bronze Age record into the wrecks and the Aegean sites (reproduce/26_leads.py) recovers the distinction
Alberti (2003, pp. 625-626) draws. On Uluburun the groups of weights refer to several eastern standards, the shekel of Ugarit (s) the
best represented, with sphendonoids on a standard of 10.5 g and lead discs 'verosimilmente rapportabili a x'; at Cape Gelidonya the
weights are 'apparentemente tarati tutti su piede s', though many of the multiples can be read on x as well, the unusual value of 7
shekels suggesting a deliberate adaptation, 7 s = x. The Aegean unit x is 'ca. 60 g', varying within about 58-68 g (p. 598). The
Aegean sites' unit is the one from which the Minoan unit of 54-68 g was documented (Ialongo et al. 2021, p. 4, after Petruso 1992).
The lattice of the wrecks' 92.9 g has a line at two thirds of it, 61.9 g, within the Minoan range; the told readings, not the blind
one, separate the two units. The whole record is read blind at ten Levantine shekels (Table 3 of the paper); the Minoan unit is the
unit given to the whole record with the Aegean series.
