# The documented units

What the literature gives for each record, and whether it was inferred from the same objects. The table is `symmetros.declared.UNITS`
(values in the record's own unit of measurement); `declared.match` is the documented-unit check: a unit found agrees when it lies within
2 % (the narrowest line width, `declared.TOL`) of a documented value or range, times a line of the general set (`core`) or its
reciprocal. Page numbers are printed pages.

The check is not independent of the data where the documented unit was itself inferred from these objects (column "from these
objects"). Two checks are independent of it: the inscribed weights (below), whose inscriptions the test never uses, and the chance
that a unit drawn at random agrees with the documented units (`reproduce/35_agreement_chance.py`).

| record | documented unit | source | from these objects |
|---|---|---|---|
| Ur | the shekel, 8.3-8.4 g | Powell 1989 p. 509 (8.3-8.4 g); Hafford 2012 pp. 37-38 (8.3 g), p. 42 (in the range of 8.4 g) | partly |
| Nippur | the shekel, 8.3-8.4 g | Powell 1989 p. 509; Hafford 2005 p. 355 (c. 8.4 g), p. 366 (8.1-8.4 g) | partly |
| Mesopotamia MBA, other sites | the shekel, 8.3-8.4 g | as Ur | partly |
| Diyala (Tell Asmar, Khafajah) | the shekel, 8.3-8.4 g | Powell 1989 p. 509 (a norm in use from the late third millennium, later than these Early Dynastic weights); Ialongo et al. 2021 Fig. 3E: 8.2 g Tell Asmar, 8.5 g Khafajah | no |
| Ebla, EBA | the Syrian shekel 7.8 g; a shekel of about 9.4 g ('Levantine'); 11.75 g ('Anatolian') | Archi 1987 pp. 47-53 (Table I: 27 weights of Palace G, EB IVA), pp. 49-51, 50-51, 53; Ascalone & Peyronel 2006 pp. 80-86; Ialongo 2025 pp. 48-50 | yes |
| Aegean EBA | 9.3-9.4 g; the Mesopotamian shekel 8.3-8.4 g | Rahmstorf 2003 pp. 294-295 (9.4 g); Alberti 2003 p. 608 (9.3-9.4 g); Rahmstorf 2003 p. 295 (8.33 g, tried tentatively for the remaining c. 30 % of his spools: "more evidence is needed") | partly |
| Aegean LBA | the Minoan unit, 54-68 g; the Levantine shekel of the eastern cargoes, 9.2-9.4 g | Ialongo et al. 2021 p. 4 (from marked weights; the Aegean sites after Petruso 1992, the wreck weights after Pulak 2000, p. 6); Alberti 2003 pp. 625-626 (the Uluburun weights, Pulak 2000) | partly |
| Bronze Age Europe | 9.4-10.2 g; the mina of 445 g | Ialongo et al. 2021 p. 4; Ialongo & Rahmstorf 2019 p. 118 (peaks at 9.5-10.2 g); Ialongo 2025 pp. 56-57 (c. 9-10 g, best quanta 9.3-10.2 g), p. 57 (the mina) | yes |
| Indus sites | 13.4-13.7 g | the union of Ialongo et al. 2021 p. 4 (13.4-13.6 g) and Miller 2013 Table 9.1 p. 165 (13.6-13.7 g, after Hemmy) | yes |
| Erechtheion | the foot, 32.36-32.44 cm | Pakkanen 2007 p. 109 (the Erechtheion foot, his revised length of the Doric-Pheidonic foot) | yes |
| Stone circles, class A | the megalithic yard, 2.72 ft | Thom 1967 pp. 34, 43 (1 MY = 2.720 ± 0.003 ft) | yes |
| Viking inset weights | the øre, 21-24 g | Hadley et al. 2026 sec. 6 (the 21-24 g block of their histogram, which "would correspond to one øre") | yes |
| Kaupang | 3.75-4.25 g; 24 g | Pedersen 2008 p. 144 (the concentration at 4 g ± 0.25 g of the well-preserved weights; the punch-marked lead weights give 3.56-4.13 g, Tab. 6.13), p. 146 | yes |
| Gezer | the Judahite shekel, 11.33 g = 174.9 grains; the qedet, 140-150 grains | Kletter 1998 (4 shekels = 5 Egyptian qedet, pp. 119-121); Petrie 1926 p. 13 (the qedet), p. 21 (at Gezer "the qedet greatly preponderate in every period") | partly |
| Roman Britain, inscribed weights | the libra, 325.5-327.45 g | Frere & Tomlin 1991, RIB II 2412 | no |
| Athenian Agora, lead weights | the stater, 882-924 g | Lang & Crosby 1964 pp. 3-4 (the Solonian weight stater of 105 coin didrachms, for a drachm of 4.2-4.4 g; later standards 1203 and 1308 g) | partly |
| Ring and rib ingots | 185.5-195.5 g | Kuijpers & Popa 2021 pp. 4-5, 9 (heavy ribs 185.5 g, rings 195.5 g; a perceptual standard proposed by a similarity index) | yes |
| Indus and Nippur, mixed (constructed) | the shekel and the Indus unit | as Ur and the Indus sites | - |

## The inscribed weights (Ialongo et al. 2021, Dataset S01)

The unit implied by each inscribed object (mass / the number of units inscribed, the column `inscription`; `declared.inscribed()`):

| objects | inscribed | implied unit, median (quartiles) |
|---|---|---|
| Mesopotamia MBA, Ur rows | 27 | 8.49 g (8.31-8.80) |
| Mesopotamia MBA, Nippur rows | 12 | 8.36 g (8.14-8.42) |
| Mesopotamia MBA, the other sites | 5 | 8.43 g (8.41-8.53) |
| Diyala | 13 | 8.36 g (8.23-8.65) |
| Aegean LBA | 19 | 61.15 g (60.26-63.26) |
| Aegean EBA | 6 | 9.15 g (9.03-9.19) |

No inscribed weights for Ebla. The inscribed objects are part of the records the test reads, but their inscriptions are never used.
