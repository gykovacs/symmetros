# Region-specific line sets

For the second and third levels of reading (`reproduce/07_levels.py`): each record is searched blind with the denominations documented
for its own system instead of the general set (level 2), and then with the same set and the documented unit given, widened by 2 %, with
no search (level 3). The sets are `symmetros.lines.SETS`; multiples and fractions are relative to the system's own unit. Sources and
page numbers: `docs/line_sources.md`.

| set | records | unit | lines | source |
|---|---|---|---|---|
| `meso` | Ur, Nippur, Mesopotamia MBA (other sites), Diyala, Ebla | the shekel | 1/10, 1/8, 1/4, 1/3, 1/2, 2/3, 1, 1½, 2, 3, 4, 5, 10, 20, 30, 40, 60, 120, 180, 300, 600 | Hafford 2012 pp. 37-38 (the most common multiples) and 1½ (marked, Table 7); the mina of 60 shekels (Powell 1989) |
| `indus` | Indus sites | the modal weight (13.6 g) | 1/16, 1/8, 1/4, 1/2, 1, 2, 4, 10, 20, 30, 40, 100 | Miller 2013 (with the modal weight as the unit) |
| `aegean` | Aegean LBA | the Minoan unit x (54-68 g) | 1/18, 1/12, 1/6, 1/3, 1, 3, 4, 6, 8, 12, 16, 24, 48, 288, 480 | Alberti 2003, Tav. I (p. 599), col. vi: the values of the Aegean series in units of x, with the Linear B signs at 480, 48, 16, 4, 1/3, 1/18 |
| `europe` | Bronze Age Europe | the unit of 9.4-10.2 g | 1/6, 1/3, 1/2, 2/3, 1, 1½, 2, 3, 4, 5, 6, 8, 10 | Ialongo 2025 p. 56, Fig. 4.7; Ialongo 2019 pp. 112, 118 (1/6, 1/3, 1/2 converted); the unit after Ialongo et al. 2021 p. 4 |
| `judah` | Gezer | the Judahite shekel (174.9 grains) | 1/2 (beqa), 2/3 (pym), 5/6 (nsf), 1, 2, 4, 8, 12, 16, 24, 40 | Kletter 1998 (the inscribed weights) |
| `foot` | Erechtheion | the foot | 1/16, 1/4, 1/2, 1, 1½, 2, 2¼, 3, 4, 5, 6, 8, 13 | Pakkanen 2007 (the inscribed block dimensions) |
| `viking` | Kaupang | the þveiti, ½ ertog (4 g) | 1, 2, 3, 4, 5, 6, 7, 8, 10, 48 | the marks of Pedersen 2008 Tab. 6.13 p. 154 and the Norelund set (Kilger 2008 Tab. 8.8 p. 306); the þveiti as ½ ertog after Kilger 2008 p. 316 (a hypothesis); 1 mark = 8 øre = 24 ertogs (Kilger 2008 pp. 280, 307) |
| `viking_ore` | Viking inset weights | the øre (6 þveiti) | the `viking` series divided by 6 | as `viking`; the øre as the documented unit of the inset weights (Hadley et al. 2026 sec. 6) |
| `roman` | Roman Britain, inscribed weights | the libra | 1/24, 1/12, 1/6, 1/4, 1/3, 5/12, 1/2, 7/12, 2/3, 3/4, 5/6, 11/12, 1, 2, 3, 5, 7, 10 | the libra and its twelfths (the Roman names of the fractions, Crawford 1974 vol. I p. 6; the table of fractions in the introduction to RIB II 2412; 1/24 the semuncia); multiples with the unit stated: 7 (p(ondo) vii, RIB 2412.117) and the cast denominations of Rome, dupondius 2, tressis 3, quincussis 5, decussis 10 (Crawford 1974) |
| `attic` | Athenian Agora, lead weights | the stater | 1/16, 1/12, 1/8, 1/6, 1/4, 1/3, 1/2, 1, 2 | Lang & Crosby 1964 p. 4 (the table of standards) and the weights' legends |
| `yard` | (stone circles: defined, see below) | the megalithic yard (2.72 ft) | 1/2 and the whole yards 1-200 | Thom 1967 (whole yards; the record reaches about 130) |

The stone circles and the Aegean Early Bronze Age keep the general set (`core`) at levels 2 and 3 (`07_levels.REGION`), with their
documented units given at level 3. The ring and rib ingots have no documented series (one standard, Kuijpers & Popa 2021) and are read
with the general set only.

Two caveats. The `europe` set is dense, and the test pays for it in power. The `aegean` set leans on the Linear B table, which is a
textual system of the Late Bronze Age and does not write x itself (Alberti 2003 p. 599).
