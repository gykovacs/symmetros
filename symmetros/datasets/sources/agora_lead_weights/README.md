# Athenian Agora: marked lead weights (Athenian system)

**Source.** Lang, M. & Crosby, M. (1964). *Weights, Measures and Tokens*. The Athenian Agora X. Princeton: American School of Classical Studies at Athens. Open-access PDF https://www.ascsa.edu.gr/uploads/media/oa_ebooks/oa_agora/Agora_X.pdf (JSTOR digitisation). Table "Weights and standards", pp. 13-14.
**Licence.** The PDF is stamped "For personal use only. License: CC-BY-NC-ND." Values here are facts extracted for non-commercial research; do not redistribute without checking.
**Raw.** `raw/agora_X_pp13-14_marked_lead_weights_pdftotext.txt` (pdftotext -layout of the PDF, the table lines). PDF copied to the literature folder as Lang_Crosby_1964_AgoraX_WeightsMeasuresTokens.pdf.
**Measured.** Mass (g) of the marked lead weights LW 1-58 found in the Agora, Hellenistic-Roman (mostly 3rd-1st c. BC), with relief symbol (wheel, astragalos, dolphin, amphora, tortoise, crescent, cornucopia) and weight legend (stater, mna, one-third, one-fourth, ...). The table also gives, in parentheses, the stater (or dimnoun) weight each implies; fraction_of_stater = mass / that value.
**Claimed unit.** A stater of ~900 g on the "105-drachm standard" etc.; the book stresses that the standard drifts over time (stater 1568 g down to 796 g); symbols = denominations (wheel 2 staters, astragalos stater, dolphin mna = 1/2, amphora 1/3, half-amphora 1/6, tortoise 1/4, half-tortoise 1/8, crescent 1/6 mna...). The denomination of each piece is known from its marks; the absolute unit varies a lot.

| file | n |
|---|---|
| agora_lead_weights.csv | 50 (the two pieces marked * as tampered in antiquity removed) |
| agora_lead_weights_with_tampered.csv | 52 |

**Cleaning.** Lines parsed by regex; LW 25 (symbol on the next line) fixed by hand from the text (Half-amphora, One-sixth, stater 939). Broken pieces LW 7, 15, 23, 48, 50, LW 49 and drachm pieces LW 59-61 are not in the table (book p. 14). The bronze weights (BW), 15 Roman-system lead weights and 24 unmarked lead weights in the catalogue (pp. 25 ff.) are not extracted.
