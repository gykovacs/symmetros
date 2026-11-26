# External datasets (not redistributed)

`ialongo_lago_2024/` holds the supplementary data of Ialongo, N. & Lago, G. (2024), "Consumption patterns in prehistoric Europe are
consistent with modern economic behaviour", Nature Human Behaviour 8, 1660-1675 (Supplementary Data 1 and 2,
41562_2024_1926_MOESM3_ESM.xlsx and 41562_2024_1926_MOESM4_ESM.xlsx). They are not redistributed (the .xlsx files are git-ignored):
download them from the article's supplementary information and place them here.

Used only by `reproduce/12_cqa_reference.py`, which checks the package's jitter test against the published CQArchaeo code on
the fragments of phases 2 and 3 (the first sheet of MOESM3, the file the CQArchaeo code calls DB_SI.xlsx):

    python reproduce/12_cqa_reference.py --data data/external/ialongo_lago_2024/41562_2024_1926_MOESM3_ESM.xlsx
