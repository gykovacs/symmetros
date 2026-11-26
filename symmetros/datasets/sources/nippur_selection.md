# The Nippur record

**Rule.** The record is Hafford's Open Context register (Hafford 2013, doi:10.6078/M7FT8HZG, CC BY 4.0;
`hafford_nippur_balance_pan_weights_opencontext.csv`, 299 rows) filtered only by its own object-level fields: identification,
`Has type [Label]` = weight (251; the 48 without it are cubes, eggs, pebbles, plumb bobs, a pounder, ...), and condition, the
free-text `Condition`, out where it says broken with a loss or a missing part (18 rows; the two repaired whole pieces "broken and
glued" and "broken, pieces preserved" stay). No period cut (the record is defined by the site; the three first-millennium rows
stay), and the pierced pieces, eggs and spheres catalogued as weights stay. Result: **233 rows, 233 read** (above 0.5 g), 202 below
100 g, register order. Built by `../build_records.py` (which also builds the constructed record two_hn from it).
