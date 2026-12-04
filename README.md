<h1 align="center">symmetros</h1>

<p align="center">
  <b>Is there a unit system hidden in this record of ancient measures?</b><br>
  A blind, exact test that finds the unit, without being told where to look.
</p>

<p align="center">
  <img alt="version 1.8.0" src="https://img.shields.io/badge/version-1.8.0-0b5cad">
  <img alt="python 3.10 or later" src="https://img.shields.io/badge/python-3.10%2B-0b5cad">
  <img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-2da44e">
  <img alt="40 tests" src="https://img.shields.io/badge/tests-40%20passing-2da44e">
  <img alt="19 records included" src="https://img.shields.io/badge/records-19%20included-8250df">
  <img alt="exact" src="https://img.shields.io/badge/p--values-exact-d1242f">
</p>

<p align="center">
  <img src="figures/readme/hero.png" alt="The Nippur record of 233 balance weights, three of its copies under the null, and the record's alignment score far above the scores of 999 copies" width="100%">
</p>

Shared units of weight and length are some of the best evidence we have for ancient trade, administration and contact. But for most
surviving weights the unit is not written on them: it has to be read from their masses. The tools in use compare a record with
smoothed or jittered versions of itself, and real records are clustered, so a cluster and a unit look alike to them.

**symmetros** asks one question of a record, with no unit given: *are the objects arranged on a lattice — multiples and simple
fractions of one unit — more than the record's own shape would produce by chance?* If they are, it names the unit, tells you which
objects carry it, and looks again in what remains for a second system.

```python
import symmetros

a = symmetros.analyse('nippur')      # one of the bundled records, or any array of positive values
print(a)                             # each system: p-value, the unit named, the same lattice's other units
a.plot()                             # the record, dissected: the objects of each system on its lattice
```

<table>
<tr>
<td align="center" width="25%"><h3>🎯 Blind</h3>No unit, range or tolerance is supplied. Every unit is searched, and the search is paid for inside the test.</td>
<td align="center" width="25%"><h3>⚖️ Exact</h3>The p-value is the record's rank among copies exchangeable with it. No asymptotics; checked by enumeration.</td>
<td align="center" width="25%"><h3>🏔️ Shape-aware</h3>The copies keep every pile and hump of the record and only move them, so clusters alone never produce a reading.</td>
<td align="center" width="25%"><h3>♻️ Reproducible</h3>Every number of the paper comes from a script with fixed seeds, in <a href="reproduce/"><code>reproduce/</code></a>.</td>
</tr>
</table>

---

## ✨ What it reads

Seventeen published records, from Mesopotamia and the Indus to Viking Scandinavia and megalithic Britain, each read **blind** at
1999 copies ([`reproduce/ancient_measures/scripts/01_read.py`](reproduce/ancient_measures/scripts/01_read.py)). **Eleven are read, each at its documented unit or a simple multiple or fraction of it.** The interval is the
unit's widened 95 % resampling interval (`reproduce/27_unit_intervals.py`; the widening calibrated by `reproduce/32_unit_coverage.py`).

| | Record | Objects | p | Unit named | 95 % interval | Documented unit |
|:-:|---|---:|---:|---:|:-:|---|
| 🏛️ | Ur | 320 | .0005 | **8.31 g** | 8.22–8.34 | the Mesopotamian shekel |
| 🏛️ | Nippur | 233 | .0005 | **8.30 g** | 8.25–8.37 | the Mesopotamian shekel |
| 🏛️ | Mesopotamia MBA, other sites | 488 | .003 | **8.29 g** | 8.12–8.35 | the Mesopotamian shekel |
| 🏛️ | Diyala | 113 | .048 | **16.8 g** | 16.3–17.3 | two shekels |
| 🌊 | Indus sites | 408 | .003 | **27.3 g** | 27.1–27.3 | twice the Indus unit |
| ⛵ | Aegean LBA | 393 | .003 | **92.9 g** | 92.1–93.8 | ten Levantine shekels, or one Egyptian deben |
| 🏺 | Athenian Agora, lead weights | 50 | .013 | **112 g** | 106–115 | an eighth of the stater |
| 📐 | Erechtheion (lengths) | 21 | .0005 | **130 cm** | 130–135 | four feet |
| 🦅 | Roman Britain, inscribed weights | 101 | .0005 | **324 g** | 318–329 | the libra |
| ⚖️ | Gezer | 174 | .046 | **695 gr** | 689–712 | half an Egyptian deben (five qedet), equally four Judahite shekels |
| 🛡️ | Kaupang | 375 | .009 | **7.84 g** | 7.65–7.99 | the ertog, twice the documented þveiti |

Not read: the stone circles (.061), Bronze Age Europe (.094), the Viking inset weights (.34), the ring and rib ingots (.47), Ebla
in the Early Bronze Age (.50) and the Aegean Early Bronze Age (.77). An agreement is generous: a unit drawn at random agrees with
the documented unit in 16–33 % of the range searched for most records, 71 and 81 % for Kaupang and the Aegean LBA. p = .0005 is the smallest attainable with 1999 copies. Seven of the eleven have units
attested by texts or marks (their values in part from inscribed weights, some in these records); that all of them agree has a chance
of about one in 200, counted by distinct standard (`reproduce/35_agreement_chance.py`). The Erechtheion, whose foot length was
estimated from these dimensions, is a positive control.

## 🔍 What it opens: records read in parts

A record compiled from several contexts can hold more than its whole shows. Split by a field of its source table — a site, a type,
a size class — each part is read as a record of its own (`reproduce/26_leads.py`; every split, 47 parts and 95 readings, in
`results/leads_holm.json`, adjusted by Holm's method within each record and over all 95). The splits follow fields the source
authors recorded (one grouping is ours: the Aegean wrecks against the land sites), so the parts recover distinctions already drawn in
the literature, now by a rule anyone can rerun. The examples below were chosen after the readings, as illustrations. With 1999
copies the adjustment over all 95 readings cannot go below 95/2000 = .0475; eight readings reach that floor.

**The Late Bronze Age Aegean: cargoes and sites.** The whole record, which joins the weights of the Uluburun and Cape Gelidonya
wrecks to those of Aegean sites, is read blind at 92.9 g, ten Levantine shekels or one Egyptian deben, and told the shekel (adjusted
p .042); told the Aegean unit it is not read. Split by context, the Aegean sites carry a lattice blind (.042; a random unit would
match the Aegean unit's wide range 83 % of the time) and are read told the Aegean unit (.015), not told the shekel; the wrecks point
to the same ten shekels, but are not read after the adjustment (.078), nor is Cape Gelidonya alone. The split finds the Aegean unit at
the land sites; it does not show the wrecks' standard. Alberti (2003) finds the cargoes' eastern standards coexisting with the Aegean
unit and converted to it.

**Bronze Age Europe, once its two orders of magnitude are separated.** Three fifths of the record are hanging weights of the mina
range, and the whole is not read blind at the declared settings (.094; with 1 % bins it is, .004). Ialongo (2025) assigns each type to
a shekel-range or a mina-range size class and inferred his 9.6 g shekel from the first; split by these classes, the shekel-range types
are read blind at 3.19 g (adjusted .018; over all 95 readings at the floor, .0475), a lattice that holds a third of 9.58 g and
equally half of the 6.4 g unit Pare proposed; a random unit agrees with the European unit 54 % of the time, so the reading is
consistent with his shekel, in the class it was inferred from, rather than a confirmation. The hanging weights are read neither blind
nor told the mina of 445 g.

<p align="center"><img src="figures/readme/leads_a.png" width="100%" alt="The Middle Bronze Age Mesopotamian weights outside Ur and Nippur by site: Kültepe, Ishchali and Larsa on the shekel, Ebla not read"></p>

**Kültepe in Anatolia** carries the Mesopotamian shekel the Old Assyrian texts name, blind (adjusted .007) and told it (.004), a check
against a known answer; Ishchali and Larsa carry it told the shekel; Ebla's 94 Middle Bronze Age weights are not read, as expected if
Ebla kept its own shekel of about 7.8 g (p values in the figure unadjusted).

## 📊 How far it can be trusted

Measured on simulated records whose content is known, every record as drawn, beside pattern jitter and the four quantogram tests,
run blind in a standardised form (they were designed to check an expected unit, not for blind detection); power is counted on the records every test has read, each test's level on all the level records it has read (`reproduce/03`,
`08`, `13`, `31`, `33`, `42`).

|  | this test | pattern jitter | quantogram tests |
|---|:-:|:-:|:-:|
| **Level** on generated records without a system, as drawn (20,000 at 30–3000 objects) | **4.8 %** | 5.2 % | blind: 80–100 % on clustered records of 300 objects |
| **Level** on records replaced by one of this test's own copies (the exactness check; 20,000) | **5.0 %** | (not its own null) | |
| **Power** at 3000 objects, a system holding a fifth at 1 % scatter, smooth / realistic piles, calibrated / dense, smooth (50 records a cell) | **96 % / 44 % / 62 %** | 4 % / 14 % / 50 % | not power where they do not hold their level |
| **Told the documented unit**, without a system (300 objects): at the unit (within 3 % of it, its half or its double); every rejection | 3–8 % | | 0–2 % and 0–10 % on flat and smooth records; 6–13 % and 67–92 % on clustered ones |

Its limits are stated: a system holding a tenth of a small record, a system outweighed by tight piles belonging to none, two versions
of one standard a few per cent apart, values written coarsely. A second system can be read, with limited power, and the further step
reads a false one in 6.3 % of simulated one-system records.

## 🧭 How it works

```mermaid
flowchart LR
    A["The record<br/>as written"] --> B["2 % bins<br/>read as level sets"]
    B --> C["Copies: every level set<br/>re-placed inside its parent"]
    B --> D["Alignment score<br/>over all units and tolerances"]
    C --> D
    D --> E{"Rank of the record<br/>among its copies"}
    E -->|"p ≤ .05"| F["A system: its unit,<br/>its interval, its objects"]
    F --> G["Pin its piles,<br/>test the rest again"]
    E -->|"p > .05"| H["No system read"]
```

1. **The record as written.** The values are taken as recorded; nothing is redrawn or smoothed.
2. **The null keeps the shape and breaks the arrangement.** The record is binned at 2 % on the log axis and read as level sets piled on
   each other. A copy re-places every level set inside its parent, keeping their order and each centre in its half-octave cell. Every
   pile and hump survives; only where they sit relative to each other changes. Pattern jitter is the one-level member of this
   family; level-set jitter extends it to dense records.
3. **The statistic sees what the null holds.** For every candidate unit, the objects near the unit's lines are compared with what
   the record's own density gives there, over ten tolerances, and the units are combined into one score.
4. **The p-value is a rank:** the record's score among the scores of its copies.

<details>
<summary><b>The method in full</b></summary>

<br>

- **The values as written.** The written values are the configuration, on a fine log grid (a 200th of a bin). *Condition of use:*
  the values must be written finely; records heaped on round values carry the recorder's own lattice (`symmetros.precision`).
- **The null: level-set jitter** (`symmetros.null`, `docs/null.md`). The values are binned at 2 % from the record's smallest
  value and read as level sets. The root and the level sets touching the first or last bin are held; every other level set is
  re-placed uniformly inside its parent's stretch, keeping order, at least one empty bin from its neighbours, its centre in its cell
  of a fixed half-octave grid. Every object moves with the level set at its height. The copies are the states of one chain of moves
  through the record, the record at a random position in it, ten moves between consecutive copies (serial Besag & Clifford). Each
  move is an exact uniform draw over a fixed set, so the record and its copies are exchangeable and the test is exact.
- **The statistic: the integrated alignment profile** (`symmetros.profile`). For a unit and a tolerance, the objects within the
  tolerance of the unit's lines (`symmetros.lines`) are counted against the configuration's own density there; the standardised excess
  is averaged over ten tolerances and the units are mixed. Objects are spread evenly inside their bins first, so the score is a
  function of the bin counts.
- **A further system** (`symmetros.systems`, `symmetros.pinned`). After a system is read, its piles are pinned and the rest moves
  under the same null; only copies in which the first system is read exactly as in the record are admitted. The step is exact for its
  own null, as a reading taken together with the first.
- **The unit.** A lattice is known only up to its alias group (the unit, half, double, …); a system is reported with the units of its
  lattice and named by the largest excess on 1/2, 1, 2 and 3, with a resampling interval (`symmetros.unit`).

</details>

## 🚀 Install and use

```bash
pip install "git+https://github.com/gykovacs/symmetros@v1.8.0"     # the release: numpy, scipy, numba, pandas, matplotlib

git clone https://github.com/gykovacs/symmetros && cd symmetros     # or a checkout, with the tests
pip install -e ".[test]" && pytest                                  # 40 tests, a few minutes
python examples/read_a_record.py ur                                 # read a bundled record
```

```python
import symmetros

a = symmetros.analyse('aegean_lba')        # 19 bundled records, or your own array of positive values
a.systems[0].p, a.systems[0].unit          # the first system
a.table()                                  # one row per object: value, system (0 = none), group
a.plot()                                   # the dissected record

x = symmetros.data.load('nippur')
r = symmetros.test(x, B=999, seed=1)       # the first test alone: r.p, r.unit
```

`analyse(values, cfg=Config(), B=999, seed=0, max_systems=2, alpha=.05)` takes any array of positive values.

<details>
<summary><b>⚙️ Options</b></summary>

<br>

Every option is a field of `symmetros.Config`; `Config()` is the declared form. `symmetros.VARIANTS` names the forms the studies
compare, and every study script in `reproduce/` takes `--variant "<name>"`.

| what | declared | alternatives |
|---|---|---|
| the null | `null='levelset'` | `'pattern_jitter'` (variant `'pattern jitter'`) |
| the bin width | `bin_width=log(1.02)` | another width (variants `'bins 1 %'`, `'bins 4 %'`) |
| where the grid starts | `anchor=0`: at the smallest value | a fraction of a bin lower (the sensitivity study) |
| what the statistic sees | `blind=True`: the bin counts | `False`: the positions inside the bins (variant `'not blind'`) |
| the further step | `moves=200` checked moves per copy | another number (exact for any) |
| the unit searched | blind | `units=(lo, hi)`: a documented range, told the unit |
| the lines | `lineset='core'`: the general set | a region's own series (`meso`, `indus`, `aegean`, `europe`, `judah`, `foot`, `viking`, `roman`, `attic`) |

```python
from dataclasses import replace
symmetros.analyse('nippur', replace(symmetros.Config(), null='pattern_jitter'))
symmetros.analyse('kaupang', replace(symmetros.Config(), lineset='core', units=(7.5, 8.5)))   # told the unit
```

</details>

<details>
<summary><b>📚 The records</b></summary>

<br>

`symmetros/datasets/records/*.csv` and `symmetros/datasets/records.json` hold the records, `symmetros/datasets/SOURCES.md` their sources,
`symmetros/datasets/sources/` the source tables, and `symmetros/datasets/build_records.py` builds every record from its source table, filtered only by the table's own fields. `symmetros.declared`
defines the declared set, the constructed illustration, and the documented units with their sources
(`docs/documented_units.md`).

</details>

<details>
<summary><b>♻️ Reproducing every result</b></summary>

<br>

The scripts that reproduce every number, table and figure of the papers built on this package, with their saved results and the
tables and figures they write, are in [`reproduce/`](reproduce/), one folder a paper (see its README). Script names such as
`reproduce/01_read.py` on this page, in the docs and in the docstrings refer to `reproduce/ancient_measures/scripts/`. The package's own pieces for such studies: `symmetros.studies` runs
many tests in parallel and writes results as they arrive (`results/<study>.partial.jsonl`, then `results/<study>.json`, in the folder
`SYMMETROS_RESULTS`, by default `./results`), resumes where it stopped, and refuses rows of another study signature;
`symmetros.simulate` draws the simulated families as fixed functions of (family, record number).

</details>

<details>
<summary><b>🗂️ Layout</b></summary>

<br>

| path | content |
|---|---|
| `symmetros/` | the package |
| `symmetros/datasets/` | the records, their source tables, the parsers and the Petrie transcription pipeline that made them |
| `examples/` | reading a record |
| `figures/readme/` | the figures of this page (`hero.py` draws the first; the second is the paper's leads figure) |
| `docs/` | the null, the line sources, the region line sets, the documented units |
| `reproduce/` | one folder a paper: its scripts, saved results, and the tables and figures they write |
| `tests/` | exactness of the null by enumeration, its invariants, the pinned null, the statistic, systems, the simulated families, the quantogram tests |

</details>

## Licence

MIT. The sources of the records are listed in `symmetros/datasets/SOURCES.md`.
