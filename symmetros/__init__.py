"""symmetros: tests for unit systems (multiples and fractions of an unknown unit) in records of ancient measures.

    import symmetros
    x = symmetros.data.load('two_hn')
    r = symmetros.test(x, B=999, seed=symmetros.seed_of('two_hn'))     # the test at one seed: r.p, r.unit
    a = symmetros.analyse('two_hn')                                    # the reading: the first system, then one further system
    print(a); a.table(); a.plot()

The declared form is Config(): the written values, the level-set null on 2 % bins, the integrated alignment profile, one further
system with the first pinned and the test conditioned on its reading.  The variations are options of Config (and of analyse):

    the values         precision='as written' (declared) | 'neighbour' (a latent draw; then analyse(draws=8))
    the null           null='levelset' (declared) | 'pattern_jitter'
    its bin width      width_rule='fixed' (2 %, declared) | 'mismatch' (chosen from the record)
    presets            config.VARIANTS: 'declared', 'pattern jitter', 'own width', 'not blind', 'bins 1 %', 'bins 4 %'

Modules: config (every option), precision (the written steps and the latent draw), null (the level-set null; dispatches to
pattern_jitter), pinned (the null with level sets held), width (the bin width chosen from the record), profile (the statistic), lines (the line sets), inference (the test), systems (a further system), naming (the level sets of a count
profile, the naming of a unit), unit (a unit refined, with its interval), analysis (the reading), data (the records and their mixtures), declared (the declared set, documented units, inscribed weights), simulate (the simulated record families), surrogates
(record-specific surrogates), baselines (the quantogram tests: Kendall's, the jitter test of CQArchaeo, Broadbent's, Pakkanen's),
studies (running many tests in parallel, results written as they arrive)."""
from .config import Config, DEFAULT, VARIANTS
from .inference import test, Result, seed_of
from .analysis import analyse, Analysis, System
from . import precision, null, pattern_jitter, profile, width, lines, inference, naming, pinned, systems, unit, data, declared, simulate, surrogates, baselines, studies

__all__ = ['Config', 'DEFAULT', 'VARIANTS', 'test', 'Result', 'seed_of', 'analyse', 'Analysis', 'System', 'precision', 'null', 'pattern_jitter', 'profile',
           'width', 'lines', 'inference', 'naming', 'pinned', 'systems', 'unit', 'data', 'declared', 'simulate', 'surrogates', 'baselines', 'studies']
__version__ = '1.8.0'
