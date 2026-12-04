"""THE STATISTICS PAPER'S STUDIES: a script of the paper's reproduce set (../../reproduce/NN_*.py) run unchanged, with the forms this
paper compares registered as variants and the results written to ../results/.

    python run.py 03_level.py --variant "gap mirror" [the script's own arguments]

The forms added to symmetros.VARIANTS (beside 'declared', 'pattern jitter', 'not blind', 'bins 1 %', 'bins 4 %'):
  'cells quarter octave', 'cells 1 octave'      the cell grid of a quarter or a whole octave (the nesting, R9)
  'one move'                                  one move between serial copies instead of ten (the same law of profiles, R3)
  'pattern jitter scaled'                     pattern jitter with the linkage 2 % min(1, 300/n): n R held constant from 300 objects on
  'gap mirror', 'gap dihedral', 'gap permutation'
                                              the gap-tree (single-linkage) nulls of gaptree.py: every node of the record's tree at the
                                              linkages L 2^k keeps or reverses its children (fixed bands), rotates and reflects them,
                                              or permutes them with their gaps; each a uniform draw on a group acting on the record (R7)
"""
import os, sys, runpy
from dataclasses import replace
HERE = os.path.dirname(os.path.abspath(__file__)); JAS = os.path.join(HERE, '..', '..', 'ancient_measures', 'scripts')
os.environ.setdefault('SYMMETROS_RESULTS', os.path.join(HERE, '..', 'results'))
sys.path[:0] = [JAS, HERE]
import numpy as np
import symmetros
from symmetros import config, null
import gaptree

D = config.DEFAULT
config.VARIANTS.update({'cells quarter octave': replace(D, grid_cell=0.25), 'cells 1 octave': replace(D, grid_cell=1.0),
                        'one move': replace(D, serial_step=1),
                        'gap mirror': replace(D, null='gap_mirror'), 'gap dihedral': replace(D, null='gap_dihedral'),
                        'gap permutation': replace(D, null='gap_permutation'),
                        'pattern jitter scaled': replace(D, null='pj_scaled')})
GAP = {'gap_mirror': lambda y, B, rng: gaptree.copies_grid(y, B, rng, 'fixed', 'mirror'),
       'gap_dihedral': lambda y, B, rng: gaptree.copies_mode(y, B, rng, mode='dih'),
       'gap_permutation': lambda y, B, rng: gaptree.copies_perm(y, B, rng)}
_copies = null.copies


def copies(y, cfg, B, rng):
    """the gap-tree nulls: B independent copies of the sorted values (each a uniform draw on the group), else the package's null"""
    if cfg.null == 'pj_scaled':                                     # pattern jitter, its linkage 2 % up to 300 objects, then shrinking as 1/n
        from symmetros import pattern_jitter                         # (n R constant: the split probability of Theorem freeze held fixed)
        R = cfg.tau*min(1.0, 300.0/len(y)); return pattern_jitter.sampler(y, R, cfg.grid_cell*np.log(2.0), B, rng), dict(log2cell=float('inf'), nbins=0)
    if cfg.null in GAP:
        o = np.argsort(y, kind='stable'); C = np.empty((B, len(y))); C[:, o] = GAP[cfg.null](np.asarray(y, float)[o], B, rng)
        return C, dict(log2cell=float('inf'), nbins=0)
    return _copies(y, cfg, B, rng)


null.copies = copies
if __name__ == '__main__':
    script = os.path.join(JAS, sys.argv[1]); sys.argv = [script] + sys.argv[2:]
    runpy.run_path(script, run_name='__main__')
