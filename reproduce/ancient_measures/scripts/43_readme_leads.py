"""The package README's figure of the records read in parts: the paper's leads figure (40_paper_figures.py, fig_leads; results from
26_leads.py), drawn as a PNG into the package's figures/readme/ (the package checked out beside this repository; --out: another folder).
    python 43_readme_leads.py     -> figures/readme/leads_a.png of this repository"""
import os, sys, argparse, importlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ap = argparse.ArgumentParser(); ap.add_argument('--out', default=os.path.join(HERE, '..', '..', '..', 'figures', 'readme')); OUT = ap.parse_args().out; sys.argv = sys.argv[:1]
F = importlib.import_module('40_paper_figures'); plt = F.plt
def save(fig, name): os.makedirs(OUT, exist_ok=True); fig.savefig(os.path.join(OUT, name.replace('fig7_', 'leads_').replace('.pdf', '.png')), dpi=170, bbox_inches='tight', facecolor='white'); plt.close(fig)
F.save = save; F.fig_leads()
