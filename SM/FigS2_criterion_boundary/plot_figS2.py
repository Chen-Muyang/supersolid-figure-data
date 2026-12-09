"""SM Fig. S2: criterion boundary versus energy boundary near the dWC edge of Fig. 1(b) (lambda = 1.5).

(a) Delta_X versus d/a for several m_h/m_e: TDHFB of the dWC (lines) and HFB of the SS(K) (squares).
(b) d/a at Delta_X = 0 versus m_h/m_e, with the SS|dWC and EC|dWC brackets of the Fig. 1(b) grid.

Method A (dWC only):  Delta_X^A = mu_cr - max_P xi_X(P),  xi_X(P) = 2 mu_mid - hbar omega^rem_P(mu_mid)
Method B (HFB SS at nu = 1-x):  Delta_X^B = s(0+),  s(x) = [e(x) - e_dWC]/x

See raw/phase/criterion for the screened pole and relaxed state energies.
"""
import sys, json, glob
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO/'common'))
from rs_common import *   # noqa: F401,F403  main-text style (Arial, 8 pt)
import panels as _panels, redblue
redblue.patch(_panels)
from panels import axes_inches
from redblue import BLUE, RED, PURPLE, tint
PHASE_FILL = redblue.PHASE_FILL
HERE = Path(__file__).resolve().parent   # rs_common also defines HERE
DATA = HERE/'data'
sys.path.insert(0, str(REPO/'raw/phase'))
from observables import criterion_boundary
table, bound = criterion_boundary()
# ---------------------------------------------------------------- figure
W, H = 4.85, 2.05
fig = plt.figure(figsize=(W, H))
ax = [axes_inches(fig, [.52, .36, 1.83, 1.42]), axes_inches(fig, [2.92, .36, 1.83, 1.42])]
a = ax[1]   # boundary panel on the right, (b)
for b in bound:
    m = b['m']; br = b['map_bracket']
    if br:
        a.plot([m, m], br[:2], '-', color=PHASE_FILL['SS' if br[2] == 'SS' else 'EC'], lw=4.5, solid_capstyle='butt', zorder=1,
               label={'SS': 'Fig. 1(b): SS | dWC', 'EC': 'Fig. 1(b): EC | dWC'}[br[2]] if m in (0.1, 0.8) else None)
sel = [b for b in bound if b['d_X_A'] is not None]
a.plot([b['m'] for b in sel], [b['d_X_A'] for b in sel], 'o-', color=PURPLE, ms=3.2, lw=0.9, label=r'TDHFB $\xi_X(\mathrm{K})$', zorder=3)
sel = [b for b in bound if b['d_X_B'] is not None]
a.plot([b['m'] for b in sel], [b['d_X_B'] for b in sel], 's', color='k', ms=4.8, mfc='none', mew=0.8, label=r'HFB $\mathcal{E}_{\mathrm{SS}}(x)$', zorder=4)
a.set_xscale('log'); a.set_xticks([0.1, 0.2, 0.5, 1.0]); a.set_xticklabels(['0.1', '0.2', '0.5', '1']); a.minorticks_off()
a.set_xlabel(r'$m_h/m_e$'); a.set_ylabel(r'$d/a$ at $\Delta_X=0$'); a.set_xlim(0.085, 1.2); a.set_ylim(0.24, 0.41)
a.legend(loc='lower right', frameon=False, fontsize=6.5, handlelength=1.5, borderaxespad=0.2)
a = ax[0]   # Delta_X panel on the left, (a)
a.axhline(0, color='k', lw=0.6)
SHOW_B = [0.1, 0.15, 0.2, 0.5, 1.0]   # (a) shows five of the nine masses; 0.3, 0.4, 0.65, 0.8 overlap 0.5 and 1 (all nine are in (b))
_pu = np.array(matplotlib.colors.to_rgb(PURPLE))
cols = [tuple(1-(1-_pu)*(1-t)) if t >= 0 else tuple(_pu*(1+t)) for t in np.linspace(.6, -.45, len(SHOW_B))]   # light (small m) -> dark purple
for m, c in zip(SHOW_B, cols):
    TB = [t for t in table if t['m'] == m and 'Delta_X_B' in t]
    lo, hi = min(t['d'] for t in table if t['m']==m), max(t['d'] for t in table if t['m']==m)
    T = [t for t in table if t['m'] == m and 'Delta_X_A' in t and lo-1e-9 <= t['d'] <= hi+1e-9]   # TDHFB over the HFB range
    a.plot([t['d'] for t in T], [t['Delta_X_A'] for t in T], '-', color=c, lw=0.9, label=f'{m:g}')
    a.plot([t['d'] for t in TB], [t['Delta_X_B'] for t in TB], 's', color=c, ms=3.4, mfc='none', mew=0.7)
a.set_xlabel(r'$d/a$'); a.set_ylabel(r'$\Delta_X$ (mRy)'); a.set_ylim(-7.2, 4.2); a.set_yticks([-6, -3, 0, 3]); a.set_xlim(.24, .41)
a.legend(title=r'$m_h/m_e$', loc='lower right', frameon=False, fontsize=6.5, ncol=1, handlelength=1.0, columnspacing=0.6, title_fontsize=6.5, borderaxespad=0.2, labelspacing=0.25)
for x, l in zip(ax, 'ab'):
    x.tick_params(pad=2); panel_title(fig, x, l)
redblue.arial_kpoints(fig)
out = REPO/'output'/'FigS2.pdf'
out.parent.mkdir(exist_ok=True)
fig.savefig(out); plt.close(fig)
print(out)
