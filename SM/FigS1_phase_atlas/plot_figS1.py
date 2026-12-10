"""Fig. S1. Factorized-screening measurements at the manuscript's displayed fillings and phase labels."""
import csv
from phase_maps import *   # noqa: F401,F403
from matplotlib.colors import LinearSegmentedColormap, Normalize, LogNorm
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from panels import horizontal_colorbar


def key(r):
    return tuple(round(float(r[name]), 6) for name in ('mh_over_me', 'lambda', 'd_over_a'))


coherence = {pkey(r['parameters']): r['coherence_C2'] for r in rows}
with (DATA/'ss_tdhfb_stability.csv').open() as stream:
    hessian = {key(r): r for r in csv.DictReader(stream)}
with (DATA/'ss_stiffness.csv').open() as stream:
    rho = {key(r): float(r['rho_s_mRy']) for r in csv.DictReader(stream)}
with (DATA/'ss_branch_energies.csv').open() as stream:
    margin = {key(r): 1000 * (min(float(r['E_normal_Ry']), float(r['E_EC_Ry'])) - float(r['E_SS_Ry']))
              for r in csv.DictReader(stream)}
ss_keys = {k for k, phase in PD1.items() if is_ss(phase)}
assert hessian.keys() == rho.keys() == margin.keys() == ss_keys
negative_hessian = set()
for k, r in hessian.items():
    if r['classification'] in ('negative_direction', 'negative_direction_at_K'):
        assert float(r['rayleigh_mRy']) < 0
        negative_hessian.add(k)
    elif r['classification'] != 'positive_N18_sampled_path':
        raise ValueError(f"Unresolved screened Hessian at {k}")

cmap = LinearSegmentedColormap.from_list('seq', ['#FFFFFF', redblue.tint(PURPLE, .35), PURPLE,
                                                 tuple(.7*np.array(matplotlib.colors.to_rgb(PURPLE)))])
NORM_C, NORM_R = Normalize(0, 1), Normalize(0, 1.2)
NORM_E = LogNorm(.001, 1, clip=True)
NA = '#E3E3E3'
DOTS = dict(marker='o', ms=1.15, mew=0, mfc='#3C3C3C', alpha=.5)
HATCH, HATCH_COL = '////', '#4A3A5C'
matplotlib.rcParams['hatch.linewidth'] = .45

W = 7.0
pw = 1.53
ph = pw*PH/PW
X0, DX = .40, pw+.12
Y2 = .38
Y1 = Y2 + ph + .40
H = Y1 + ph + .52
fig = plt.figure(figsize=(W, H))
CB = (.46, .035)

for cut, y0, letters, title in [('lam', Y1, 'abcd', r'$\lambda=1.5$'), ('d', Y2, 'efgh', r'$d/a=0.365$')]:
    for col, letter in enumerate(letters):
        x0 = X0 + col*DX
        ax = axes_inches(fig, [x0, y0, pw, ph])
        tt = title if col == 0 else ''
        if col == 0:
            draw_cut(fig, ax, cut, letter, labels=True, dots=True, dot_style=DOTS,
                     hatch=lambda phase, k: k in negative_hessian, title_text=tt)
            for line in ax.lines:
                line.set_zorder(1.5)
        elif col == 1:
            draw_cut(fig, ax, cut, letter, color=lambda ph_, k: cmap(NORM_C(coherence[k])), title_text=tt)
            norm, ticks, lab = NORM_C, [0, .5, 1], r'$\mathcal{C}^2$'
        elif col == 2:
            draw_cut(fig, ax, cut, letter, color=lambda ph_, k: cmap(NORM_R(abs(rho[k]))) if is_ss(ph_) else NA,
                     hatch=lambda ph_, k: is_ss(ph_) and rho[k] < 0, title_text=tt)
            norm, ticks, lab = NORM_R, [0, .6, 1.2], r'$\rho_s$ (mRy)'
        else:
            # Clip signed margins to the original log color scale, including values below zero.
            draw_cut(fig, ax, cut, letter, color=lambda ph_, k: cmap(NORM_E(margin[k])) if is_ss(ph_) else NA,
                     title_text=tt)
            norm, ticks, lab = NORM_E, [.001, .01, .1, 1], r'$\Delta E$ (mRy)'
        for patch in ax.patches:
            if patch.get_hatch():
                patch.set_edgecolor(HATCH_COL)
        if col > 0:
            ax.set_ylabel(''); ax.tick_params(labelleft=False)
            cb = horizontal_colorbar(fig, ScalarMappable(norm=norm, cmap=cmap),
                                     [x0+pw-CB[0], y0+ph+.118, *CB], ticks, lab)
            cb.ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
            if col == 3:
                cb.set_ticks(ticks, labels=[r'$\leq\!0.001$', '', '0.1', '1'])
        if cut == 'lam':
            ax.set_xlabel(''); ax.tick_params(labelbottom=False)

handles = [Patch(fc=FILL['SS_K'], ec=HATCH_COL, lw=0, hatch=HATCH),
           Line2D([], [], ls='none', **dict(DOTS, ms=2.0)), Patch(fc=NA, ec='none')]
fig.legend(handles, ['Hessian not positive definite', 'computed point', 'not supersolid'],
           loc='upper center', bbox_to_anchor=(.5, 1.0), ncol=3, frameon=False, fontsize=7,
           handlelength=1.4, handleheight=1.0, columnspacing=1.6, borderaxespad=.2)
redblue.arial_kpoints(fig)
out = REPO/'output'/'FigS1.pdf'
out.parent.mkdir(exist_ok=True)
fig.savefig(out)
plt.close(fig)
print(out)
