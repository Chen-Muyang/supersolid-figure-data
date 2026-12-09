"""Fig. 1: electron-hole bilayer concept (a) and phase diagrams (b) at lambda=1.5 and (c) at d/a=0.365.

The raw candidate energies determine the screened rank. The display_class column reproduces the manuscript colors. At two displayed K cells a
finite-momentum EC has lower energy. Four displayed EC(c) cells have finite pair momentum and
unassigned continuous-rotation angular momentum. Each comparison uses the sampled plane-wave and momentum grid. Each sampled coordinate supplies one rectangle in the corresponding cut.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = HERE/'data'
sys.path.insert(0, str(REPO/'common'))
from rs_common import *   # noqa: F401,F403
import panels as _panels, redblue
redblue.patch(_panels)
PHASE_FILL = redblue.PHASE_FILL
from collections import Counter
from matplotlib.patches import Rectangle

W, H = 7.0, 2.05
fig = plt.figure(figsize=(W, H))

# The finished illustration is a separate vector asset. The two maps below
# are drawn independently from the screened-ranking and display table.
# ---------------------------------------------------------------- (b,c) phase maps
import csv
sys.path.insert(0, str(REPO/'raw/phase'))
from observables import coordinate, phase_winners
winners = phase_winners()
rows = []
for r in csv.DictReader(open(DATA/'phase_diagram_points.csv')):
    lbd, mass, distance = coordinate(r)
    winner = winners[lbd, mass, distance]['phase']
    display = r['display_class']
    if winner != display and (winner, display) not in (('EC_finite_q', 'EC_c'), ('EC_finite_q', 'SS_K')):
        raise ValueError(f"Unexpected display class {display} for {winner} at {(lbd, mass, distance)}")
    rows.append(dict(parameters=dict(lbd=lbd, mass_h_over_e=mass, distance_a=distance),
                     phase=winner.split('_')[0], figure_class=display))
assert len(rows) == 287
# Colors and marker locations use the same convention as the two published cuts.
FILL = dict(PHASE_FILL, SS_K=PHASE_FILL['SS'], SS_Gamma=redblue.tint(redblue.PURPLE, .36),
            EC_c=PHASE_FILL['EC'], EC_n=redblue.tint(redblue.BLUE, .45))
XL = (.09, 2.15)
PB, PH, PW = .36, 1.42, 1.83          # bottom, height, width of each map (in)
b = axes_inches(fig, [2.84, PB, PW, PH])
c = axes_inches(fig, [5.09, PB, PW, PH])


def edges_geo(v, lo, hi):
    v = np.asarray(v); return np.r_[lo, np.sqrt(v[1:]*v[:-1]), hi]


def edges_lin(v, lo, hi):
    v = np.asarray(v); return np.r_[lo, (v[1:]+v[:-1])/2, hi]


# cut definitions: (fixed key, value, vertical key, ylim, yticks, ylabel, title, labels, reps)
CUTS = {
    'b': ('lbd', 1.5, 'distance_a', (.1, 1), [.2, .4, .6, .8], r'$d/a$', r'$\lambda=1.5$',
          [('dWC', .62, .62), ('EC(c)', .78, .19)],
          [('EC', .25, 'o'), ('SS', .365, '^'), ('dWC', .5, 's')]),
    'c': ('distance_a', .365, 'lbd', (0, 3), [0, 1, 2, 3], r'$\lambda$', r'$d/a=0.365$',
          [('dWC', .125, 2.5), ('EC(c)', .95, 2.45), ('SS(K)', .36, 1.0), ('dWC', 1.45, .86)],
          [('SS', 1.5, '^')]),
}
SSK_B = (.21, .325)      # leader end inside the SS(K) band of the lambda=1.5 cut
meta = {}
for key, ax in [('b', b), ('c', c)]:
    fixed, value, yf, yl, yt, ylab, title, labels, reps = CUTS[key]
    rr = [r for r in rows if abs(r['parameters'][fixed]-value) < 1e-10]
    xs = sorted({r['parameters']['mass_h_over_e'] for r in rr})
    xe = edges_geo(xs, *XL)
    cells = []
    for ix, x in enumerate(xs):
        col = sorted((r for r in rr if abs(r['parameters']['mass_h_over_e']-x) < 1e-10),
                     key=lambda r: r['parameters'][yf])
        ye = edges_lin([r['parameters'][yf] for r in col], *yl)
        for j, r in enumerate(col):
            ph = r['figure_class']
            cells.append((xe[ix], xe[ix+1], ye[j], ye[j+1], ph))
    for x0, x1, y0, y1, ph in cells:
        ax.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fc=FILL[ph], ec=FILL[ph], lw=.35, zorder=0))
    segs = []
    for i in range(len(cells)):
        xa0, xa1, ya0, ya1, pa = cells[i]
        for j in range(i+1, len(cells)):
            xb0, xb1, yb0, yb1, pb = cells[j]
            if pa == pb:
                continue
            if np.isclose(xa1, xb0) or np.isclose(xb1, xa0):
                lo, hi = max(ya0, yb0), min(ya1, yb1)
                if hi > lo + 1e-12:
                    xv = xa1 if np.isclose(xa1, xb0) else xa0
                    segs.append([(xv, lo), (xv, hi)])
            if np.isclose(ya1, yb0) or np.isclose(yb1, ya0):
                lo, hi = max(xa0, xb0), min(xa1, xb1)
                if hi > lo*(1+1e-12):
                    yh = ya1 if np.isclose(ya1, yb0) else ya0
                    segs.append([(lo, yh), (hi, yh)])
    ax.add_collection(LineCollection(segs, colors=OUTLINE, linewidths=.7, zorder=2, capstyle='projecting'))
    ax.set(xscale='log', xlim=XL, ylim=(.1, .8) if key == 'b' else yl, ylabel=ylab)
    ax.set_xticks([.1, .2, .3, .5, 1, 2], ['0.1', '0.2', '0.3', '0.5', '1', '2'])
    ax.set_yticks(yt)
    ax.minorticks_off()
    ax.tick_params(pad=2)
    ax.yaxis.labelpad = 2
    ax.set_xlabel(r'$m_h/m_e$', labelpad=1)
    for name, x0, y0 in labels:
        ax.text(x0, y0, name, ha='center', va='center', fontsize=8, zorder=5)
    if key == 'b':
        # The SS(K) band is thinner than the label: label in the dWC area with a short leader.
        ax.annotate('SS(K)', xy=SSK_B, xytext=(.15, .47), ha='center', va='center', fontsize=7, zorder=5,
                    arrowprops=dict(arrowstyle='-|>', color='.2', lw=.6, mutation_scale=5, shrinkA=1.5, shrinkB=0))
    else:
        ax.text(np.sqrt(.25*1.45), .25, 'SS(Γ)', ha='center', va='center', fontsize=7, zorder=5)
        # EC(n) = normal EC: the lambda=0 row only, thinner than a label -> leader from the dWC area.
        ax.annotate('EC(n)', xy=(.155, .06), xytext=(.128, .44), ha='center', va='center', fontsize=7, zorder=5,
                    arrowprops=dict(arrowstyle='-|>', color='.2', lw=.6, mutation_scale=5, shrinkA=1.5, shrinkB=0))
    for ph, v, mk in reps:
        tgt = next(r for r in rr if abs(r['parameters']['mass_h_over_e']-.5) < 1e-10
                   and abs(r['parameters'][yf]-v) < 1e-10)
        assert tgt['phase'] == ph
        ax.plot(.5, v, ls='none', marker=mk, ms=4.6, mfc='white', mec='k', mew=.7, zorder=6)
    panel_title(fig, ax, key, title)
    meta[key] = dict(fixed=fixed, value=value, points=len(rr), cells=len(cells),
                     boundary_segments=len(segs), phase_counts=dict(Counter(c_[4] for c_ in cells)),
                     representative_markers=[dict(phase=p, m_h_over_e=.5, **{yf: v}, marker=m) for p, v, m in reps])

redblue.arial_kpoints(fig)
out = REPO/'output'/'Fig1.pdf'
out.parent.mkdir(exist_ok=True)
import io
import pymupdf

numerical = io.BytesIO()
fig.savefig(numerical, format='pdf', dpi=600)
plt.close(fig)
with pymupdf.open(stream=numerical.getvalue(), filetype='pdf') as maps,         pymupdf.open(Path(__file__).resolve().parent/'artwork/fig1a.pdf') as art,         pymupdf.open() as composed:
    box = maps[0].rect
    width = 174.0
    page = composed.new_page(width=box.width, height=box.height)
    right = pymupdf.Rect(width, 0, box.width, box.height)
    page.show_pdf_page(right, maps, 0, clip=right, keep_proportion=False)
    page.show_pdf_page(pymupdf.Rect(0, 0, width, box.height), art, 0, keep_proportion=False)
    composed.set_metadata({'title': 'Bilayer setup and phase diagrams'})
    composed.save(out, garbage=4, deflate=True)
print(out)
