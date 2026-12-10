"""Slide-ready comparison of the seven SA variants (compare_sa_variants.jl), Re_h = 1000, R = 330.
Reads results/sa_variants/{report.md, profiles.csv}; writes results/sa_variants/ppt/fig*.{png,svg,pdf}."""
import csv, re
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).parent / 'results' / 'sa_variants'
out = root / 'ppt'; out.mkdir(exist_ok=True)
INK, MUTED, GRID = '#1b2129', '#5a6573', '#d9dee5'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 14, 'axes.titlesize': 15, 'axes.labelsize': 15,
    'xtick.labelsize': 13, 'ytick.labelsize': 13, 'legend.fontsize': 13, 'mathtext.fontset': 'dejavusans',
    'axes.edgecolor': INK, 'axes.linewidth': 0.9, 'savefig.dpi': 300, 'savefig.bbox': 'tight'})

# variant -> (colour, linestyle); categorical slots in fixed order (validated palette), laminar in ink
STY = {'laminar': (INK, ':'), 'A': ('#2a78d6', '-'), 'B0': ('#eb6834', '--'), 'B': ('#1baf7a', '-.'),
       'D': ('#eda100', (0, (5, 1.5, 1, 1.5, 1, 1.5))), 'C': ('#e87ba4', '-'), 'Cr': ('#008300', '--'), 'A2': ('#6250d6', '-')}
LABEL = {'laminar': 'Laminar', 'A': 'A  original', 'A2': 'A2', 'B0': 'B0  core free', 'B': 'B  core free + SA-R',
         'D': 'D  core free, vorticity', 'C': 'C  all free', 'Cr': 'Cr  all free + SA-R'}
KEY = ('A: shear production, rotor half off, $\\nu_t$ confined to stator layer (original)   A2: as A, wall distance to nearer disk\n'
       'B0: rotor half off, not confined   B: as B0 with SA-R rotation correction   D: as B0 with vorticity production (standard SA)\n'
       'C: production everywhere, not confined   Cr: as C with SA-R')

def letter(ax, s):
    ax.text(0.0, 1.03, s, transform=ax.transAxes, fontsize=15, fontweight='bold', va='bottom')

def save(fig, name):
    for ext in ('png', 'svg', 'pdf'): fig.savefig(out / f'{name}.{ext}')
    plt.close(fig)

# ---------------------------------------------------------------- data
rows = list(csv.DictReader((root / 'profiles.csv').open()))
def prof(v, k):
    q = [r for r in rows if r['variant'] == v]
    return np.array([float(r[k]) for r in q]), np.array([float(r['z']) for r in q])

tab = {}
for line in (root / 'report.md').read_text().splitlines():
    if not line.startswith('| ') or line.startswith('| 方案') or line.startswith('|---'): continue
    c = [x.strip() for x in line.strip('|').split('|')]
    name = 'laminar' if c[0] == 'L' else c[0]
    a = re.match(r'([-\d.]+)\s*([+-][\d.]+)i', c[6])
    tab[name] = dict(K=float(c[2]), mid=float(c[3]), rot=float(c[4]), ar=float(a.group(1)), ai=float(a.group(2)),
                     h=[float(x) for x in c[9].split('/')])

# ---------------------------------------------------------------- fig 1: profiles
ORDER = ['laminar', 'A', 'B0', 'B', 'D', 'C', 'Cr']
fig, axs = plt.subplots(1, 4, figsize=(13.33, 5.6), sharey=True, layout='constrained')
for v in ORDER:
    c, ls = STY[v]
    for ax, k in zip(axs, ('F', 'G', 'H', 'nut')):
        if k == 'nut' and v == 'laminar': continue
        x, z = prof(v, k); ax.plot(x, z, color=c, ls=ls, lw=2.3, label=LABEL[v])
labs = (r'$F$', r'$G$', r'$H$', r'$\nu_t/\nu$')
for i, ax in enumerate(axs):
    ax.axvline(0, color=GRID, lw=1, zorder=0); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.grid(color=GRID, lw=0.6); ax.set_xlabel(labs[i]); letter(ax, '(' + 'abcd'[i] + ')')
axs[0].set_xticks([-0.1, 0, 0.1]); axs[1].set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axs[2].set_xticks([-1, -0.5, 0]); axs[3].set_xlim(0, 11)
axs[0].set_ylabel(r'$z = z^*/h$')
axs[0].text(-0.36, 1.0, 'stator', transform=axs[0].transAxes, ha='right', va='center', fontsize=12, color=MUTED)
axs[0].text(-0.36, 0.0, 'rotor', transform=axs[0].transAxes, ha='right', va='center', fontsize=12, color=MUTED)
axs[3].axhspan(0, 0.15, color=GRID, alpha=0.5, lw=0, zorder=0)
axs[3].text(10.6, 0.075, 'rotor layer', ha='right', va='center', fontsize=11, color=MUTED)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside lower center', ncol=4, frameon=False)
fig.suptitle(r'SA variants: base-flow profiles at $R = 330$,  $Re_h = 1000$   (A2 coincides with A, not shown)', fontsize=16)
save(fig, 'fig1_sa_variants_profiles')

# ---------------------------------------------------------------- fig 2: summary bars (2 x 3, last cell = key)
BARS = ['laminar', 'A', 'A2', 'B0', 'B', 'D', 'C', 'Cr']
xt = ['L', 'A', 'A2', 'B0', 'B', 'D', 'C', 'Cr']
cols = [STY[v][0] for v in BARS]; x = np.arange(len(BARS))
fig, axs = plt.subplots(2, 3, figsize=(13.33, 8.2), layout='constrained')
axs = axs.ravel()
def frame(ax, ylab, ylim, log=False):
    ax.set_xticks(x); ax.set_xticklabels(xt, fontsize=13); ax.grid(axis='y', color=GRID, lw=0.6, zorder=0)
    ax.axvspan(5.5, 7.5, color=GRID, alpha=0.45, lw=0, zorder=0); ax.set_xlim(-0.6, 7.6)
    if log: ax.set_yscale('log')
    ax.set_ylim(*ylim); ax.set_ylabel(ylab)
    ax.text(6.5, 0.97, 'rotor layer\nturbulent', transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=10.5, color=MUTED)
def bars(ax, vals, fmt, ylab, ylim, log=False, rot=0):
    frame(ax, ylab, ylim, log)
    ax.bar(x, vals, width=0.72, color=cols, edgecolor='white', linewidth=1.5, zorder=2)
    for xi, v in zip(x, vals):
        ax.text(xi, v*1.1 if log else v + 0.015*(ylim[1] - ylim[0]), fmt(v), ha='center', va='bottom', fontsize=10.5, color=INK, rotation=rot)
K = [tab[v]['K'] for v in BARS]; mid = [tab[v]['mid'] for v in BARS]; rot = [tab[v]['rot'] for v in BARS]
gr = [-100*tab[v]['ai'] for v in BARS]; hs = [tab[v]['h'][1] for v in BARS]
bars(axs[0], K, lambda v: f'{v:.3f}', r'core rotation $K = G(z=0.5)$', (0, 0.52))
axs[0].axhline(tab['laminar']['K'], color=INK, lw=0.9, ls=':', zorder=3)
bars(axs[1], mid, lambda v: f'{v:.2g}', r'$\nu_t/\nu$ at $z = 0.5$ (core)', (0, 12.5))
bars(axs[2], rot, lambda v: f'{v:.2g}', r'max $\nu_t/\nu$ in rotor layer ($z<0.15$)', (0, 6.3))
ax = axs[3]; lim = (-0.4, 2.0)
frame(ax, r'Type-I growth rate $-\mathrm{Im}\,\alpha_n$ ($\times10^{-2}$)', lim)
ax.bar(x, np.clip(gr, lim[0], lim[1]), width=0.72, color=cols, edgecolor='white', linewidth=1.5, zorder=2)
ax.axhline(0, color=INK, lw=0.9, zorder=3)
for xi, v in zip(x, gr):
    if v >= lim[0]: ax.text(xi, v + 0.03, f'{v:.2f}', ha='center', va='bottom', fontsize=10.5)
ax.text(6.5, 0.12, f'C: \u2212{-gr[6]:.1f}\nCr: \u2212{-gr[7]:.1f}\n(damped,\nbars clipped)', ha='center', va='bottom', fontsize=10, color=INK)
def sci(v):
    m, e = f'{v:.1e}'.split('e'); return f'{m}e{int(e)}'.replace('-', '\u2212')
bars(axs[4], hs, sci, r'parity height $h^*/\delta$ at $\alpha_f=-0.1$', (1e-6, 3e-4), log=True, rot=90)
for i, ax in enumerate(axs[:5]): letter(ax, '(' + 'abcde'[i] + ')')
k = axs[5]; k.axis('off')
KEYL = [('L', 'laminar Batchelor'), ('A', 'original: shear production,\nrotor half off, $\\nu_t$ confined'),
        ('A2', 'as A, wall distance to\nnearer disk'), ('B0', 'core free: rotor half off,\nnot confined'),
        ('B', 'as B0 + SA-R rotation\ncorrection'), ('D', 'as B0, vorticity production\n(standard SA)'),
        ('C', 'all free: production\neverywhere, not confined'), ('Cr', 'as C + SA-R')]
for j, (code, txt) in enumerate(KEYL):
    yy = 1.0 - j*0.125
    k.add_patch(plt.Rectangle((0.0, yy - 0.075), 0.06, 0.06, color=cols[j], transform=k.transAxes, clip_on=False))
    k.text(0.09, yy - 0.045, code, transform=k.transAxes, fontsize=12.5, fontweight='bold', va='center')
    k.text(0.22, yy - 0.045, txt, transform=k.transAxes, fontsize=10.5, va='center', color=INK, linespacing=1.05)
fig.suptitle(r'SA variants at the Type-I target radius $R = 330$,  $Re_h = 1000$', fontsize=16)
save(fig, 'fig2_sa_variants_summary')
print('wrote', out)
