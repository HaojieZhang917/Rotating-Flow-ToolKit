"""Slide-ready figures (16:9, 300 dpi) of the local-similarity cavity base flow, Re_h = 1000.
Reads results/turbulent_baseflow/rz_maps.csv, rz_scalars.csv -> results/turbulent_baseflow/ppt/*.png|svg|pdf
Colour rule: one map (RdBu_r), white = 0 everywhere; a variable keeps the same range in every figure;
single-signed fields use only the half of the map they occupy. F, G, H keep the same range in every figure;
G is clipped at 0.5 (rotor layer saturates) so that the core/stator structure is visible; nu_t/nu has a
per-model range (mixing length 0-6, SA 0-14), stated on its colour bar."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

root = Path(__file__).parent / 'results' / 'turbulent_baseflow'
out = root / 'ppt'; out.mkdir(exist_ok=True)
INK, MUTED, GRID = '#1b2129', '#5a6573', '#d9dee5'
C = {'laminar': INK, 'ML': '#2a6fb5', 'SA': '#d1603d'}
LS = {'laminar': ':', 'ML': '-', 'SA': '--'}
NAME = {'laminar': 'Laminar', 'ML': 'Mixing length', 'SA': 'Spalart–Allmaras'}
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 14, 'axes.titlesize': 15, 'axes.labelsize': 15,
    'xtick.labelsize': 13, 'ytick.labelsize': 13, 'legend.fontsize': 13, 'mathtext.fontset': 'dejavusans',
    'axes.edgecolor': INK, 'axes.linewidth': 0.9, 'xtick.color': INK, 'ytick.color': INK,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'savefig.dpi': 300, 'savefig.bbox': 'tight'})

base = plt.get_cmap('RdBu_r')
DIV = base
POS = LinearSegmentedColormap.from_list('pos', base(np.linspace(0.5, 1.0, 256)))   # white -> red
NEG = LinearSegmentedColormap.from_list('neg', base(np.linspace(0.0, 0.5, 256)))   # blue -> white

# ---------------------------------------------------------------- data
rows = list(csv.DictReader((root / 'rz_maps.csv').open()))
def field(model, key):
    rs = [r for r in rows if r['model'] == model]
    R = np.unique([float(r['R']) for r in rs]); z = np.unique([float(r['z']) for r in rs])
    A = np.full((len(z), len(R)), np.nan); iR = {v: i for i, v in enumerate(R)}; iz = {v: i for i, v in enumerate(z)}
    for r in rs: A[iz[float(r['z'])], iR[float(r['R'])]] = float(r[key])
    return R, z, A
sc = list(csv.DictReader((root / 'rz_scalars.csv').open()))
def scal(model, key):
    s = [r for r in sc if r['model'] == model]
    return np.array([float(r['R']) for r in s]), np.array([float(r[key]) for r in s])

# fixed, rounded ranges (data: F -0.151..0.180, G 0..1, H -1.04..0, nu_t 0..13.5)
SPEC = {
    'F':   dict(cmap=DIV, lo=-0.2, hi=0.2,  ticks=[-0.2, -0.1, 0, 0.1, 0.2], lines=np.arange(-0.2, 0.21, 0.05), lab=r'$F$'),
    'G':   dict(cmap=POS, lo=0.0,  hi=0.5,  ticks=[0, 0.1, 0.2, 0.3, 0.4, 0.5], lines=[0.1, 0.2, 0.25, 0.3, 0.35, 0.4], lab=r'$G$'),
    'H':   dict(cmap=NEG, lo=-1.2, hi=0.0,  ticks=[-1.2, -0.9, -0.6, -0.3, 0], lines=np.arange(-1.1, 0, 0.1),  lab=r'$H$'),
    'nut': dict(cmap=POS, lo=0.0,  hi=14.0, ticks=[0, 2, 4, 6, 8, 10, 12, 14], lines=[1, 2, 4, 6, 8, 10, 12], lab=r'$\nu_t/\nu$'),
}
NUT = {'ML': dict(hi=6.0, ticks=[0, 1, 2, 3, 4, 5, 6], lines=[0.5, 1, 2, 3, 4, 5], lab_lv=(1, 2, 3, 4, 5)),
       'SA': dict(hi=14.0, ticks=[0, 2, 4, 6, 8, 10, 12, 14], lines=[1, 2, 4, 6, 8, 10, 12], lab_lv=(2, 6, 10)),
}
DSPEC = {
    'F': dict(lim=0.10, ticks=[-0.1, -0.05, 0, 0.05, 0.1], lab=r'$\Delta F$'),
    'G': dict(lim=0.18, ticks=[-0.18, -0.09, 0, 0.09, 0.18], lab=r'$\Delta G$'),
    'H': dict(lim=0.60, ticks=[-0.6, -0.3, 0, 0.3, 0.6], lab=r'$\Delta H$'),
}

def axes_style(ax, first):
    ax.set_xlim(100, 600); ax.set_ylim(0, 1)
    ax.set_xticks([100, 300, 500]); ax.set_xticks([200, 400, 600], minor=True); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel(r'$R = r/\delta$')
    if first:
        ax.set_ylabel(r'$z = z^*/h$')
        ax.text(-0.33, 1.0, 'stator', transform=ax.transAxes, ha='right', va='center', fontsize=12, color=MUTED)
        ax.text(-0.33, 0.0, 'rotor', transform=ax.transAxes, ha='right', va='center', fontsize=12, color=MUTED)
    else:
        ax.set_yticklabels([])

def letter(ax, s):
    ax.text(0.0, 1.03, s, transform=ax.transAxes, fontsize=15, fontweight='bold', va='bottom')

def cbar(fig, ax, cf, ticks, label):
    cb = fig.colorbar(cf, ax=ax, ticks=ticks, fraction=0.06, pad=0.03, aspect=25, shrink=1.0)
    cb.outline.set_linewidth(0.6); cb.ax.tick_params(labelsize=12)
    return cb

def map_panel(fig, ax, R, z, A, key, model=None):
    s = dict(SPEC[key])
    if key == 'nut': s.update(NUT[model])
    lv = np.linspace(s['lo'], s['hi'], 41)
    norm = TwoSlopeNorm(0, s['lo'], s['hi']) if s['lo'] < 0 < s['hi'] else None
    cf = ax.contourf(R, z, np.clip(A, s['lo'], s['hi']), levels=lv, cmap=s['cmap'], norm=norm)
    cf.set_edgecolor('face')
    cs = ax.contour(R, z, A, levels=s['lines'], colors=INK, linewidths=0.4, alpha=0.55)
    if key == 'nut':
        ax.clabel(cs, levels=[l for l in s['lines'] if l in s['lab_lv']], fmt='%g', fontsize=11, inline_spacing=3)
    if key == 'G':
        ax.text(0.97, 0.015, 'rotor layer: G > 0.5', transform=ax.transAxes, ha='right', va='bottom', fontsize=10.5, color='white')
    if key == 'F':
        ax.contour(R, z, A, levels=[0], colors=INK, linewidths=1.1)
    cbar(fig, ax, cf, s['ticks'], s['lab'])

def save(fig, name):
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(out / f'{name}.{ext}')
    plt.close(fig)

# ---------------------------------------------------------------- 1. reference profiles at R = 330 (target point)
prof = list(csv.DictReader((root / 'profiles_R330.csv').open()))
fig, axs = plt.subplots(1, 4, figsize=(13.33, 5.0), sharey=True, layout='constrained')
for m in ('laminar', 'ML', 'SA'):
    q = [r for r in prof if r['model'] == m]; z = [float(r['z']) for r in q]
    for ax, k in zip(axs, ('F', 'G', 'H', 'nut')):
        if k == 'nut' and m == 'laminar': continue
        ax.plot([float(r[k]) for r in q], z, color=C[m], ls=LS[m], lw=2.4, label=NAME[m])
for i, (ax, k) in enumerate(zip(axs, ('F', 'G', 'H', 'nut'))):
    ax.axvline(0, color=GRID, lw=1, zorder=0); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel(SPEC[k]['lab']); ax.grid(color=GRID, lw=0.6); letter(ax, '(' + 'abcd'[i] + ')')
axs[0].set_xticks([-0.1, 0, 0.1]); axs[1].set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axs[2].set_xticks([-1, -0.5, 0]); axs[3].set_xlim(0, 7); axs[3].set_xticks([0, 2, 4, 6])
axs[0].set_ylabel(r'$z = z^*/h$')
axs[0].text(-0.36, 1.0, 'stator', transform=axs[0].transAxes, ha='right', va='center', fontsize=12, color=MUTED)
axs[0].text(-0.36, 0.0, 'rotor', transform=axs[0].transAxes, ha='right', va='center', fontsize=12, color=MUTED)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside lower center', ncol=3, frameon=False)
fig.suptitle(r'Base-flow profiles at the Type-I target radius $R = 330$,  $Re_h = 1000$', fontsize=16)
save(fig, 'fig1_profiles_R330')

# ---------------------------------------------------------------- 2–3. absolute maps per model (identical ranges)
for idx, m in ((2, 'ML'), (3, 'SA')):
    fig, axs = plt.subplots(1, 4, figsize=(13.33, 4.2), layout='constrained')
    for i, (ax, k) in enumerate(zip(axs, ('F', 'G', 'H', 'nut'))):
        R, z, A = field(m, k); map_panel(fig, ax, R, z, A, k, m); axes_style(ax, i == 0); letter(ax, '(' + 'abcd'[i] + ')   ' + SPEC[k]['lab'])
    fig.suptitle(f'{NAME[m]} stator layer: base flow in the $(R, z)$ plane,  $Re_h = 1000$', fontsize=16)
    save(fig, f'fig{idx}_maps_{m}')

# ---------------------------------------------------------------- 4. difference from laminar (shared ranges)
fig, axs = plt.subplots(2, 3, figsize=(13.33, 7.2), layout='constrained')
for i, m in enumerate(('ML', 'SA')):
    for j, k in enumerate(('F', 'G', 'H')):
        ax = axs[i, j]; s = DSPEC[k]
        R, z, A = field(m, k); _, _, L = field('laminar', k); D = A - L
        lv = np.linspace(-s['lim'], s['lim'], 41)
        cf = ax.contourf(R, z, np.clip(D, -s['lim'], s['lim']), levels=lv, cmap=DIV, norm=TwoSlopeNorm(0, -s['lim'], s['lim'])); cf.set_edgecolor('face')
        ax.contour(R, z, D, levels=[l for l in np.linspace(-s['lim'], s['lim'], 9) if abs(l) > 1e-12], colors=INK, linewidths=0.4, alpha=0.55)
        ax.contour(R, z, D, levels=[0], colors=INK, linewidths=1.1)
        cbar(fig, ax, cf, s['ticks'], s['lab'])
        axes_style(ax, j == 0); letter(ax, '(' + 'abcdef'[3*i + j] + ')   ' + s['lab'])
        if i == 0: ax.set_xlabel('')
        if j == 0: ax.text(-0.45, 0.5, NAME[m], transform=ax.transAxes, rotation=90, ha='center', va='center', fontsize=15, fontweight='bold')
fig.suptitle('Change of the base flow relative to the laminar (self-similar) solution', fontsize=16)
save(fig, 'fig4_difference')

# ---------------------------------------------------------------- 5. scalars
fig, axs = plt.subplots(1, 3, figsize=(13.33, 4.2), layout='constrained')
for m in ('laminar', 'ML', 'SA'):
    R, K = scal(m, 'K'); axs[0].plot(R, K, color=C[m], ls=LS[m], lw=2.4, label=NAME[m])
    R, P = scal(m, 'Pi'); axs[1].plot(R, P, color=C[m], ls=LS[m], lw=2.4, label=NAME[m])
    if m != 'laminar':
        R, N_ = scal(m, 'max_nut'); axs[2].plot(R, N_, color=C[m], ls=LS[m], lw=2.4, label=NAME[m])
for i, (ax, yl) in enumerate(zip(axs, (r'$K = G(z = 0.5)$', r'$\Pi$', r'max $\nu_t/\nu$'))):
    ax.set_xlim(100, 600); ax.set_xticks([100, 200, 300, 400, 500, 600]); ax.set_xlabel(r'$R = r/\delta$')
    ax.set_ylabel(yl); ax.grid(color=GRID, lw=0.6); letter(ax, '(' + 'abc'[i] + ')')
axs[0].set_ylim(0.22, 0.33); axs[1].set_ylim(-0.11, -0.04); axs[2].set_ylim(0, 14)
axs[0].legend(frameon=False, loc='lower left')
fig.suptitle('Core rotation, radial pressure parameter and eddy-viscosity level vs. radius', fontsize=16)
save(fig, 'fig5_scalars')
print('wrote', out)
