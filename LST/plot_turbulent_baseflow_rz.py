"""(R, z) maps of the local-similarity cavity base flow: ML and SA vs laminar (Re_h = 1000).
Reads results/turbulent_baseflow/rz_maps.csv, rz_scalars.csv; writes rz_maps.png/pdf, rz_diff.png/pdf."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

root = Path(__file__).parent / 'results' / 'turbulent_baseflow'
INK, MUTED = '#1b2129', '#5a6573'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.titlesize': 9.5})

rows = list(csv.DictReader((root / 'rz_maps.csv').open()))
def field(model, key):
    rs = [r for r in rows if r['model'] == model]
    R = np.unique([float(r['R']) for r in rs]); z = np.unique([float(r['z']) for r in rs])
    A = np.full((len(z), len(R)), np.nan)
    iR = {v: i for i, v in enumerate(R)}; iz = {v: i for i, v in enumerate(z)}
    for r in rs:
        A[iz[float(r['z'])], iR[float(r['R'])]] = float(r[key])
    return R, z, A

sc = list(csv.DictReader((root / 'rz_scalars.csv').open()))
def scal(model, key):
    s = [r for r in sc if r['model'] == model]
    return np.array([float(r['R']) for r in s]), np.array([float(r[key]) for r in s])

CMAP = 'RdBu_r'          # one diverging map for every panel, white = 0

def lim(arrays):
    return max(np.nanmax(np.abs(a)) for a in arrays)

def panel(ax, R, z, A, m, title, n=24, pos=False):
    """m: shared symmetric limit for this variable (same colours mean the same value in every row).
    pos: non-negative field -> only the red half of the same map (white is still 0)."""
    lv = np.linspace(0 if pos else -m, m, (n if pos else 2*n) + 1)
    cf = ax.contourf(R, z, A, levels=lv, cmap=CMAP, norm=TwoSlopeNorm(0, -m, m), extend='max' if pos else 'both')
    ax.contour(R, z, A, levels=lv[::4], colors=INK, linewidths=0.35, alpha=0.5)
    ax.contour(R, z, A, levels=[0], colors=INK, linewidths=0.9)
    ax.set_title(title); ax.set_xlabel('$R = r/\\delta$'); ax.set_ylabel('$z = z^*/h$  (rotor 0, stator 1)')
    plt.colorbar(cf, ax=ax, fraction=0.046, pad=0.02, ticks=np.linspace(0 if pos else -m, m, 5))

labels = {'F': '$F$ (radial)', 'G': '$G$ (azimuthal, lab frame)', 'H': '$H$ (axial)', 'nut': '$\\nu_t/\\nu$'}
POS = {k for k in ('F', 'G', 'H', 'nut') if min(np.nanmin(field(m, k)[2]) for m in ('laminar', 'ML', 'SA')) >= 0}
M = {k: lim([field(m, k)[2] for m in ('laminar', 'ML', 'SA')]) for k in ('F', 'G', 'H', 'nut')}
fig, axs = plt.subplots(3, 4, figsize=(17, 11), dpi=150)
for i, model in enumerate(('laminar', 'ML', 'SA')):
    for j, key in enumerate(('F', 'G', 'H', 'nut')):
        R, z, A = field(model, key)
        if model == 'laminar' and key == 'nut':
            axs[i, j].axis('off'); axs[i, j].text(0.5, 0.5, 'laminar: $\\nu_t = 0$\n(all columns identical:\nexact similarity)',
                                                  ha='center', va='center', color=MUTED, transform=axs[i, j].transAxes); continue
        panel(axs[i, j], R, z, A, M[key], f'{model}: {labels[key]}', pos=key in POS)
fig.suptitle('Cavity base flow, $Re_h$ = 1000, local similarity at each R (rows: laminar, mixing length, SA)', color=INK)
fig.tight_layout(); fig.savefig(root / 'rz_maps.png'); fig.savefig(root / 'rz_maps.pdf'); plt.close(fig)

D = {k: lim([field(m, k)[2] - field('laminar', k)[2] for m in ('ML', 'SA')]) for k in ('F', 'G', 'H')}
fig, axs = plt.subplots(2, 4, figsize=(17, 7.6), dpi=150)
for i, model in enumerate(('ML', 'SA')):
    for j, key in enumerate(('F', 'G', 'H')):
        R, z, A = field(model, key); _, _, L = field('laminar', key)
        panel(axs[i, j], R, z, A - L, D[key], f'{model} $-$ laminar: $\\Delta${labels[key]}')
for model, c, ls in (('laminar', MUTED, ':'), ('ML', '#2a78d6', '-'), ('SA', '#eb6834', '--')):
    R, K = scal(model, 'K'); axs[0, 3].plot(R, K, color=c, ls=ls, lw=2, label=model)
    R, P = scal(model, 'Pi'); axs[1, 3].plot(R, P, color=c, ls=ls, lw=2, label=model)
axs[0, 3].set_title('core rotation $K = G(z=0.5)$'); axs[1, 3].set_title('radial pressure parameter $\\Pi$')
for ax in axs[:, 3]:
    ax.set_xlabel('$R$'); ax.legend(frameon=False); ax.grid(color='#d9dee5', lw=0.5)
fig.suptitle('Similarity breaking by the eddy viscosity: difference from the (R-independent) laminar solution', color=INK)
fig.tight_layout(); fig.savefig(root / 'rz_diff.png'); fig.savefig(root / 'rz_diff.pdf'); plt.close(fig)
print('wrote', root)
