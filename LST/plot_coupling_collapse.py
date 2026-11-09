"""Figures for compute_coupling_collapse.jl: filter check, coupling coefficients, collapse of h*/delta.
Writes results/coupling_collapse/{collapse.png,pdf,svg, summary.md} and the lecture figure f13."""
import csv, shutil
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).parent / 'results' / 'coupling_collapse'
INK, MUTED, GRID = '#1b2129', '#5a6573', '#d9dee5'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 13, 'axes.titlesize': 13.5, 'axes.labelsize': 13.5,
                     'legend.fontsize': 11.5, 'mathtext.fontset': 'dejavusans', 'axes.edgecolor': INK,
                     'savefig.dpi': 300, 'savefig.bbox': 'tight'})
CASES = [('lam_Re1000', 'laminar, $Re_h$=1000', '#2a78d6', 'o'), ('ML_Re1000', 'mixing length, $Re_h$=1000', '#eb6834', 's'),
         ('SA_Re1000', 'SA, $Re_h$=1000', '#1baf7a', '^'), ('lam_Re2000', 'laminar, $Re_h$=2000', '#6250d6', 'D'),
         ('lam_Re3000', 'laminar, $Re_h$=3000', '#e87ba4', 'v')]

S = [r for r in csv.DictReader((root / 'scatter.csv').open())]
Dd = [r for r in csv.DictReader((root / 'direct.csv').open())]
f = lambda r, k: float(r[k])
cplx = lambda r, a: complex(f(r, a + '_r'), f(r, a + '_i'))

def rows(case, clean=True, d=None):
    return [r for r in S if r['case'] == case and (not clean or r['clean'] == 'true')]

fig, axs = plt.subplots(2, 2, figsize=(13.33, 10.0), layout='constrained')
R0 = 330.0
def sigf(r, nf): K = f(r, 'K'); return (8 + nf*(1 - K))/(2*K)
# (a) arrival vs gap-filter theory; filled = evanescent regime (sigma/f >= 2), open = near-inertial
ax = axs[0, 0]
for case, lab, col, mk in CASES:
    q = [r for r in rows(case) if r['n_f'] and True]
    ev = [r for r in q if sigf(r, float(r['n_f'])) >= 2]; ne = [r for r in q if sigf(r, float(r['n_f'])) < 2]
    ax.loglog([f(r, 'Tth') for r in ev], [f(r, 'Ar')/f(r, 'As') for r in ev], mk, ms=4, color=col, alpha=0.7, mec='none', label=lab)
    ax.loglog([f(r, 'Tth') for r in ne], [f(r, 'Ar')/f(r, 'As') for r in ne], mk, ms=4, mfc='none', mec=col, alpha=0.45, mew=0.8)
    d = [r for r in Dd if r['case'] == case]
    ax.loglog([f(r, 'Tth') for r in d], [f(r, 'Ar')/f(r, 'As') for r in d], mk, ms=12, mfc='white', mec=col, mew=2.2)
lim = [1e-10, 3]
ax.plot(lim, lim, color=INK, lw=1); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel(r'gap-filter theory  $1/|\cosh(m\Delta\zeta)|$'); ax.set_ylabel(r'computed arrival  $A_r/A_s$')
ax.set_title('(a) arrival at the rotor-layer edge vs gap filter\n    filled $\\sigma/f\\geq2$, open $\\sigma/f<2$, large: direct path', loc='left')
ax.grid(color=GRID, lw=0.5, which='both'); ax.legend(frameon=False, loc='upper left', fontsize=10.5)
# (b) direct-path coupling: universal
ax = axs[0, 1]
for j, (case, lab, col, mk) in enumerate(CASES):
    d = [r for r in Dd if r['case'] == case][0]
    ax.plot(j, abs(cplx(d, 'Lu')), mk, ms=12, color=col); ax.plot(j, abs(cplx(d, 'Lv')), mk, ms=12, mfc='white', mec=col, mew=2)
ax.set_xticks(range(len(CASES))); ax.set_xticklabels(['lam\n1000', 'ML\n1000', 'SA\n1000', 'lam\n2000', 'lam\n3000'])
ax.set_ylim(0, 10); ax.set_ylabel(r'$|\Lambda_u^{dir}|$ (filled), $|\Lambda_v^{dir}|$ (open)')
ax.grid(axis='y', color=GRID, lw=0.5)
ax.set_title('(b) direct path: coupling per unit edge velocity\n    (same in all cases)', loc='left')
# (c) scattering coupling in delta units (roughness per unit delta): |Lambda|/sqrt(Re_h)
ax = axs[1, 0]
for case, lab, col, mk in CASES:
    q = [r for r in rows(case) if int(float(r['n_f'])) == -10]
    seen = {}
    for r in q: seen[f(r, 'alpha_f')] = r
    a = np.array(sorted(seen)); rr = [seen[k] for k in a]; sR = np.sqrt([f(r, 'Re') for r in rr])
    ax.semilogy(a, np.array([abs(cplx(r, 'Lu')) for r in rr])/sR, '-', marker=mk, ms=4.5, color=col, lw=1.6, label=lab)
    ax.semilogy(a, np.array([abs(cplx(r, 'Lv')) for r in rr])/sR, '--', marker=mk, ms=4.5, mfc='white', color=col, lw=1.4)
ax.axvspan(-30/330, 30/330, color=GRID, alpha=0.5, lw=0)
ax.set_xlabel(r'$\alpha_f$'); ax.set_ylabel(r'$|\Lambda_u|/\sqrt{Re_h}$ (solid), $|\Lambda_v|/\sqrt{Re_h}$ (dashed)')
ax.set_title('(c) scattering path: coupling per unit edge velocity and unit\n    roughness amplitude in $\\delta$ units, $n_f=-10$', loc='left'); ax.grid(color=GRID, lw=0.5, which='both')
# (d) collapse: raw h* (thin) and h* divided by the arrival ratio A_r^dir/A_r^f (thick), n_f = -9
ax = axs[1, 1]
Ard = {r['case']: f(r, 'Ar') for r in Dd if r['dir'] == 'r'}
for case, lab, col, mk in CASES:
    q = [r for r in rows(case) if int(float(r['n_f'])) == -9 and r.get('_d', 'r') and True]
    seen = {}
    for r in q: seen.setdefault(f(r, 'alpha_f'), r)          # first row = forcing e_r
    a = np.array(sorted(seen)); rr = [seen[k] for k in a]
    hs = np.array([f(r, 'hstar') for r in rr]); arr = np.array([Ard[case]/f(r, 'Ar') for r in rr])
    ax.semilogy(a, hs, '-', marker=mk, ms=3.5, color=col, lw=0.9, alpha=0.55)
    ax.semilogy(a, hs/arr, '-', marker=mk, ms=6, color=col, lw=2.4)
ax.axvspan(-30/330, 30/330, color=GRID, alpha=0.5, lw=0)
ax.set_xlabel(r'$\alpha_f$'); ax.set_ylabel(r'$h^*/\delta$ (thin)  and  $(h^*/\delta)\,/\,(A_r^{dir}/A_r^{f})$ (thick)')
ax.text(0.03, 0.04, 'thin: computed $h^*/\\delta$ (spread $10^{2}$–$10^{4}$)\nthick: divided by the arrival ratio (spread ~3)', transform=ax.transAxes, fontsize=11, color=INK)
ax.set_title('(d) collapse of the parity height, $n_f=-9$, forcing $e_r$', loc='left'); ax.grid(color=GRID, lw=0.5, which='both')
fig.suptitle(r'Type-I target ($R=330$, $n_t=16$, $\bar\omega=8$): arrival $\times$ coupling; clean points ($|\alpha_f|R\geq30$, no resonance)', fontsize=14.5)
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(root / f'collapse.{ext}')
plt.close(fig)
lec = Path(__file__).parent / 'notes' / 'rotor_stator_lecture' / 'figs'; lec.mkdir(parents=True, exist_ok=True)
shutil.copy(root / 'collapse.png', lec / 'f13_coupling_collapse.png')

# ---------------- summary numbers
out = ['# 汇总（干净点：|α_f|R ≥ 30，d_f、d_h > 0.02）\n']
for case, lab, col, mk in CASES:
    q = rows(case)
    if not q: continue
    filt = np.array([np.log10((f(r, 'Ar')/f(r, 'As'))/f(r, 'Tth')) for r in q])
    col_ = np.array([np.log10(f(r, 'hstar')/f(r, 'hstar_pred')) for r in q])
    res = np.array([f(r, 'ls_res') for r in q])
    hs = np.array([f(r, 'hstar') for r in q])
    out.append(f'- {lab.replace("$", "")}：{len(q)} 点；log10(数值/理论透射) 中位数 {np.median(filt):+.2f}、'
               f'90% 区间 [{np.percentile(filt, 5):+.2f}, {np.percentile(filt, 95):+.2f}]；'
               f'log10(h*/h*_pred) 中位数 {np.median(col_):+.2f}、90% 区间 [{np.percentile(col_, 5):+.2f}, {np.percentile(col_, 95):+.2f}]；'
               f'最小二乘残差中位数 {np.median(res):.2e}；h*/δ 范围 {hs.min():.1e}–{hs.max():.1e}')
for r in Dd:
    if r['dir'] == 'r':
        out.append(f"- 直接路径 {r['case']}：A_r/A_s = {f(r, 'Ar')/f(r, 'As'):.3e}，理论 {f(r, 'Tth'):.3e}，|Λ_u^dir| = {abs(cplx(r, 'Lu')):.3e}，"
                   f"|Λ_v^dir| = {abs(cplx(r, 'Lv')):.3e}，残差 {f(r, 'ls_res'):.1e}，Richardson 相对差 {f(r, 'richardson_err'):.1e}")
(root / 'summary.md').write_text('\n'.join(out) + '\n')
print('\n'.join(out))
