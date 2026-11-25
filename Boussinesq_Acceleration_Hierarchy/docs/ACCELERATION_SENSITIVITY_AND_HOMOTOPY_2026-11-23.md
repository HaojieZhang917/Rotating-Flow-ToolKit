# Term-Resolved Acceleration Sensitivity and Homotopy Specification (2026-11-23)

## 1. Purpose and evidence scope

Following `docs/MODEL_DEFINITIONS.md` (Sections 3–5) and `AGENTS.md`, this study constructs a term-resolved density–acceleration homotopy between the **Traditional Centrifugal Boussinesq** endpoint (`work/src/BEKThermal.jl`) and the **Canonical Acceleration-Consistent Boussinesq** endpoint (`work/src/BEKConsistent.jl`) in order to:

1. verify the discrete constrained adjoint fold-sensitivity formula against direct finite-parameter fold continuations across multiple spectral resolutions;
2. quantify which omitted acceleration couplings control the Traditional model's premature `Ro = -1` von Karman saddle-nodes (`Tw,c1 = 1.04802173`, `Tw,c2 = 1.03014466`);
3. quantify which acceleration couplings govern the Canonical Consistent model's `Ro in [-0.714146, -0.470367]` `fold–tail` locus as `Ro -> Ro_t-`;
4. determine continuously how the Traditional `Ro = -1` fold pair disappears and how the `Ro = -0.60` Consistent fold emerges along homotopy paths connecting the two endpoints.

**Mandatory diagnostic disclosure (`AGENTS.md`)**: Any intermediate weight vector `eta != (1, 1, 1, 1, 1, 1)` is strictly a **term-toggle / homotopy diagnostic** rather than a frame-covariant self-consistent physical fluid model. Independently toggling disk-frame centrifugal, Coriolis, and relative curvature terms breaks rotational frame covariance whenever `(eta_cf, eta_cor_r, eta_curv_r)` are not equal.

## 2. Six-channel acceleration decomposition in the disk-rotating frame

Under Lingwood's BEK convention (`Ro != 0`, `Co = 2 - Ro - Ro^2`, `s = Co/2`, `omega = s + Ro`, `q = s + Ro G`, `Pr = 0.72`, `gamma = 1.0`, `Delta_chi = -gamma (T - 1)`), the isothermal accelerations are:

```text
A_r,iso + omega^2 / Ro = Ro (F^2 + H F' - (G^2 - 1)) - Co (G - 1),
A_theta,iso            = Ro (2 F G + H G') + Co F.
```

In the disk-rotating frame (`Omega_D = Omega s`), the exact difference between Canonical Consistent Boussinesq and Isothermal BEK partitions into six non-overlapping acceleration channels `eta = (eta_cf, eta_cor_r, eta_curv_r, eta_adv_r, eta_cor_t, eta_adv_t)`:

| Index | Weight | Acceleration channel `A_j` | Physical origin in disk-rotating frame |
|---:|---|---|---|
| 1 | `eta_cf` | `A_r,cf   = -s^2 / Ro = -Co^2 / (4 Ro)` | Disk-frame centrifugal acceleration (`-Omega_D^2 r`) |
| 2 | `eta_cor_r` | `A_r,cor  = -Co G = -2 s G` | Radial Coriolis acceleration (`-2 Omega_D u_phi,rel`) |
| 3 | `eta_curv_r` | `A_r,curv = -Ro G^2` | Relative azimuthal streamline curvature (`-u_phi,rel^2 / r`) |
| 4 | `eta_adv_r` | `A_r,adv  = +Ro (F^2 + H F')` | Meridional radial advection (`u_r u_r,r + u_z u_r,z`) |
| 5 | `eta_cor_t` | `A_t,cor  = +Co F` | Azimuthal Coriolis acceleration (`+2 Omega_D u_r`) |
| 6 | `eta_adv_t` | `A_t,adv  = +Ro (2 F G + H G')` | Meridional azimuthal advection (`u_r u_phi,r + u_r u_phi/r + u_z u_phi,z`) |

Summing channels 1–3 yields the exact lab-frame azimuthal centrifugal acceleration `A_r,cf + A_r,cor + A_r,curv = -(s + Ro G)^2 / Ro = -q^2 / Ro`. Summing channels 1–4 yields `A_r`, and channels 5–6 yield `A_theta`. Therefore:

- **`eta = (1, 0, 0, 0, 0, 0)`**: recovers `BEKThermal` (**Traditional Centrifugal Boussinesq**) identically (`+(Co^2 / (4 Ro)) * gamma * (T - 1)` in radial momentum).
- **`eta = (1, 1, 1, 0, 0, 0)`**: diagnostic **Lab-Frame Centrifugal Boussinesq** (`chi(T)` multiplies total azimuthal centrifugal `-q^2 / Ro`, while meridional advection and azimuthal momentum keep constant density).
- **`eta = (1, 1, 1, 1, 1, 1)`**: recovers `BEKConsistent` (**Canonical Acceleration-Consistent Boussinesq**) identically.

The interior momentum residuals are:

```text
R_F = F'' + [A_r,iso + omega^2 / Ro] + Delta_chi * (eta_cf A_r,cf + eta_cor_r A_r,cor + eta_curv_r A_r,curv + eta_adv_r A_r,adv),
R_G = G'' + A_theta,iso              + Delta_chi * (eta_cor_t A_t,cor + eta_adv_t A_t,adv),
```

with standard continuity `H' + 2F = 0`, energy `T'' + Pr Ro H T' = 0`, and boundary rows identical to `BEKThermal` / `BEKConsistent`.

## 3. Adjoint structural sensitivity at a simple fold

At a simple fixed-`Ro` fold `(u_c, Tw_c)` satisfying `R(u_c, Tw_c; Ro, eta) = 0` and `J(u_c, Tw_c; Ro, eta) v = 0`, let `psi` denote the algebraic left null vector (`J^T psi = 0`, extracted from row-equilibrated SVD `u_min ./ rownorm` as in `L065`). Differentiating `R = 0` with respect to `eta_j` at fixed `Ro` and pairing with `psi` annihilates `J (du_c / deta_j)`:

```text
dTw_c / deta_j = - dot(psi, dR / deta_j) / dot(psi, dR / dTw),
```

where `(dR / dTw)` has `-1` solely in the wall-temperature boundary row `first(rT)` and `(dR / deta_j)` vanishes on all boundary rows and equals `Delta_chi * A_j` on the corresponding interior momentum block (`rF` for `j = 1..4`, `rG` for `j = 5..6`). Because `psi` appears linearly in both numerator and denominator, `dTw_c / deta_j` is strictly invariant to left-nullvector scaling and discrete quadrature representation.

Similarly, along a fixed-`Hinf` two-parameter fold `(u_c, Tw_c, Ro_c)` (used near cusps or along `Hinf = -epsilon`), let `J_H` be the `(4n+1) x (4n+1)` Jacobian wrt `(u, Tw)` with `H(infinity) - Hinf = 0` appended; if `J_H^T psi_H = 0`, then:

```text
dRo_c / deta_j = - dot(psi_H, [dR / deta_j; 0]) / dot(psi_H, [dR / dRo; 0]).
```

## 4. Planned verification gates and sweeps

All outputs are written to `work/results/acceleration_sensitivity_20261123/`:

1. **Gate H1 (`gate_h1_operator_and_fd_validation.csv`)**:
   - Exact operator equivalence at `eta = (1,0,0,0,0,0)` with `BEKThermal` and `eta = (1,1,1,1,1,1)` with `BEKConsistent`.
   - Centered finite-difference check of `J`, directional Hessian `K`, `dR/dRo`, `d(Jv)/dRo`, and all six `dR/deta_j`.
   - Direct finite-perturbation fold-solve check (`delta in {1e-3, 1e-4}`, `N in {120, 160, 200}`) comparing `(Tw_c(eta + delta e_j) - Tw_c(eta - delta e_j)) / (2 delta)` against the single-solve adjoint formula at Traditional `Ro = -1` (Fold 1 & Fold 2) and Consistent `Ro = -0.55`.
2. **Experiment S1 (`traditional_fold_sensitivities.csv`)**:
   - Six-channel sensitivities `dTw_c / deta_j` across `N = 120, 160, 200` at Traditional `Ro = -1.0` (Fold 1 & Fold 2) and `Ro = -0.995` (Fold 1 & Fold 2).
3. **Experiment S2 (`consistent_fold_band_sensitivities.csv`)**:
   - Six-channel sensitivities `dTw_c / deta_j` across `N = 160, 200` along the Consistent `fold–tail` band `Ro in {-0.70, -0.65, -0.60, -0.55, -0.50, -0.48}`.
4. **Experiment S3 (`homotopy_ro_m1_paths.csv`, `homotopy_ro_m060_paths.csv`)**:
   - Continuous fold tracking along `s in [0, 1]` at `Ro = -1.0` (Uniform path `(1, s, s, s, s, s)` and Rotational path `(1, s, s, 0, 0, 0)`) and at `Ro = -0.60` backward from `s = 1` (`Consistent`) toward `s = 0` (`Traditional`), plus comparison with the intermediate `Lab-Frame Centrifugal` slice `(1, 1, 1, 0, 0, 0)`.


## 5. Verified numerical results and physical conclusions (2026-11-23)

Outputs: `work/results/acceleration_sensitivity_20261123/` (`gate_h1_fd_fold_validation.csv`, `traditional_fold_sensitivities.csv`, `consistent_fold_band_sensitivities.csv`, `homotopy_ro_m1_paths.csv`, `homotopy_ro_m060_paths.csv`, `homotopy_zero_density_crossings.csv`).

### 5.1 Gate H1: Operator equivalence, analytic derivatives, and finite-difference fold-shift validation

1. **Exact endpoint recovery**:
   - `||R(eta_trad) - R_BEKThermal||_inf <= 4.44e-16` and `||J(eta_trad) - J_BEKThermal||_inf <= 4.44e-16`;
   - `||R(eta_cons) - R_BEKConsistent||_inf <= 4.44e-16` and `||J(eta_cons) - J_BEKConsistent||_inf <= 4.44e-16`.
2. **Analytic derivative accuracy** at general interior weights `(0.92, 0.37, 0.61, 0.44, 0.78, 0.53)`:
   - Centered finite-difference relative errors: `J: 7.27e-11`, directional Hessian `K: 3.94e-8`, `dR/dRo: 3.50e-10`, `d(Jv)/dRo: 1.44e-8`, `dR/deta_j: 2.72e-10`, `(dJ/deta_j)v: 2.32e-9`.
3. **Adjoint fold-sensitivity validation against direct finite-perturbation fold solves** (`delta = 1e-4`, `N = 120, 160`, 36 `(case, channel, N)` pairs):
   - Across Traditional `Ro = -1` (Fold 1 & Fold 2) and Consistent `Ro = -0.55`, `max |adjoint - centered_FD| = 3.856e-7` (`rel_err = 3.4e-9..2.6e-4`).
   - At Traditional folds, the adjoint formula reproduces the exact analytical scaling identity `dTw_c / deta_cf = -(Tw_c - 1)` to 11+ significant digits (`-0.048021731212` vs `-(1.0480217312 - 1)` at Fold 1).

### 5.2 Experiment S1: Six-channel sensitivity anatomy of Traditional folds (`N = 120, 160, 200`)

At `Ro = -1.0` (`N = 200`, converged to 8–10 digits across `N = 120, 160, 200`):

| Fold | `Tw,c` | `Hinf,c` | `d_eta_cf` | `d_eta_cor_r` | `d_eta_curv_r` | `d_eta_adv_r` | `d_eta_cor_t` | `d_eta_adv_t` | `sum_omitted` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Fold 1 (primary) | `1.04802173` | `-0.5327615` | `-0.048022` | **`+0.087712`** | `-0.041009` | `+0.000620` | `+0.001899` | `-0.000152` | **`+0.049071`** |
| Fold 2 (secondary) | `1.03014466` | `-0.1133015` | `-0.030145` | **`+0.056893`** | `-0.027249` | `+0.000287` | `+0.000314` | `+0.000417` | **`+0.030661`** |
| Fold 1 (`Ro=-0.995`) | `1.05293570` | `-0.4971896` | `-0.052936` | **`+0.095884`** | `-0.044442` | `+0.000669` | `+0.002049` | `+0.000042` | **`+0.054202`** |
| Fold 2 (`Ro=-0.995`) | `1.05200822` | `-0.3693962` | `-0.052008` | **`+0.094669`** | `-0.043982` | `+0.000599` | `+0.001291` | `+0.000731` | **`+0.053307`** |

- **Dominant physical mechanism**: Omission of **radial Coriolis coupling (`eta_cor_r`, `+0.08771`)** partially offset by **relative streamline curvature (`eta_curv_r`, `-0.04101`)** accounts for **`95.2%`** (`+0.04670 / +0.04907`) of the net omitted sensitivity at Fold 1 and **`96.7%`** at Fold 2; meridional advection (`eta_adv_r, eta_adv_t`) contributes less than `1.3%`.

### 5.3 Experiment S2: Six-channel sensitivity anatomy along the Consistent `fold–tail` band (`N = 160, 200`)

Across `Ro in [-0.70, -0.48]` (`N = 200`):

- The Consistent fold locus is governed primarily by the competition between **disk-frame centrifugal buoyancy (`d_eta_cf` from `-1.8211` at `Ro = -0.70` to `-0.6964` at `Ro = -0.48`)** and **radial + azimuthal Coriolis couplings (`d_eta_cor_r + d_eta_cor_t` from `+1.0064` at `Ro = -0.70` to `+0.0244` at `Ro = -0.48`)**.
- **Verification of outer-DAE power counting**: As `epsilon = -Hinf,c -> 0+` (`Ro -> Ro_t-`), the radial meridional-advection sensitivity `dTw_c / deta_adv_r` collapses over **five orders of magnitude**, from `+1.472e-3` (`Ro = -0.70, eps = 0.4931`) to `+3.658e-7` (`Ro = -0.50, eps = 0.0887`) and **`+4.186e-9`** (`Ro = -0.48, eps = 0.0313`), matching the `O(epsilon^4)` suppression of `chi Ro (F^2 + H F')` in the outer slow manifold.

### 5.4 Experiment S3: Global homotopy mechanisms (`s in [0, 1]`)

1. **How Traditional `Ro = -1` folds disappear (`Escape via (1 - s)^(-1)`, NOT an interior cusp)**:
   - Along `w(s) = (1, s, s, s, s, s)` (and rotational `(1, s, s, 0, 0, 0)`), neither Fold 1 nor Fold 2 annihilates at an interior cusp for `0 < s < 1`. Because `A_r,cf + s(A_r,cor + A_r,curv) = (1 - s) + s(1 - G)^2` retains an unbalanced far-field centrifugal defect `(1 - s) > 0` for every `s < 1`, the scaled defect `(1 - s)(Tw_c(s) - 1)` remains `O(0.03–0.06)` and **`Tw_c(s) - 1 ~ C / (1 - s)` diverges monotonically as `s -> 1-`**.
   - Converged across `N = 160` and `N = 200` to 9–10 digits, the folds exit the positive-wall-density domain `Tw <= 2.0` (`chi_w >= 0`) at:
     - `s = 0.9407346654` (`Hinf = -0.49100207`) for Fold 1 along uniform homotopy;
     - `s = 0.9795315100` (`Hinf = -0.40919598`) for Fold 1 along radial rotational homotopy;
     - `s = 0.9585802340` (`Hinf = -0.10439181`) for Fold 2 along uniform homotopy.
2. **How Consistent `Ro = -0.60` fold nucleates (`Shift of Ro_t by azimuthal density–acceleration coupling`)**:
   - In the diagnostic `Lab-Frame Centrifugal` model `(1, 1, 1, 0, 0, 0)` (exact radial `-q^2 / Ro`, uncoupled azimuthal inertia), direct integration of its outer DAE yields critical `fold–tail` junction **`Ro_t^lab = -0.6127388407`** (so `Ro = -0.60 > Ro_t^lab` is already fold-free!).
   - Restoring azimuthal density–acceleration couplings (`eta_cor_t, eta_adv_t: 0 -> 1`) shifts `Ro_t` upward by `+0.14237`, from `-0.6127388407` to Canonical Consistent's `-0.4703674165`. Tracing the `Ro = -0.60` Consistent fold (`Tw = 1.820861, Hinf = -0.308472`) backward along either `(1, s, s, s, s, s)` (`s -> 0.825`) or `(1, 1, 1, s2, s2, s2)` (`s2 -> 0.148`) shrinks `Hinf_c -> 0-` and `Tw_c -> 1.78446..1.78451` onto the analytical tail ceiling `Tw,tail(-0.60) = 1.78443878`, demonstrating that the `Ro = -0.60` fold nucleates directly out of the `Hinf = 0-` `fold–tail` singularity.
