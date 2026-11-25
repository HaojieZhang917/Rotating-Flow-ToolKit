# Foundation Audit, Codebase Repair, and Boundary Verification Plan (2026-11-23)

## 1. Scope and purpose

Before launching new model extensions (such as the matched low-Mach variable-density BEK solver), this document records:

1. the forensic audit of the existing shared Julia modules (`work/src/`), executable scripts (`work/scripts/`), saved outputs (`work/results/`), and the 68-page learning manual (`docs/learning_manual/BEK_Boussinesq_Research_Learning_Manual.pdf`);
2. the concrete bug fixes and API completions applied to the shared foundation;
3. the registry of historical pre-2026-09-06 scripts that point to superseded (`T'' - Pr*H*T' = 0`) result directories and must not be run for current claims;
4. the specification of the new regression and boundary-verification calculations executed under `work/results/foundation_audit_20261123/` and `work/results/foundation_2d_fold_boundaries_20261123/`.

No preserved data under `baselines/` or existing subdirectories of `work/results/` are modified or overwritten.

## 2. Audit findings and code repairs

### 2.1 Shared solver modules (`work/src/`)

- **Governing equations verified**: `BEKIsothermal.jl`, `BEKThermal.jl`, and `BEKConsistent.jl` implement the intended Lingwood BEK scaling (`Ro = DeltaOmega / Omega`, `Co = 2 - Ro - Ro^2`, `U = -F`, `V = G`, `W = -H`) and the corrected thermal advection term `+Pr * Ro * H * T'`.
- **Azimuthal Jacobian `J[rG, rG]` bug fixed across `BEKIsothermal.jl`, `BEKThermal.jl`, and `BEKTraditionalForcing.jl`**: All three modules previously wrote `J[rG, rG] = D2 + Ro * Diagonal(H) * D`, omitting the `+ 2 * Ro * Diagonal(F)` derivative of `Ro * (2 * F * G + H * G')` with respect to `G` (`BEKConsistent.jl` already included `2 * chi * Ro * F`). While Newton residual solves still converged to valid steady states (`R = 0`), the missing block corrupted all traditional-model Jacobian singular values (`thermal_fixed_tw_condition` gave `O(1e-7..1e-9)` instead of `O(1e-15)` at exact folds) and prevented augmented fold systems (`J * v = 0`) from converging. Restoring `+ Ro * Diagonal(2 .* F)` fixes quadratic Newton convergence, singular-value diagnostics, and exact augmented fold solves.
- **Boundary-row derivative fix in `BEKThermal.jl`**: `_residual_ro_derivative` previously zeroed the six boundary rows of `H, F, G` but omitted `first(3n+1:4n)` (`T(0) - Tw`) and `last(3n+1:4n)` (`T(infinity) - 1`). All eight boundary rows are now explicitly zeroed, matching `BEKConsistent.jl`.
- **Symmetric augmented fold infrastructure**: `BEKThermal.jl` has been extended with `ThermalFold`, analytic `_jacobian_directional_derivative`, exact `_jacobian_ro_derivative_times_v`, `solve_thermal_fold`, `solve_thermal_fold_at_h`, `continue_thermal_fold`, and `thermal_fold_diagnostics`. `BEKConsistent.jl` now also exports `consistent_fold_diagnostics`. Both report 1D-kernel singular-value ratios (`sigma_ratio` and `second_sigma_ratio`) and normalization-invariant quadratic fold coefficients (`c2_unit = <w, R_UU[v,v]> / (2 <w, R_Tw>)`).

### 2.2 Script and post-processing repairs (`work/scripts/`)

- **`compare_traditional_consistent_topology.jl`**:
  - `token(ro)` previously formatted `Ro` to two decimals (`@sprintf("%+.2f", ro)`), causing 3–4 decimal `Ro` sweeps (e.g., `-0.705` and `-0.700`) to overwrite `branch_*.csv` files. It now retains full non-zero precision up to 6 decimals while keeping 2 decimals minimum for backward compatibility (`-0.5 -> m0p50`, `-0.705 -> m0p705`).
  - `refine_fold` now polishes bracketed vertices with the exact augmented fold solver (`solve_thermal_fold` / `solve_consistent_fold`) rather than stopping at a 3-point quadratic fit of `Tw(Hinf)`.
  - `classify` now checks that `Hinf` approaches `0-` monotonically before short-circuiting `-0.02 < last.Hinf <= 0` to `"tail"`, and exposes `--max-tw=` and `--tail-h-threshold=`.
- **`continue_consistent_fold_tail.jl`**:
  - `initial_fold()` previously hardcoded pre-2026-09-06 temperatures up to `Tw = 1.72165` (above the corrected `Ro = -0.5` fold at `Tw = 1.693338`), causing immediate Newton failure, and defaulted to the historical `consistent_fold_tail_continuation/` folder. It now brackets the `Ro = -0.5` fold along the regular fixed-`Hinf` curve and writes by default to `corrected_energy_fold_tail_continuation/` (with `--outdir=` override).
- **`consistent_epsilon_fold_chain.jl` & `solve_outer_limit_and_jacobian.jl`**: added `--outdir=` CLI overrides to prevent accidental overwrites of preserved production runs.

### 2.3 Registry of historical scripts reading pre-2026-09-06 directories

The following scripts in `work/scripts/` are preserved as historical provenance for `L012`–`L018` / `L004` and read pre-correction outputs (`T'' - Pr*H*T' = 0`); do not cite their outputs for corrected-energy claims:

- `full_bek_traditional_availability.jl` / `summarize_full_bek_traditional_availability.jl` (`full_bek_traditional_availability/`, pre-correction 2026-09-02; listed in Manual Table 12.4 in error for `Ro != -1`).
- `fit_consistent_fold_tail_scaling.jl` (`consistent_epsilon_fold_chain/`).
- `check_consistent_inner_matching.jl` (`consistent_epsilon_fold_chain/`).
- `validate_degenerate_inner_core.jl` (`consistent_fold_tail_scaling/`, `consistent_epsilon_fold_chain/`).
- `compute_intermediate_fold_tangent.jl` / `summarize_tangent_convergence_mode_collapse.jl` (`tangent_convergence_mode_collapse/`).
- `summarize_full_fold_tangent.jl` (`full_fold_tangent_analysis/`).

## 3. Planned verification and boundary calculations (2026-11-23)

### 3.1 `work/scripts/verify_foundation_repairs_20261123.jl`

- **Output directory**: `work/results/foundation_audit_20261123/`
- **Checks**:
  1. Centered finite-difference verification of `_residual_jacobian`, `_residual_ro_derivative`, `_jacobian_directional_derivative`, and `_fold_ro_column` for both `BEKThermal` and `BEKConsistent` at a general perturbed state (with non-zero boundary residuals `H(0) != 0`, `T(0) != Tw` to exercise all boundary rows).
  2. Cross-module isothermal (`Tw = 1`) profile equivalence across `BEKIsothermal`, `BEKThermal`, and `BEKConsistent` for `Ro in (-1.0, -0.5, -0.1, 0.5, 1.0)`.
  3. Exact augmented fold regression at `Ro = -1.0` (`traditional` Fold 1 and Fold 2) and `Ro = -0.5` (`consistent`), recording `sigma_ratio`, `second_sigma_ratio` (1D-kernel check), and `c2_unit`.
  4. Re-audit of the saved `N = 240, 280, 320` fold zero modes (`presentation_evidence_audit_20260908/tangent/`) comparing relative-$L^2$ differences on `[0, 10]` (which includes the $Y = O(\epsilon)$ wall boundary layer where $v_F(0) = 0 \neq b_o(0^+)$) versus pure outer intervals `[0.25, 10]` and `[0.5, 10]`.

### 3.2 `work/scripts/audit_2d_fold_boundaries_20261123.jl`

- **Output directory**: `work/results/foundation_2d_fold_boundaries_20261123/`
- **Parameters**: `Pr = 0.72`, `gamma = 1.0`, Pier map `(a, b, c) = (2.0, 0.6, 0.5)`.
- **Sweeps**:
  1. **Traditional near-`Ro = -1` cusp loop (`N = 120, 160, 200`)**: step `Hinf` along the exact augmented fold curve (`solve_thermal_fold_at_h`) from Fold 1 at `Ro = -1` (`Hinf ≈ -0.53276`) through the cusp (`c2_unit = 0`, `dRo/dHinf = 0`) to Fold 2 at `Ro = -1` (`Hinf ≈ -0.11331`), and locate the exact cusp `(Ro_cusp, Tw_cusp, Hinf_cusp)` by bisection on `c2_unit(Hinf) = 0`.
  2. **Consistent left fold locus (`N = 120, 160, 200`)**: continue the augmented consistent fold leftward from `Ro = -0.5` (`Tw ≈ 1.69334`) across `Ro = -0.705, -0.710` past `Tw = 1.99` to the zero-wall-density boundary `Tw = 2.0` (`chi_w = 0`), pinpointing the exact `Ro` crossings of `Tw = 1.99` and `Tw = 2.0`.
  3. **Traditional high-`Tw` fixed-`Hinf` resolution check (`Ro = -0.99, -0.95, -0.90`, `N = 120, 160, 240`)**: trace `Tw(Hinf)` from isothermal `Hinf` up to `-0.0025` to test grid convergence and resolve the `L040` `Ro = -0.99` `"unresolved"` status and the `N = 120` `Ro = -0.90` reversal.

## 4. Verified results and superseded interpretations (2026-11-23)

### 4.1 Foundation regression gates (`work/results/foundation_audit_20261123/`)

- **Analytic derivatives (`derivative_gate.csv`)**: At centered finite-difference step `1e-5` on a general perturbed state with non-zero boundary defects, maximum relative errors across `_residual_jacobian`, `_jacobian_directional_derivative`, `_residual_ro_derivative`, and `_fold_ro_column` are `1.284e-8` (`BEKThermal`, down from `1.015e-1` prior to the `J[rG, rG]` repair) and `2.044e-8` (`BEKConsistent`).
- **Exact augmented folds (`augmented_fold_regression.csv`, `N = 120`)**:
  - Traditional `Ro = -1` Fold 1: `Tw = 1.0480217312`, `Hinf = -0.532761677`, `sigma_ratio = 4.44e-16`, `c2_unit = +8.1948e-3`.
  - Traditional `Ro = -1` Fold 2: `Tw = 1.0301446602`, `Hinf = -0.113312926`, `sigma_ratio = 9.86e-17`, `c2_unit = -3.0117e-2`.
  - Consistent `Ro = -0.5` Fold: `Tw = 1.6933382206`, `Hinf = -0.088697404`, `sigma_ratio = 4.44e-16`, `c2_unit = +4.5104e-4`.
- **Zero-mode radial outer collapse (`zero_mode_outer_window_reaudit.csv`)**: On `N = 320`, evaluating `vF / epsilon^2` on `[0, 10]` (including the $Y = O(\epsilon)$ wall boundary layer where $v_F(0) = 0 \neq b_o(0^+)$) gives relative-$L^2$ differences `12.03%` (`0.02` vs `0.01`) and `6.74%` (`0.015` vs `0.01`). Restricting to the outer interval `[0.50, 10.0]` reduces these errors to `1.995%` and `1.007%` (`[0.25, 10.0]`: `2.452%` and `1.199%`), confirming that all four rescaled components `(vG, vT, vH/epsilon, vF/epsilon^2)` collapse in the outer zone.

### 4.2 Two-model boundary and cusp audit (`work/results/foundation_2d_fold_boundaries_20261123/`)

1. **Traditional BEK codimension-two cusp (`traditional_cusp_convergence.csv`)**:
   - Fold 1 (`c2_unit > 0`) and Fold 2 (`c2_unit < 0`) connect smoothly along `Hinf` and annihilate at a genuine codimension-two cusp converged to 11 digits across `N = 120, 160, 200`:
     - `Ro_cusp = -0.99372920389`, `Tw_cusp = 1.05458616912`, `Hinf_cusp = -0.446136827` (`|c2_unit| <= 1.5e-10`, while `second_sigma_ratio` remains `O(1e-6)`).
2. **Traditional BEK `Ro > Ro_cusp` (`traditional_tail_resolution_summary.csv`)**:
   - At `Ro = -0.99, -0.95, -0.90` across `N = 120, 160, 240`, `Tw(Hinf)` increases strictly monotonically (`dec = 0`) from `Tw = 1.0` through `Hinf = -0.0025` toward the shared analytical tail curve `T_tail(Ro) = 2 - (omega/s)^2`.
   - At `Ro = -0.99` (just `0.00373` above `Ro_cusp`), a shallow post-cusp inflection plateau near `Hinf ≈ -0.47, Tw ≈ 1.060` (`dTw/dHinf ≈ 0.029 > 0`) combined with the old inexact `J[rG, rG]` caused `L040`'s fixed-`Tw` sweep to stall; `Ro = -0.99` is now resolved as a fold-free `thermal_tail` branch (`Tw_tail = 1.99977869`). Likewise, the `N = 120` reversal beyond `Hinf = -0.00214` at `Ro = -0.90` is an under-resolved tail artifact (`L_T > 720`).
3. **Consistent BEK left fold boundary (`consistent_left_boundary_crossings.csv`)**:
   - Continuing the augmented fold leftward from `Ro = -0.5` across `N = 120, 160, 200` shows no smooth-to-fold disappearance in `[-0.710, -0.705]`. Instead, the non-degenerate simple fold locus (`c2_unit > 0`) crosses:
     - `Tw = 1.99` (the old script's artificial `MAX_TW` cap) at `Ro = -0.7081925299`, `Hinf = -0.5078892159`;
     - `Tw = 2.00` (`chi_w = 0`, the exact wall-density positivity boundary of the linear Boussinesq law for `gamma = 1`) at `Ro = -0.714146152`, `Hinf = -0.518580098`.
   - This supersedes the manual's characterization of `[-0.710, -0.705]` as a `"smooth–fold transition"`: for `Ro < -0.714146`, the isothermal-connected consistent branch reaches zero wall density (`chi_w = 0`) before encountering the fold.

