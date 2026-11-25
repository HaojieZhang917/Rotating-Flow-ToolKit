# Low-Mach Variable-Density BEK Hierarchy: Model Specification and Validation Plan (2026-11-23)

## 1. Objective

The acceleration-consistent Boussinesq model (`work/src/BEKConsistent.jl`) removes the traditional model's premature `Ro = -1` saddle-node (`Tw = 1.04802`, `|beta Delta T| = 0.048`), but exhibits a finite fold band on `Ro in [-0.714146, -0.470367]` terminating at a singular `fold–tail` junction `(Ro_t, Tw,t) ≈ (-0.4703674, 1.6615874)` and crossing zero wall density (`chi_w = 0`) at `(Ro, Tw) ≈ (-0.7141462, 2.00)`. Because `|beta Delta T| ≈ 0.66–1.00` in that window is `O(1)`, the small-density-perturbation premise of the Boussinesq approximation is no longer asymptotically controlled there.

This study constructs a matched, self-consistent **zero-Mach-number (`Mr -> 0`) variable-density BEK similarity solver** (`work/src/BEKLowMach.jl`) on the identical Chebyshev–Pier semi-infinite grid (`BEKIsothermal.BEKOperators`) to adjudicate:

1. whether the acceleration-consistent Boussinesq model is the exact `O(Delta T)` asymptotic tangent of the constant-property low-Mach equations across `Ro` (whereas the traditional centrifugal closure incurs an `O(Delta T)` error);
2. whether the `Ro in [-0.714146, -0.470367]` fold–tail band persists in a true variable-density low-Mach gas (`chi(T) = 1/T`), or arises specifically from the linearized equation of state `chi(T) = 1 - gamma(T - 1)` at `O(1)` heating;
3. how transport-property variation (`mu(T) = kappa(T) = T^sigma`, `sigma = 0` vs `sigma = 1`) and mass-flux continuity (`div(rho u) = 0` vs diagnostic `div(u) = 0`) affect existence, multiplicity, and thermal-tail delocalization across `-1 <= Ro < 0`.

## 2. Parent equations and four-rung hierarchy

Under the Lingwood BEK convention (`Ro = (Omega_F - Omega_D)/Omega`, `Co = 2 - Ro - Ro^2`, `s = Co/2`, `omega = s + Ro`, `ell = sqrt(nu_inf / Omega)`, `eta = z / ell`), let:

- `u_r = -r Omega Ro F(eta)`,
- `u_phi = r Omega [s + Ro G(eta)] = r Omega q(eta)`,
- `u_z = -ell Omega Ro H(eta)`,
- `T = T_dim(eta) / T_inf`, `chi(T) = rho / rho_inf`, `mu(T) = mu_dim / mu_inf = T^sigma`, `kappa(T) = k_dim / k_inf = T^sigma` (constant `Pr = 0.72`).

In the `Mr -> 0` boundary-layer limit (`z << r`, uniform radial temperature, negligible viscous dissipation and axial gravity), the far-field rigid rotation imposes radial pressure gradient `dp/dr = rho_inf Omega_F^2 r` (scaled by `rho_inf = 1`, **not** local `rho`).

### 2.1 Self-consistent Low-Mach Variable-Density BEK (`mass_continuity = true`, `eos = :ideal_gas`)

Using the dimensionless axial mass-flux function `M(eta) = chi(T(eta)) H(eta)` (so `H(eta) = M(eta) / chi(T(eta)) = T(eta) M(eta)` and `M(infinity) = H_infinity` since `T(infinity) = 1`):

```text
M' + 2 chi(T) F = 0,
(mu(T) F')' + Ro * (chi(T) F^2 + M F') - chi(T) * q^2 / Ro + omega^2 / Ro = 0,
(mu(T) G')' + Ro * (2 chi(T) F G + M G') + chi(T) Co F = 0,
(kappa(T) T')' + Pr * Ro * M T' = 0,
```

with `chi(T) = 1 / T`, `mu(T) = kappa(T) = T^sigma`, and boundary conditions:

```text
M(0) = F(0) = G(0) = 0,   T(0) = Tw,
M_x(-1) = 0,   F(infinity) = 0,   G(infinity) = 1,   T(infinity) = 1.
```

Two self-consistent physical endpoints are evaluated:

- **`LowMach_ConstProp` (`sigma = 0.0`)**: isolates variable inertia/buoyancy and mass-flux continuity with constant dynamic viscosity and conductivity (`mu = kappa = 1`).
- **`LowMach_Chapman` (`sigma = 1.0`)** (plus `sigma = 0.7` power-law check): includes ideal-gas temperature-dependent viscosity and thermal conductivity (`mu = kappa = T`).

### 2.2 Term-isolation diagnostic (`Solenoidal_IdealGas`: `mass_continuity = false`, `eos = :ideal_gas`, `sigma = 0.0`)

In accordance with `AGENTS.md`, we separately label the hybrid solenoidal diagnostic (`H' + 2F = 0`, `T'' + Pr*Ro*H*T' = 0`, with `chi(T) = 1/T` multiplying the momentum accelerations). Comparing `BEKConsistent` (`chi = 1 - (T-1)`) -> `Solenoidal_IdealGas` (`chi = 1/T`, `div u = 0`) -> `LowMach_ConstProp` (`chi = 1/T`, `div(rho u) = 0`) cleanly separates **state-equation linearization** from **velocity-divergence compressibility**.

### 2.3 Exact Dorodnitsyn–Howarth invariance at `Ro = -1` and Low-Mach outer DAE

1. **Exact `Ro = -1` invariance (`sigma = 1`)**: Under `dy = chi(T) d_eta = d_eta / T`, `LowMach_Chapman` reduces to:
   `M_y + 2F = 0`, `F_yy + Ro(F^2 + M F_y) - q^2/Ro + T * omega^2/Ro = 0`, `G_yy + Ro(2FG + M G_y) + Co F = 0`, `T_yy + Pr Ro M T_y = 0`.
   At `Ro = -1` (`omega = 0`), the `T * omega^2 / Ro` coupling vanishes identically, so `M_inf(Tw) = H_inf(Tw) = H_inf,iso` is strictly independent of `Tw` for all `Tw > 0` and no fold can exist.
2. **Low-Mach outer DAE (`epsilon = -M_inf = -H_inf -> 0+`, `-1 < Ro < 0`)**:
   In slow coordinate `Y = epsilon * eta` (and rescaled `d_zeta = mu(theta)^(-1) dY` for any `mu = kappa = theta^sigma`), radial momentum collapses to the slow manifold `chi(theta) q^2 = omega^2 => theta(g) = q^2 / omega^2`, yielding the wall-tail curve:
   `Tw,tail^LM(Ro) = (s(Ro) / omega(Ro))^2`.
   Unlike linear Boussinesq (`theta_gg / theta_g = -3r/q`), ideal-gas inversion gives `theta_gg / theta_g = +r/q`, so the outer ODE system becomes:
   `g_zeta = p`, `p_zeta = -r p^2 / q - Pr r h_tilde p`, `h_tilde_zeta = [-r p^2 / q + (1 - Pr) r h_tilde p] / q`.
   For `r = Ro < 0` and `Pr = 0.72 < 1`, `h_tilde_zeta > 0` wherever `p > 0` and `h_tilde <= 0`; since `h_tilde(infinity) = -1`, `h_tilde(0) < -1 < 0` for every `-1 < Ro < 0` (no sign reversal of `h_tilde(0)`).

## 3. Planned verification and numerical sweeps

All outputs are directed to new directories under `work/results/low_mach_hierarchy_20261123/`:

1. `work/scripts/verify_low_mach_hierarchy_20261123.jl`:
   - **Gate LM1**: centered finite-difference verification of `_residual_jacobian` and `_residual_ro_derivative` for `sigma in (0.0, 0.7, 1.0)`, `Solenoidal_IdealGas`, and exact machine-precision regression of `eos = :linear, mass_continuity = false, sigma = 0` against `BEKConsistent`.
   - **Gate LM2**: `Ro = -1` `LowMach_Chapman` invariance test on the physical `eta` grid from `Tw = 1.0` to `Tw = 3.0` (`N = 120, 160`).
   - **Gate LM3**: small-`Delta T` (`Tw - 1 in {0.005, 0.01, 0.02, 0.04}`) asymptotic convergence order test of `Traditional` and `Consistent` against `LowMach_ConstProp` at `Ro = -1.0, -0.5, -0.2`.
2. `work/scripts/run_low_mach_phase_diagram_20261123.jl`:
   - Full `Ro = -1` continuation (`Tw in [1.0, 3.0]`) across all models.
   - Multi-`Ro` continuation (`Ro in [-0.85, -0.75, -0.70, -0.60, -0.50, -0.4703674, -0.40, -0.30, -0.20, -0.10]`, `N = 160` and `N = 240` cross-check) testing monotonicity of `Tw(M_inf)`, absence/presence of folds, and convergence to `Tw,tail^LM(Ro) = (s/omega)^2`.
   - Direct integration of the Low-Mach generic outer DAE (`g in [0, 1]`) and comparison with finite-`epsilon` (`M_inf = -epsilon`) Low-Mach BVP solutions.


## 4. Verified numerical results and physical conclusions (2026-11-23)

### 4.1 Operator derivatives, `Ro = -1` Chapman invariance, and small-`Delta T` decomposition (`Gate LM1–LM3`)

Outputs: `work/results/low_mach_hierarchy_20261123/verification/` (`gate_lm1_derivatives.csv`, `gate_lm2_dh_invariance.csv`, `gate_lm3_small_dt_hierarchy.csv`).

1. **Gate LM1 (Analytic Jacobian & `Ro`-derivative checks)**:
   - Centered finite-difference directional error (`step = 1e-5`) at `Ro = -0.55, Tw = 1.45` with perturbed boundary rows across all five configurations (`lowmach_constprop`, `lowmach_sigma_0.7`, `lowmach_chapman`, `solenoidal_idealgas_diag`, `consistent_boussinesq`): `err_J in [3.57e-10, 3.62e-10]`, `err_dRo in [3.90e-10, 1.43e-9]`.
   - Regression of `consistent_boussinesq_config()` against `BEKConsistent`: `||R_1 - R_2||_inf = 0.00e+00`, `||J_1 - J_2||_inf = 2.78e-17`, `||dR/dRo_1 - dR/dRo_2||_inf = 8.88e-16`.
2. **Gate LM2 (`Ro = -1` Dorodnitsyn–Howarth invariance on the physical `eta` grid)**:
   - For `LowMach_Chapman` (`chi = 1/T, mu = kappa = T`) across `Tw in [1.0, 3.0]` (`N = 120, 160`), `|Minf(Tw) - Minf(1.0)| <= 2.14e-10`, dimensionless radial and azimuthal wall shear stresses remain invariant to 11+ digits (`tau_r,w = 0.510232618867`, `tau_phi,w = 0.615922014399`), and wall heat flux `q_w = 0.32857340225 * (Tw - 1)` scales strictly linearly with `Tw - 1`.
3. **Gate LM3 (Four-way small-`Delta T` asymptotic error decomposition, `dT = Tw - 1 in {0.005, 0.01, 0.02, 0.04}`)**:
   - **Acceleration closure error (`|Traditional - Consistent|`, fixed `div u = 0`)**: `O(dT)` across all `Ro` (`1.632e-2 -> 1.943e-1` at `Ro = -1.0`, reversing the sign of `dHinf/ddT` from `-0.0713` to `+3.31` and triggering the spurious `Tw = 1.04802` fold; `9.024e-3 -> 7.085e-2` at `Ro = -0.5`; `7.863e-3 -> 5.814e-2` at `Ro = -0.2`).
   - **State-equation linearization error (`|Consistent - Solenoidal_IdealGas|`, fixed `div u = 0`)**: strictly `O(dT^2)` (`4.0x` growth per doubling of `dT`: `1.221e-7 -> 5.724e-6` at `Ro = -1.0`; `6.729e-6 -> 4.458e-4` at `Ro = -0.5`; `4.208e-5 -> 2.806e-3` at `Ro = -0.2`), confirming that the acceleration-consistent Boussinesq model is the exact first-order solenoidal tangent of the momentum equations.
   - **Thermal-dilatation continuity shift (`|Solenoidal_IdealGas - LowMach_ConstProp|`, fixed `chi = 1/T, mu = kappa = 1`)**: `O(beta Delta T)` (`1.373e-3 -> 1.080e-2` at `Ro = -1.0`; `3.458e-3 -> 2.692e-2` at `Ro = -0.5`), arising from `M' = -2 chi(T) F` vs `H' = -2 F` when the gas expansion parameter `gamma = beta T_inf = 1` is `O(1)`.

### 4.2 Full BEK Low-Mach phase diagram, outer DAE collapse, and adjudication of the Boussinesq `fold–tail` band

Outputs: `work/results/low_mach_hierarchy_20261123/phase_diagram/` (`ro_minus1_hierarchy_branches.csv`, `multi_ro_lowmach_summary.csv`, `multi_ro_lowmach_branches.csv`, `generic_outer_dae_h0_comparison.csv`, `lowmach_outer_profile_collapse_Ro_m0p5.csv`).

1. **`Ro = -1` von Karman strong-heating continuation (`Tw in [1.0, 3.0]`, `N = 160`)**:
   - Every acceleration-consistent / variable-density model continues smoothly without any saddle-node (`Tw = 3.0` reached cleanly by `LowMach_ConstProp` at `Minf = -0.66436559`, `LowMach_PowerLaw(0.7)` at `Minf = -0.80830423`, `LowMach_Chapman` at `Minf = -0.88447411`, and diagnostic `Solenoidal_IdealGas` at `Hinf = -0.96167680`; `Consistent Boussinesq` continues smoothly up to its `chi_w = 0` positivity ceiling `Tw -> 2.0`).
2. **Complete absence of `Tw` folds across `-1 < Ro < 0` in all ideal-gas Low-Mach models**:
   - Across all 60 heated continuations (`N = 160` and `N = 240`, `Ro in {-0.85, -0.75, -0.70, -0.60, -0.50, -0.4703674165, -0.40, -0.30, -0.20, -0.10}`, spanning `LowMach_ConstProp`, `LowMach_Chapman`, and diagnostic `Solenoidal_IdealGas`), **zero `Tw` folds occur (`dTw_decreases = 0` in 60/60 runs)**.
   - Both self-consistent physical models (`LowMach_ConstProp` and `LowMach_Chapman`) additionally exhibit strictly monotone axial mass entrainment `dMinf/dTw > 0` (`dMinf_decreases = 0` in 40/40 runs) from `Tw = 1` all the way to suction shutdown `Minf -> 0-`. (`Solenoidal_IdealGas` exhibits a benign non-singular suction-magnitude maximum `Minf_min = -1.062835` near `Tw > 1` only at `Ro = -0.85`, with `Tw` still strictly increasing.)
3. **Universal centrifugal-neutralization boundary and `O(epsilon)` outer DAE collapse**:
   - In dimensional variables (`Omega_D = Omega s(Ro)`, `Omega_F = Omega omega(Ro)`), the outer slow manifold `chi(T) q^2 = omega^2` at the wall (`G = 0 => q = s`) expresses exact neutralization between outward near-wall centrifugal force `rho_w Omega_D^2 r` and the inward ambient radial pressure gradient `rho_inf Omega_F^2 r`:
     `rho_w Omega_D^2 = rho_inf Omega_F^2  <=>  Tw,tail^LM(Ro) = (s(Ro) / omega(Ro))^2 = (Omega_D / Omega_F)^2`.
   - Quadratic `Minf -> 0-` extrapolation on `N = 240` matches `(s/omega)^2` across `Ro in [-0.60, -0.10]` to relative error `1.14e-6..3.42e-4` (`LowMach_ConstProp`), `3.46e-6..3.38e-4` (`LowMach_Chapman`), and `1.92e-7..2.44e-6` (`Solenoidal_IdealGas`).
   - Direct comparison of `N = 240` `LowMach_ConstProp` profiles at `Ro = -0.50` (`Tw,tail^LM = 3.24`, `h0 = -1.27904349`) against the Low-Mach outer DAE on `Y = epsilon * eta in [0.5, 10.0]` confirms clean `O(epsilon)` convergence: relative `L^2` errors `(G, T, M/epsilon)` halve from `(4.002%, 4.594%, 0.830%)` at `epsilon = 0.04` to `(2.049%, 2.378%, 0.425%)` at `epsilon = 0.02` and `(1.018%, 1.186%, 0.212%)` at `epsilon = 0.01`.
4. **Physical mechanism adjudicating `L069` (why Consistent Boussinesq folds on `[-0.71415, -0.47037]` while Low-Mach gas does not)**:
   - Along the slow manifold `chi(theta) q(g)^2 = omega^2`, the linearized Boussinesq state law `chi = 2 - theta` produces a concave profile `theta(g) = 2 - omega^2 / q^2` with `theta_gg / theta_g = -3r / q`, driving the outer axial-flow matching constant `h0(Ro)` across zero at `Ro_t = -0.4703674` (`h0 in [-1.0097, +3.2333]` on `[-0.95, -0.05]`) and forcing heated branches for `Ro < Ro_t` to overshoot `T_tail^Bouss` and fold back.
   - Replacing only the state law by `chi = 1 / theta` flips `theta(g) = q^2 / omega^2` to convex (`theta_gg / theta_g = +r / q`), keeping `h0(Ro) < 0` throughout `(-1, 0)` even in `Solenoidal_IdealGas` (`[-1.0446, -0.1008]`) and strictly `h0(Ro) < -1 < 0` (`[-3.9432, -1.0150]`) in self-consistent Low-Mach (`div(rho u) = 0`, independent of `sigma`).

### 4.3 Evidence scope

- All results in this document apply to steady axisymmetric BEK similarity base flows on the semi-infinite domain (`Mr -> 0`, uniform `Tw`, negligible axial gravity and viscous dissipation).
- They do **not** establish three-dimensional Type-I/Type-II linear stability or finite-radius elliptic edge selection, which are separate downstream problems outside the steady similarity existence scope.
