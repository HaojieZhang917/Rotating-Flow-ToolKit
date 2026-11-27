# Fluid-Physics Upgrade ("Three Additions & Three Simplifications") — 2026-11-26

## 1. Purpose and Positioning

Following the global *Journal of Fluid Mechanics* / *Physical Review Fluids* literature review, this study executes the **fluid-physics-first restructuring** of Flagship Paper 1:

### Three Simplifications ("Three Cuts")
1. **Three-Closure Physical Core**: Main-text formulation retains only three self-consistent physical closures in uniform physical velocity-flux variables `(W, U, V, T)`:
   - **Traditional centrifugal-only Boussinesq** (`chi(T) s^2 + (V^2 - s^2) - omega^2`, `div(u) = 0`),
   - **Frame-consistent Boussinesq** (`Lopez, Marques & Avila 2013, JFM 737, 56-77`; `Blackburn, Lopez, Singh & Smits 2021, JFM 924, R1`: `chi(T) V^2 - omega^2`, `chi(T) = 1 - gamma(T - 1)`, `div(u) = 0`),
   - **Zero-Mach ideal-gas boundary layer** (`Paolucci 1982`; `Ostrach & Thornton 1958`: `chi(T) = 1/T`, `div(rho u) = 0`, constant-property / Chapman / real-air Sutherland transport).
   Intermediate slices (`Solenoidal_IdealGas`, `Lab-Frame Centrifugal`, `0 < s < 1`) are strictly confined to mechanism subsections.
2. **Inertial-Frame "Ghost Buoyancy" Physical Mechanism at `Ro = -1`**: In `(W, U, V, T)`, the radial swirl-buoyancy difference between Traditional and Consistent is simply `(1 - chi(T))(V^2 - s^2)`. At `Ro = -1` (`omega = 0`), fluid in the outer thermal tail (`V -> 0`, stationary in the laboratory!) has zero true acceleration, yet Traditional imposes a fictitious inward radial force `-gamma (T - 1) s^2` on non-rotating gas, choking outward centrifugal pumping at `Tw,c1 = 1.04802173`.
3. **Physical Aspect-Ratio & Confinement Realizability Window (Replacing Unclosed Mellin Normal Form)**: As suction shuts down (`epsilon = |W_inf|/|Ro| -> 0+`), the outer thermal–swirl layer thickens to `delta_outer ~ ell / epsilon`. The 1D boundary-layer approximation holds when and only when:
   - Radial disk scale: `Pi_R = R / delta_outer = epsilon * sqrt(Re_R) >> 1` (aspect ratio `delta_outer / R << 1`, `partial_rr << partial_zz`),
   - Axial shroud/gap scale: `Pi_H = epsilon * H_c / ell >> 1`,
   - Axial gravity neglect: `g * beta* * Delta T* / (Omega^2 * ell) << epsilon^3`.

---

## 2. Three High-Value Physical & Analytical Additions

### Addition 1: Thermodynamic Convexity Criterion `Gamma_EoS > 3/2`, Arbitrary-`Pr` Suction Barrier & Sutherland Real-Air Verification
- **General Thermodynamic Convexity Index (`Gamma_EoS`)**: Along the outer inviscid–diffusive slow manifold `chi(theta) q(g)^2 = omega^2` (`-1 < Ro < 0`), differentiating twice yields for any smooth isobaric state law `chi(theta) > 0, chi'(theta) < 0`:
  ```text
  theta_gg / theta_g = (Ro / q) * [ 2 * chi * chi'' / (chi')^2 - 3 ] = (Ro / q) * (2 * Gamma_EoS - 3).
  ```
  Evaluating the backward phase-space trajectory (`s_back = 1 - g`, starting from `h_tilde(0) = -1 < 0`) at any putative zero `h_tilde = 0` eliminates `Pr` identically:
  ```text
  d(h_tilde)/d(1 - g) |_{h_tilde = 0} = (Ro * p / q^2) * (2 * Gamma_EoS - 3).
  ```
  Since `Ro < 0` and `p = g_zeta > 0`, `h_tilde = 0` is an **impenetrable strict barrier** (`h_0(Ro; Pr) < 0` for **every** `Pr in (0, inf)`) whenever `Gamma_EoS = chi * chi'' / (chi')^2 > 3/2`!
  - **Ideal gas (`chi = 1/theta`)**: `Gamma_EoS = 2 > 3/2` -> unconditional suction entrainment `h_0^LM(Ro; Pr) < 0` for all `Pr > 0` (even when `Pr > 1` lifts `h_0^LM` into `(-1, 0)`, e.g. `h_0^LM(-0.95; Pr=20) = -5.456e-3 < 0`), hence **zero `fold-tail` bifurcations at any Prandtl number**.
  - **Linearized Boussinesq (`chi = 1 - gamma(theta - 1)`)**: `Gamma_EoS = 0 < 3/2` -> barrier inverted (`> 0`), so `h_0^Bouss(Ro; Pr)` crosses zero for every `Pr > 0`:
    - `Pr = 0.20`: `(Ro_t, Tw_t) = (-0.62699311, 1.80758686)`
    - `Pr = 0.72`: `(Ro_t, Tw_t) = (-0.47036742, 1.66158742)`
    - `Pr = 2.00`: `(Ro_t, Tw_t) = (-0.33552095, 1.51261512)` (verified by full spectral BVP at `Ro = -0.44`: folds at `Tw,c = 1.652488 > Tw,tail = 1.630017`)
    - `Pr = 7.00`: `(Ro_t, Tw_t) = (-0.19069199, 1.32272282)`.
- **Real-Air Sutherland Verification (`S_mu = 110.4/300`, `S_k = 194.0/300`, temperature-varying `Pr(T)`)**: Verified across `N = 160, 240` and `Ro in {-1.0, -0.75, -0.50, -0.25}` (`sutherland_air_branches.csv`): **zero folds** everywhere, monotone continuation up to `Tw = 4.0` at `Ro = -1` (`Minf = -0.7805`) and monotone convergence to `Tw,tail = (Omega_D / Omega_F)^2` for `-1 < Ro < 0`.

### Addition 2: Full BEK Interval `Ro in [-1, +1]` & Cooled/Heated Master Existence Law
- Using uniform physical variables `(W, U, V, T)` (`BEKUnifiedPhysics.jl`), decaying half-line thermal BEK boundary layers exist **when and only when downward axial suction (`W_inf < 0`) is maintained**, i.e. near-wall centrifugal force beats the ambient radial pressure gradient:
  ```text
  rho_w* * Omega_D^2 > rho_inf* * Omega_F^2   <==>   chi(Tw) * s(Ro)^2 > omega(Ro)^2.
  ```
- **Low-Mach Ideal Gas (`chi = 1/Tw`)**: Governed across the **entire co-rotating BEK family `Ro in [-1, +1)`** by the single master curve `0 < Tw < (s(Ro)/omega(Ro))^2 = (Omega_D/Omega_F)^2`:
  - `-1 <= Ro < 0` (`Omega_D > Omega_F`): `(Omega_D/Omega_F)^2 > 1` is the **upper heating limit** (all cooled states `0 < Tw <= 1` exist smoothly);
  - `Ro = 0` (`Omega_D = Omega_F`, solid-body Ekman): isothermal `Tw = 1` has `W_inf = 0`, whereas **any wall cooling `0 < Tw < 1` drives pure centrifugal natural convection** (`W_inf < 0`, `W_inf -> 0-` smoothly as `Tw -> 1-`, `ekman_ro0_cooled_branches.csv`);
  - `0 < Ro < 1` (`Omega_D < Omega_F`, super-rotating Bödewadt side): isothermal and heated walls (`Tw >= 1 > (Omega_D/Omega_F)^2`) have upward axial efflux (`W_inf > 0`), advecting wall heat to `+inf` and precluding a decaying half-line thermal layer; **cooling the rotating disk below `Tw < (Omega_D/Omega_F)^2 < 1` makes wall gas dense enough to reverse Bödewadt efflux into downward suction (`W_inf < 0`)**, verified numerically across `Ro = +0.05 .. +0.70` (`positive_ro_cooled_suction_reversal.csv`). At `Ro = +1` (`Omega_D = 0`), `(Omega_D/Omega_F)^2 = 0`, so no finite cooling can reverse stationary-disk Bödewadt efflux.
- **Second Failure of Linearized Boussinesq on the Cooled Bödewadt Side**: Because `chi(Tw) = 2 - Tw` caps cold density at `chi(0) = 2` as `Tw -> 0+`, `Tw,tail^Bouss(Ro) = 2 - (Omega_F/Omega_D)^2` crosses **absolute zero `Tw = 0`** at `Omega_F / Omega_D = sqrt(2)` (`Ro = (sqrt(2)-1)*... => Ro_zero^cool = +0.32623792`), falsely predicting total non-existence for all `Tw > 0` across `Ro in [0.3262, 1)`.

### Addition 3: Similarity-Subspace Temporal Spectrum, Double Instability & Lopez-vs-Blackburn Mass Matrices
- **Traditional `Ro = -1` S-Curve (`N = 120, 160`)**:
  - Lower isothermal-connected branch (`W_inf in [-0.8845, -0.5328]`, `Tw in [1, 1.04802]`): **0 unstable modes** (temporally stable in similarity subspace);
  - Across **Fold 1** (`W_inf = -0.5327615, Tw = 1.04802173`): first real mode crosses `0` into `+` (`unstable_count = 1` on middle branch, peaking at `lambda_1 = +4.472e-2`);
  - Across **Fold 2** (`W_inf = -0.1133015, Tw = 1.03014466`): instead of restabilizing, a **second** real mode crosses `0` into `+` (`unstable_count = 2` on upper branch)! Thus **zero stable similarity states exist anywhere for `Tw > 1.04802173`**.
- **Frame-Consistent `Ro = -0.60` Fold (`N = 120, 160, 200`, `Lopez 2013` vs `Blackburn 2021`)**:
  - Far-field continuous-spectrum edge sits at exact inertial oscillation frequency `Im(lambda) = +-2 * omega(-0.60) = +-1.040000`, with `Re(lambda) -> 0-` as `O(N^-2)` (`-4.84e-5 -> -2.66e-5 -> -1.67e-5`);
  - Right at `W_inf,c = -0.1850831, Tw,c = 1.8208614`, a purely real discrete mode (`Im(lambda) = 0`) crosses `lambda = 0` **identically** under both `Lopez (2013)` (`B_UU = B_VV = I`) and `Blackburn (2021)` (`B_UU = B_VV = diag(chi(T))`);
  - On the post-fold branch (`7-8` significant digits converged across `N = 120, 160, 200`), `Blackburn`'s reduced hot-gas momentum inertia (`chi < 1`) leaves thermal storage `Pr * partial_t T` dominant in the opposing thermal–swirl modal norm, moderating the post-fold growth rate by `16%–32%` (`+7.514e-3` vs `+1.050e-2` at `W_inf = -0.100`), before both decay toward `0+` as `W_inf -> 0-`.
  - *Scope note*: All temporal eigenvalues above pertain strictly to the axisymmetric similarity subspace, not 3D Type-I/Type-II hydrodynamic stability.

## 3. Source Code and Output Artifacts
- Shared module: `work/src/BEKUnifiedPhysics.jl` and Sutherland extension in `work/src/BEKLowMach.jl`
- Drivers: `work/scripts/run_three_additions_physics_20261126.jl`, `work/scripts/track_discrete_fold_eigenmode_20261126.jl`
- Verified data directory: `work/results/three_additions_physics_20261126/`
