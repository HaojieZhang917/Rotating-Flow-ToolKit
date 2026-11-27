# Model definitions and notation

This document records the model choices that must be fixed before new calculations are used in a manuscript claim. It is a working specification, not evidence that the proposed equations or results have already been verified.

## 1. Physical problem and Rossby-number convention

The primary geometry is the Bodewadt--Ekman--von Karman (BEK) family: an infinite plane or disc rotating at dimensional angular velocity `Omega_D`, below fluid in rigid-body rotation at `Omega_F`. The two rotations have the same axis. Their difference is

```text
DeltaOmega = Omega_F - Omega_D.
```

The study adopts Lingwood's BEK differential-rotation Rossby parameter

```text
Ro = DeltaOmega / Omega,
```

with the associated Coriolis parameter

```text
Co = 2 - Ro - Ro^2.
```

The system rotation scale `Omega` and the sign convention must be rederived and checked against the dimensional boundary conditions before implementation. The three canonical limits are

| `Ro` | BEK limit | Physical interpretation |
|---:|---|---|
| `-1` | von Karman | rotating disc beneath otherwise stationary fluid |
| `0` | Ekman | small differential rotation relative to system rotation |
| `1` | Bodewadt | stationary plane beneath rotating fluid |

This `Ro` is not to be identified without qualification with the generic convective-to-Coriolis ratio `U/(2 Omega L)`. Consequently, no `1:Ro:Ro^2` density--acceleration hierarchy may be claimed from dimensional reasoning alone. Every coefficient must be traced through the BEK nondimensionalisation.

Rigid-body rotation of both the wall and far field preserves the radial similarity form. The primary steady base-flow problem should therefore remain an ODE boundary-value problem in the wall-normal similarity coordinate.

## 2. Physical model endpoints

All comparisons must be constructed from one parent dimensional equation, one nondimensionalisation and identical boundary conditions. The first required endpoints are:

1. **Traditional centrifugal Boussinesq model.** This is the preserved baseline model that produces the known von Karman and rotor--stator saddle-nodes.
2. **Canonical acceleration-consistent Boussinesq model.** Density fluctuation is coupled to all acceleration terms required by the frame-consistent Blackburn formulation. The exact steady BEK reduction must be derived rather than inferred from model names or existing code switches.
3. **Matched low-Mach compressible reference.** Selected small-temperature-difference cases are required before either Boussinesq endpoint is called more accurate. Density-law, property, compressibility and closure errors must be reported separately where possible.

The Lopez model is retained as a useful historical and diagnostic comparison, but it is not automatically identical to the canonical Blackburn endpoint because its local-time mass matrix and frame formulation differ.

## 3. Term-resolved diagnostic coefficients

Let `eta_j` multiply the density coupling to the `j`th acceleration contribution after the dimensional and BEK reductions have been checked. Candidate labels include local-time, convective/streamline-curvature, Coriolis and frame-centrifugal contributions.

The coefficients have the following interpretation:

| Value | Meaning |
|---:|---|
| `eta_j=0` | the selected density--acceleration coupling is omitted |
| `eta_j=1` | the coupling is retained at its derived coefficient |
| `0<eta_j<1` | diagnostic homotopy or finite perturbation used for sensitivity and bifurcation tracking |

Intermediate values are not new material or flow parameters and should not be optimised as empirical fit coefficients. Their allowed uses are:

- evaluate derivatives such as `dTw_c/deta_j` or `dalpha/deta_j`;
- validate adjoint predictions with small finite coefficient changes;
- continue between physically derived endpoint models to determine how a fold moves, escapes the validity range or annihilates at a cusp;
- diagnose interactions between acceleration contributions while all other conditions are frozen.

Any term-toggle result must be labelled a diagnostic rather than a fully self-consistent model validation. Independently toggling terms may also break frame covariance or another structural property; this must be checked and disclosed.

## 4. Primary observables and stability language

The primary base-flow observables are the fold locus `Tw_c(Ro)`, branch topology, wall shear, heat transfer, axial entrainment and the smallest Jacobian singular/eigenvalue measures.

At a fold, the intended structural sensitivity is

```text
dTw_c/deta_j = -<psi, partial_eta_j R>/<psi, partial_Tw R>,
```

where `psi` is the left null vector of the steady residual Jacobian. The formula and normalisation must be derived for the discretised constrained problem and verified by finite changes.

Two stability problems must remain distinct:

- **Similarity-subspace temporal stability:** axisymmetric disturbances that preserve the similarity form. This may establish a real zero mode and stability exchange at a saddle-node, but it is not full three-dimensional stability.
- **Local three-dimensional BEK stability:** Type-I/Type-II spatial or temporal modes under the local parallel-flow approximation. This is not finite-radius global stability.

## 5. Central hypothesis and falsification criteria

The working hypothesis is that BEK differential rotation changes the spatial structure and relative importance of density--acceleration couplings, and that small closure residuals can be strongly amplified near a saddle-node, producing large errors in fold and modal observables.

The hypothesis must be revised if one or more of the following occurs:

- traditional and canonical endpoint models have indistinguishable converged fold loci throughout the Boussinesq-valid range;
- apparent folds disappear under domain, resolution or continuation checks;
- term sensitivities fail finite-change validation;
- matched compressible calculations develop the same fold and sensitivity, indicating that the phenomenon is not attributable mainly to the Boussinesq closure;
- model differences are dominated by density-law or property errors rather than density--acceleration coupling.

## 6. Planned parameter record

Before the first production sweep, record in a dedicated file under `docs/`:

- the exact dimensional and nondimensional equations and sign conventions;
- the sampled `Ro`, `Tw`, `Pr`, domain and spectral resolutions;
- the endpoint and diagnostic `eta` paths;
- continuation tolerances and fold/cusp detection criteria;
- all external base-flow or compressible source-data dependencies;
- the output directory under `work/results/`.

## 7. Corrected thermal equation (2026-09-06)

Re-derivation from the Lingwood velocity scale gives
`T'' + Pr*Ro*H*T' = 0` for both thermal endpoint implementations. Any
pre-2026-09-06 non-von-Karman result using `T''-Pr*H*T'` is historical evidence
only and is superseded by the corrected outputs under
`work/results/corrected_energy_*`.

## 8. Matched zero-Mach variable-density endpoint (2026-11-23)

The matched `Mr -> 0` variable-density BEK hierarchy (`work/src/BEKLowMach.jl`, full specification and verified tables in `docs/LOW_MACH_VARIABLE_DENSITY_HIERARCHY_2026-11-23.md`) is defined on the identical Chebyshev–Pier rational map (`(a, b, c) = (2.0, 0.6, 0.5)`, `Pr = 0.72`) using axial mass-flux variable `M(eta) = chi(T) H(eta)`:

- **Self-consistent physical endpoints (`mass_continuity = true`, `chi(T) = 1/T`)**:
  - `LowMach_ConstProp` (`mu = kappa = 1`),
  - `LowMach_Chapman` (`mu = kappa = T`, plus `sigma = 0.7` power-law check).
- **Term-isolation diagnostic (`mass_continuity = false`, `chi(T) = 1/T`, `mu = kappa = 1`)**:
  - `Solenoidal_IdealGas` (labeled strictly as a diagnostic separating state-equation nonlinearity from velocity-divergence dilatation).

Note: `work/src/CompressibleBEKBaseflowResiduals.jl` multiplies local `rho` onto the entire radial centrifugal-pressure term (`rho * ((s + Ro*G)^2 - omega^2)/Ro`), which is exact only at `Ro = -1` (`omega = 0`). For `Ro != -1`, the far-field radial pressure gradient `+omega^2 / Ro` is scaled by ambient `rho_inf = 1`; `BEKLowMach.jl` enforces `-chi(T) * q^2 / Ro + omega^2 / Ro` exactly.

## 9. Uniform-in-`Ro` physical formulation, Sutherland air, and unsteady mass matrices (2026-11-26)

To eliminate the coordinate singularity of Lingwood's `Ro`-divided perturbation variables at `Ro = 0` and unify sub-rotating (`-1 <= Ro < 0`), solid-body Ekman (`Ro = 0`), and super-rotating (`0 < Ro <= 1`) thermal states across both wall heating (`Tw > 1`) and wall cooling (`0 < Tw < 1`), `work/src/BEKUnifiedPhysics.jl` implements the physical velocity-flux similarity variables:

```text
u_r* = r * Omega * U(eta),
u_phi* = r * Omega * V(eta),
rho* u_z* = rho_inf* * ell * Omega * W(eta)   (or u_z* = ell * Omega * W for div(u)=0),
T* = T_inf* * T(eta),
```

with `V(0) = s(Ro) = (2 - Ro - Ro^2)/2`, `V(inf) = omega(Ro) = s(Ro) + Ro`, and downward axial suction corresponding uniformly to `W_inf = W(inf) < 0` for all `Ro in [-1, 1]`. For `Ro != 0`, `(W, U, V, T) = (-Ro*M, -Ro*F, s(Ro) + Ro*G, T)` identically.

Three additional specifications are recorded (`work/scripts/run_three_additions_physics_20261126.jl` -> `work/results/three_additions_physics_20261126/`):

1. **Three-model physical core**: Main-text physical comparisons retain only three self-consistent closures — (i) Traditional centrifugal-only Boussinesq (`chi(T)*s^2 + (V^2 - s^2) - omega^2`), (ii) Frame-consistent Boussinesq (`Lopez, Marques & Avila 2013, JFM 737, 56-77`; `Blackburn, Lopez, Singh & Smits 2021, JFM 924, R1`: `chi(T)*V^2 - omega^2` with `chi = 1 - gamma*(T-1)` and `div(u) = 0`), and (iii) Zero-Mach ideal gas (`chi = 1/T`, `div(rho*u) = 0`). `Solenoidal_IdealGas` and `Lab-Frame Centrifugal` are retained strictly as mechanism diagnostics.
2. **Sutherland air transport**: `BEKLowMach.jl` and `BEKUnifiedPhysics.jl` add `lowmach_sutherland_config` / `unified_sutherland_model` with unequal reference-300 K air constants `S_mu = 110.4/300 = 0.368` and `S_k = 194.0/300 = 0.646667` (allowing local `Pr(T) = Pr_inf * mu(T)/kappa(T)` to vary with temperature), alongside arbitrary-`Pr in (0, inf)` outer slow-manifold verification.
3. **Similarity-subspace unsteady mass matrices**: Inside the axisymmetric similarity subspace (`J * q_hat = lambda * B * q_hat`, strictly distinct from 3D Type-I/Type-II hydrodynamic stability), `Lopez et al. (2013)` uses unit momentum mass blocks `B_UU = B_VV = I`, whereas `Blackburn et al. (2021)` uses density-weighted momentum mass blocks `B_UU = B_VV = diag(chi(T))` (`B_TT = Pr * I`, `B_WW = 0`). Both share identical steady states and zero-crossing fold loci (`lambda = 0`).
