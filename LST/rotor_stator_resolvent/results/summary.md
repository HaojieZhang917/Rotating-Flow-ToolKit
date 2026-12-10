# Resolvent PoC Quantitative Summary (`resolvent-poc`)

- Total wall-clock runtime: `1599.0 s`
- Operator / Scattering / Fast Modal Functional / Adjoint errors: `< 1e-13`
- Stator Reynolds-stress basis: Orthonormal `C^∞` Gaussian-polynomial modes (`O(η^2)` at wall, `< 1e-15` in core/rotor, exact analytical `d/dζ`)

## 1. Pitfall Diagnostics (`Re_h = 1000`)

- **Trap 1 (Unmasked Full-Cavity SVD at `n=16, ω_R=8`)**: Rotor layer (`ζ <= 6δ`) captures `99.8920%` of optimal forcing energy, Core captures `0.1026%`, Stator layer (`ζ >= Z-6δ`) captures `5.350e-03%`.
- **Trap 2 (Stator Baseflow & Eddy-Viscosity Regularization)**:

| Operator Model | `n_f` | `σ_1` | `σ_1/σ_2` | Optimal `r_s*/δ` | Outer-Zone Share (`r >= 345δ`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `laminar` | `0` | `6.7123e-03` | `3.96` | `383.0` | `74.9%` |
| `laminar` | `-11` | `1.5495e-01` | `4.01` | `268.0` | `19.8%` |
| `turb_quasi` | `0` | `2.2445e-03` | `1.63` | `266.0` | `0.3%` |
| `turb_quasi` | `-11` | `1.0868e-01` | `1.65` | `273.0` | `18.1%` |
| `turb_eddy` | `0` | `2.2488e-03` | `1.72` | `266.0` | `0.3%` |
| `turb_eddy` | `-11` | `1.0060e-01` | `1.64` | `273.0` | `14.9%` |

## 2. Direct vs Roughness-Scattering Composite Harmonic Resolvent (`n_out=16, ω_R=8, c=2.54δ`)

| `Re_h` | Pathway | `n_f -> 16` | Energy `σ_1` | Energy Type-I Mis. | Modal `|A_I|` Gain | Modal `r_s*/δ` | `h*_modal/δ` | `h*_energy/δ` | `h*_H2/δ` |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1000` | `direct_smooth` | `16 -> 16` | `1.302e-04` | `87.1%` | `2.191e-07` | `338.0` | — | — | — |
| `1000` | `rough_scatter` | `-12 -> 16` | `5.773e-02` | `28.8%` | `1.713e-04` | `382.0` | `1.279e-05` | `2.255e-05` | `2.553e-05` |
| `1000` | `rough_scatter` | `-11 -> 16` | `3.813e-02` | `14.1%` | `1.012e-04` | `271.0` | `2.165e-05` | `3.415e-05` | `3.808e-05` |
| `1000` | `rough_scatter` | `-10 -> 16` | `2.062e-02` | `33.6%` | `1.502e-04` | `268.0` | `1.459e-05` | `6.314e-05` | `6.142e-05` |
| `1000` | `rough_scatter` | `-9 -> 16` | `1.492e+00` | `17.9%` | `7.550e-03` | `267.0` | `2.902e-07` | `8.726e-07` | `1.024e-06` |
| `1000` | `rough_scatter` | `-8 -> 16` | `5.550e-03` | `17.0%` | `1.833e-05` | `307.0` | `1.196e-04` | `2.346e-04` | `2.596e-04` |
| `1000` | `rough_scatter` | `-6 -> 16` | `3.459e-02` | `14.2%` | `1.313e-04` | `383.0` | `1.669e-05` | `3.765e-05` | `4.416e-05` |
| `2000` | `direct_smooth` | `16 -> 16` | `6.873e-05` | `83.4%` | `3.106e-08` | `266.0` | — | — | — |
| `2000` | `rough_scatter` | `-12 -> 16` | `2.247e-02` | `33.5%` | `9.333e-05` | `369.0` | `3.328e-06` | `3.060e-05` | `3.194e-05` |
| `2000` | `rough_scatter` | `-11 -> 16` | `2.769e-02` | `13.5%` | `6.146e-05` | `271.0` | `5.054e-06` | `2.482e-05` | `2.576e-05` |
| `2000` | `rough_scatter` | `-10 -> 16` | `2.074e-02` | `16.8%` | `4.458e-05` | `268.0` | `6.967e-06` | `3.315e-05` | `3.463e-05` |
| `2000` | `rough_scatter` | `-9 -> 16` | `3.686e-01` | `20.4%` | `2.119e-03` | `267.0` | `1.466e-07` | `1.864e-06` | `1.989e-06` |
| `2000` | `rough_scatter` | `-8 -> 16` | `1.423e-03` | `82.4%` | `7.800e-06` | `281.0` | `3.982e-05` | `4.830e-04` | `3.839e-04` |
| `2000` | `rough_scatter` | `-6 -> 16` | `5.131e-02` | `13.0%` | `1.843e-04` | `384.0` | `1.686e-06` | `1.340e-05` | `1.429e-05` |
