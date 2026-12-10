# HLNS preliminary Type-I response check

Laminar Batchelor base, Re_h = 1000, n = 16, ω_lab = 24. The inner radius is 280δ.
The outlet sponge is quadratic with peak damping 4Ω. The body force is centered at
r = 304δ and ζ/Z = 0.955, with Gaussian widths 4δ and 0.02Z and carrier α = 0.448834.
Both responses use homogeneous conditions on the disks and at the outlet.

| Case | Axial order | Δr/δ | Outlet/δ | Sponge starts at r/δ | Unknowns | nnz(A) | Assembly / LU / 3 solves (s) |
|---|---|---|---|---|---|---|---|
| coarse | 44 | 1.00 | 390 | 360 | 19715 | 2425221 | 1.62 / 2.45 / 0.14 |
| refined | 52 | 0.50 | 390 | 360 | 46359 | 6769791 | 0.95 / 6.76 / 0.19 |
| extended | 52 | 0.50 | 402 | 370 | 51399 | 7512903 | 0.89 / 7.54 / 0.21 |
| finest | 64 | 0.25 | 390 | 360 | 113715 | 20424411 | 2.38 / 23.97 / 0.62 |
| high_resolution | 88 | 0.12 | 390 | 360 | 311787 | 76676211 | 10.72 / 113.61 / 2.08 |

From r/δ = 330 to 356, the complex amplitude is estimated by fitting the three velocity
components to the local Type-I shape in the rotor layer. A log-amplitude and unwrapped-phase
regression gives α. The LST reference uses the same fit on exp(i∫α_local dr).
Shape mismatch is the maximum relative weighted fit residual over the measurement stations.

| Case | Zero response (∞-norm) | Relative residual, inlet / force | α, LST | α, inlet | α, force | Shape mismatch, inlet / force |
|---|---|---|---|---|---|---|
| coarse | 0.0e+00 | 6.58e-12 / 1.73e-14 | 0.427252 -0.020583i | 0.429715 -0.022058i | 0.419638 -0.019369i | 5.17e-02 / 5.63e-01 |
| refined | 0.0e+00 | 1.32e-11 / 2.89e-14 | 0.427750 -0.020439i | 0.428829 -0.020907i | 0.419149 -0.017169i | 4.13e-03 / 5.65e-01 |
| extended | 0.0e+00 | 3.33e-10 / 2.44e-14 | 0.427750 -0.020439i | 0.428806 -0.020951i | 0.419169 -0.017153i | 4.26e-03 / 5.65e-01 |
| finest | 0.0e+00 | 2.57e-11 / 4.75e-14 | 0.427732 -0.020443i | 0.428750 -0.020917i | 0.419079 -0.017264i | 4.04e-03 / 5.48e-01 |
| high_resolution | 0.0e+00 | 9.45e-11 / 7.97e-13 | 0.427732 -0.020443i | 0.428744 -0.020918i | 0.419109 -0.017262i | 4.06e-03 / 5.55e-01 |

- Coarse to refined: relative change of the complex amplitude across the measurement stations is 8.677e-02 (inlet) and 1.410e-01 (force).

- Refined to finest: relative change of the complex amplitude across the measurement stations is 4.019e-03 (inlet) and 2.179e-02 (force).

- N=64 to N=88: relative change of the complex amplitude across the measurement stations is 1.378e-04 (inlet) and 2.642e-03 (force).

- Outlet and sponge shift: relative change of the complex amplitude across the measurement stations is 1.496e-03 (inlet) and 6.109e-04 (force).

The LST comparison is a propagation check for the inlet mode. The body-force fit also measures how much of the downstream field is left after fitting that local mode.
