#!/usr/bin/env python3
"""
Order-of-magnitude heuristic estimation of the stator-edge long-to-short-wave
velocity spectral ratio R_s = |U_s,long| / |U_s,short| via 2D horizontal
quadratic self-convolution of convective-ridge turbulence fluctuations
weighted by the exact 1D stator boundary-layer operator gain.

Strictly avoids any fabricated experimental operating points or unmeasured R_a.

Reads:
  - results/jfm_audit_supplements/stator_turb_bl_params.csv
  - results/jfm_audit_supplements/stator_1d_operator_gain.csv

Writes:
  - results/hlns_roughness_closure/stator_quadratic_conv_Rs.csv
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
SUPP_DIR = ROOT / "results" / "jfm_audit_supplements"
RC_DIR = ROOT / "results" / "hlns_roughness_closure"
RC_DIR.mkdir(parents=True, exist_ok=True)


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def quad_self_conv_ratio(
    K_long: tuple[float, float],
    om_long: float,
    K_short: tuple[float, float],
    om_short: float,
    Uc: tuple[float, float],
    utau: float,
    ds99: float,
    ridge_shape: str = "lorentzian",
    gamma_c: float = 0.35,
    ell_s: float = 1.60,
    nk: int = 121,
    kmax: float = 3.5,
) -> dict[str, float]:
    """
    Evaluate 2D wavenumber quadratic self-convolution (E_1 * E_1)(K, omega_lab)
    using exact analytical frequency convolution along omega' + omega'' = omega_lab.
    Note: because k' + (K - k') = K, the convective detuning satisfies
        (omega' - k'.Uc) + (omega'' - (K-k').Uc) = omega_lab - K.Uc
    independently of the integrated wavenumber k'.
    """
    k1 = np.linspace(-kmax, kmax, nk)
    dk = k1[1] - k1[0]
    kx, ky = np.meshgrid(k1, k1, indexing="ij")
    kmag1 = np.hypot(kx, ky)
    L_corr = 0.5 * ds99
    # 2D turbulent energy spectrum (Kraichnan / von Karman smooth spectral roll-off)
    S1 = (1.0 + (kmag1 * L_corr) ** 2) ** (-5.0 / 3.0)
    # Sweeping + viscous-turnover broadening width
    dw1 = np.sqrt((gamma_c * kmag1 * utau) ** 2 + (utau / ds99) ** 2)

    def eval_K(Kvec: tuple[float, float], om_lab: float) -> tuple[float, float, float, float]:
        kr, kt = Kvec
        k2x = kr - kx
        k2y = kt - ky
        kmag2 = np.hypot(k2x, k2y)
        S2 = (1.0 + (kmag2 * L_corr) ** 2) ** (-5.0 / 3.0)
        dw2 = np.sqrt((gamma_c * kmag2 * utau) ** 2 + (utau / ds99) ** 2)
        det = om_lab - (kr * Uc[0] + kt * Uc[1])
        if ridge_shape == "lorentzian":
            dw_eff = dw1 + dw2
            phi_conv = (1.0 / math.pi) * dw_eff / (dw_eff ** 2 + det ** 2)
        elif ridge_shape == "gaussian":
            dw_eff = np.sqrt(dw1 ** 2 + dw2 ** 2)
            phi_conv = (1.0 / (math.sqrt(2.0 * math.pi) * dw_eff)) * np.exp(-0.5 * (det / dw_eff) ** 2)
        else:
            raise ValueError(ridge_shape)
        E_TT = float(np.sum(S1 * S2 * phi_conv) * (dk * dk))
        kh = math.hypot(kr, kt)
        # Body-force divergence factor: horizontal k_h^2 vs full 3D (k_h^2 + ell_s^-2)
        F_horiz = E_TT * (kh ** 2)
        F_3d = E_TT * (kh ** 2 + ell_s ** (-2))
        return E_TT, F_horiz, F_3d, det

    E_L, Fh_L, F3_L, det_L = eval_K(K_long, om_long)
    E_S, Fh_S, F3_S, det_S = eval_K(K_short, om_short)
    return {
        "detuning_long": det_L,
        "detuning_short": det_S,
        "ratio_TT_amp": math.sqrt(E_L / max(E_S, 1e-300)),
        "ratio_F_horiz_amp": math.sqrt(Fh_L / max(Fh_S, 1e-300)),
        "ratio_F_3d_amp": math.sqrt(F3_L / max(F3_S, 1e-300)),
    }


def main():
    bl_rows = read_csv_dicts(SUPP_DIR / "stator_turb_bl_params.csv")
    op_rows = read_csv_dicts(SUPP_DIR / "stator_1d_operator_gain.csv")

    bl_map = {(int(r["re"]), float(r["R0"]), r["model"]): r for r in bl_rows}
    op_map = {(int(r["re"]), r["model"], int(r["nf"])): r for r in op_rows}

    r0 = 304.0
    nt = 16
    omR = 8.0
    K_short = (0.4942, nt / r0)
    om_short = omR + nt  # +24.0

    out_rows = []
    for re_h in (1000, 2000):
        for model in ("SA", "ML"):
            p = bl_map[(re_h, r0, model)]
            utau = float(p["utau_Om_delta"])
            ds99 = float(p["delta_s99_delta"])
            y_levels = [
                ("y+15", (float(p["Ur_y15"]), float(p["Uth_y15"]))),
                ("y+30", (float(p["Ur_y30"]), float(p["Uth_y30"]))),
                ("y+50", (float(p["Ur_y50"]), float(p["Uth_y50"]))),
                ("half99", (float(p["Ur_half99"]), float(p["Uth_half99"]))),
            ]
            for nf in (-11, -10, -9, -8):
                K_long = (0.10, nf / r0)
                om_long = omR + nf
                op_r = op_map[(re_h, model, nf)]
                g_op_iso = float(op_r["op_ratio_iso"])
                for shape in ("lorentzian", "gaussian"):
                    for y_lbl, Uc in y_levels:
                        res = quad_self_conv_ratio(
                            K_long, om_long, K_short, om_short, Uc, utau, ds99, ridge_shape=shape
                        )
                        Rs_quad_3d = res["ratio_F_3d_amp"] * g_op_iso
                        Rs_quad_horiz = res["ratio_F_horiz_amp"] * g_op_iso
                        out_rows.append({
                            "re": re_h,
                            "model": model,
                            "nf": nf,
                            "ridge_shape": shape,
                            "conv_height": y_lbl,
                            "utau_Om_delta": f"{utau:.4f}",
                            "delta_s99_delta": f"{ds99:.4f}",
                            "detuning_long": f"{res['detuning_long']:.4f}",
                            "detuning_short": f"{res['detuning_short']:.4f}",
                            "ratio_TT_amp": f"{res['ratio_TT_amp']:.4f}",
                            "ratio_F_horiz_amp": f"{res['ratio_F_horiz_amp']:.4f}",
                            "ratio_F_3d_amp": f"{res['ratio_F_3d_amp']:.4f}",
                            "G_op_ratio_iso": f"{g_op_iso:.4f}",
                            "Rs_quad_3d": f"{Rs_quad_3d:.4f}",
                            "Rs_quad_horiz": f"{Rs_quad_horiz:.4f}",
                        })

    out_path = RC_DIR / "stator_quadratic_conv_Rs.csv"
    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {out_path} ({len(out_rows)} rows)")

    sa_lorentz = [float(r["Rs_quad_3d"]) for r in out_rows if r["model"] == "SA" and r["ridge_shape"] == "lorentzian"]
    sa_gauss = [float(r["Rs_quad_3d"]) for r in out_rows if r["model"] == "SA" and r["ridge_shape"] == "gaussian"]
    sa_tt = [float(r["ratio_TT_amp"]) for r in out_rows if r["model"] == "SA" and r["ridge_shape"] == "lorentzian"]
    print(f"SA pure TT ratio (Lorentzian): [{min(sa_tt):.2f}, {max(sa_tt):.2f}]")
    print(f"SA operator-weighted Rs_quad_3d (Lorentzian): [{min(sa_lorentz):.2f}, {max(sa_lorentz):.2f}]")
    print(f"SA operator-weighted Rs_quad_3d (Gaussian):   [{min(sa_gauss):.2f}, {max(sa_gauss):.2f}]")


if __name__ == "__main__":
    main()
