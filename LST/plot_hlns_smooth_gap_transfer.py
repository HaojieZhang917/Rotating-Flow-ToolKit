"""Plot the smooth-cavity HLNS comparison at the common radius r/δ = 330."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_csv(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def complex_column(rows, name):
    return rows[name + "_re"] + 1j * rows[name + "_im"]


def plot_transfer(output):
    fine = output / "fine"
    prediction = read_csv(fine / "prediction.csv")
    colors = {1000: "#14679d", 2000: "#ae4c26"}
    fig, axes = plt.subplots(3, 2, figsize=(8.6, 8.5), sharex=True, layout="constrained")
    for column, n in enumerate((-9, -11)):
        axes[0, column].set_title(fr"$n={n}$")
        for re, color in colors.items():
            tag = f"Re{re}_n{n}"
            profile = read_csv(fine / f"{tag}_velocity.csv")
            flux = read_csv(fine / f"{tag}_flux.csv")
            base = prediction[(prediction["n"] == n) & (prediction["Re"] == re)][0]
            zr, zs = base["zr_over_gap"], base["zs_over_gap"]
            z = profile["z_over_gap"]
            u, v = (complex_column(profile, c) for c in ("u", "v"))
            us = u[np.argmin(abs(z - zs))]
            style = {"color": color, "label": fr"$Re_h={re}$"}

            axes[0, column].semilogy(z, np.hypot(abs(u), abs(v)), **style)
            interior = (z > 0) & (z < 1)
            phase = np.rad2deg(np.unwrap(np.angle(u[interior] / us)))
            phase -= phase[np.argmin(abs(z[interior] - zs))]
            axes[1, column].plot(z[interior], phase, **style)
            axes[2, column].plot(flux["z_over_gap"], flux["axial_pressure_work"], **style)
            for ax in axes[:, column]:
                for edge in (zr, zs):
                    ax.axvline(edge, color=color, alpha=0.45, lw=0.8, ls=":")
        axes[2, column].axhline(0, color="0.65", lw=0.65)
        axes[2, column].ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        axes[2, column].set_xlabel(r"$z/H$ (rotor $\to$ stator)")
        for ax in axes[:, column]:
            ax.grid(axis="y", alpha=0.18)
    axes[0, 0].set_ylabel(r"$\sqrt{|\hat u|^2+|\hat v|^2}/(\Omega\delta)$")
    axes[1, 0].set_ylabel(r"Unwrapped phase of $\hat u/\hat u_s$ [deg]")
    axes[2, 0].set_ylabel(r"Axial pressure work $\frac{1}{2}\mathrm{Re}(\hat p\hat w^*)$")
    axes[0, 1].legend(frameon=False)
    fig.suptitle(r"Smooth cavity, $r/\delta=330$, $\omega_R/\Omega=8$")
    fig.savefig(output / "transfer_profiles.png", dpi=240)
    plt.close(fig)


def compare_inviscid_core(output):
    fine = output / "fine"
    prediction = read_csv(fine / "prediction.csv")
    colors = {1000: "#14679d", 2000: "#ae4c26"}
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6), sharex=True, layout="constrained")
    for case in prediction:
        re, n = int(case["Re"]), int(case["n"])
        tag = f"Re{re}_n{n}"
        column = 0 if n == -9 else 1
        profile = read_csv(fine / f"{tag}_velocity.csv")
        edges = read_csv(fine / f"{tag}_edges.csv")
        flux = read_csv(fine / f"{tag}_flux.csv")
        station = edges[np.isclose(edges["r"], 330.0)][0]
        z = profile["z_over_gap"]
        u = complex_column(profile, "u")
        u_num = u[np.argmin(abs(z - 0.2))] / u[np.argmin(abs(z - 0.5))]
        m = complex(case["m_re"], case["m_im"])
        sigma = 2 * case["K"] * case["sigma_eff_over_f"]
        gap = np.sqrt(re)
        zr = case["zr_over_gap"]
        lid_ratio = np.cosh(m * gap * (0.2 - zr)) / np.cosh(m * gap * (0.5 - zr))
        pass_ratio = np.exp(-m.real * 0.3 * gap) if m.real > 0 else np.nan

        # Initialize the two-branch inviscid solution only at the shared midplane node.
        # The pressure is already collocated with w by the solver output routine.
        z_flux = flux["z_over_gap"]
        mid = np.argmin(abs(z_flux - 0.5))
        assert np.isclose(z_flux[mid], 0.5)
        p = complex_column(flux, "p")
        w = complex_column(flux, "w")
        p0, w0 = p[mid], w[mid]
        core = (z_flux >= 0.2) & (z_flux < 0.5) & ~np.isclose(z_flux, 0.5)
        core[mid] = True
        height = z_flux[core]
        p, w = p[core], w[core]
        distance = (height - 0.5) * gap
        c, s = np.cosh(m * distance), np.sinh(m * distance)
        p_th = p0 * c + (1j * sigma * w0 / m) * s
        w_th = w0 * c + (m * p0 / (1j * sigma)) * s
        error = []
        for actual, theory in ((p, p_th), (w, w_th)):
            # The initialization point is excluded from the complex profile error.
            error.append(np.linalg.norm(theory[:-1] - actual[:-1]) / np.linalg.norm(actual[:-1]))
        flux_mid = 0.5 * np.real(p0 * np.conj(w0))
        rows.append((re, n, abs(m), abs(u_num), np.angle(u_num, deg=True),
                     pass_ratio, abs(lid_ratio), np.angle(lid_ratio, deg=True),
                     float(station["Th"]), float(case["single_pass"]),
                     float(case["rigid_lid_amplitude"]), *error, flux_mid))
        for field, style, label in ((p, "-", "HLNS"), (p_th, "--", "Inviscid")):
            color = colors[re]
            axes[0, column].plot(height, abs(field / p0), style, color=color,
                                     label=fr"{label}, $Re_h={re}$")
            phase = np.rad2deg(np.unwrap(np.angle(field / p0)))
            axes[1, column].plot(height, phase - phase[-1], style, color=color)

    for column, n in enumerate((-9, -11)):
        axes[0, column].set_title(fr"$n={n}$")
        axes[1, column].set_xlabel(r"$z/H$")
        for ax in axes[:, column]:
            ax.grid(axis="y", alpha=0.2)
    axes[0, 0].set_ylabel(r"$|\hat p/\hat p(0.5H)|$")
    axes[1, 0].set_ylabel("Relative pressure phase [deg]")
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.suptitle(r"Inviscid reconstruction from HLNS midplane data")
    fig.savefig(output / "inviscid_core.png", dpi=240)
    plt.close(fig)

    header = ("Re,n,abs_m,u_core_amplitude,u_core_phase_deg,inviscid_one_way_core,"
              "inviscid_lid_core_amplitude,inviscid_lid_core_phase_deg,Th,"
              "inviscid_one_way_gap,inviscid_lid_gap,pressure_complex_error,"
              "axial_velocity_complex_error,midplane_pressure_work")
    np.savetxt(output / "inviscid_comparison.csv", rows, delimiter=",", header=header,
               comments="", fmt=["%d", "%d"] + ["%.10g"] * 12)


def plot_wavenumber_spectrum(output):
    fine = output / "fine"
    local = read_csv(output / "local" / "local_spectrum.csv")
    colors = {1000: "#14679d", 2000: "#ae4c26"}
    fig, axes = plt.subplots(3, 2, figsize=(8.8, 8.6), sharex=True, layout="constrained")
    rows = []
    for column, n in enumerate((-9, -11)):
        axes[0, column].set_title(fr"$n={n}$")
        for re, color in colors.items():
            g = read_csv(fine / f"Re{re}_n{n}_spectrum.csv")
            l = local[(local["Re"] == re) & (local["n"] == n)]
            alpha = g["alpha"]
            band = (alpha >= 0.02) & (alpha <= 0.16)
            gur, gvr = (complex_column(g, c) for c in ("ur", "vr"))
            lur, lvr = (complex_column(l, c) for c in ("ur", "vr"))
            gtv = complex_column(g, "tv")
            ltv = complex_column(l, "tv")
            g_uhr = np.hypot(abs(gur), abs(gvr))
            l_uhr = np.hypot(abs(lur), abs(lvr))
            ab = alpha[band]

            axes[0, column].semilogy(ab, g_uhr[band], "-", color=color,
                                     label=fr"HLNS, $Re_h={re}$")
            axes[0, column].semilogy(ab, l_uhr[band], "--", color=color,
                                     label=fr"Local, $Re_h={re}$")
            axes[1, column].semilogy(ab, g["Th"][band], "-", color=color)
            axes[1, column].semilogy(ab, l["Th"][band], "--", color=color)

            def unwrap_pair(g_arr, l_arr, a_sub, a0=0.10):
                ga, la = np.angle(g_arr), np.angle(l_arr)
                gu, lu = np.unwrap(ga), np.unwrap(la)
                i0 = int(np.argmin(np.abs(a_sub - a0)))
                tg = ga[i0] - (2 * np.pi if ga[i0] > np.deg2rad(100.0) else 0.0)
                gu = gu - 2 * np.pi * np.round((gu[i0] - tg) / (2 * np.pi))
                lu = lu - 2 * np.pi * np.round((lu[i0] - gu[i0]) / (2 * np.pi))
                return np.rad2deg(gu), np.rad2deg(lu)

            gp, lp = unwrap_pair(gtv[band], ltv[band], ab)
            axes[2, column].plot(ab, gp, "-", color=color)
            axes[2, column].plot(ab, lp, "--", color=color)

            for a_sample in (0.04, 0.0461, 0.06, 0.08, 0.10, 0.12, 0.14):
                idx = int(np.argmin(np.abs(alpha - a_sample)))
                ib = int(np.argmin(np.abs(ab - alpha[idx])))
                rows.append((re, n, float(alpha[idx]), float(g_uhr[idx]), float(l_uhr[idx]),
                             float(g["Th"][idx]), float(l["Th"][idx]),
                             float(abs(gtv[idx])), float(abs(ltv[idx])),
                             float(gp[ib]), float(lp[ib])))

        for ax in axes[:, column]:
            ax.axvline(0.10, color="0.5", lw=0.8, ls=":")
            if n == -9:
                ax.axvline(0.0464, color="0.35", lw=0.8, ls="-.")
            ax.grid(axis="y", alpha=0.2)
        axes[2, column].set_xlabel(r"Radial wavenumber $\alpha\delta$")
    axes[0, 0].set_ylabel(r"$|\tilde U_{h,r}(\alpha)|$")
    axes[1, 0].set_ylabel(r"Spectral transfer $T_h(\alpha)$")
    axes[2, 0].set_ylabel(r"Unwrapped phase $\arg T_v(\alpha)$ [deg]")
    axes[0, 1].legend(frameon=False, fontsize=8)
    fig.suptitle(r"Radial wavenumber spectrum comparison, $\omega_R/\Omega=8$")
    fig.savefig(output / "wavenumber_spectrum.png", dpi=240)
    plt.close(fig)

    header = ("Re,n,alpha,hlns_Uhr,local_Uhr,hlns_Th,local_Th,"
              "hlns_Tv_amp,local_Tv_amp,hlns_Tv_phase_deg,local_Tv_phase_deg")
    np.savetxt(output / "wavenumber_comparison.csv", rows, delimiter=",", header=header,
               comments="", fmt=["%d", "%d"] + ["%.10g"] * 9)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?",
                        default=Path(__file__).parent / "results" / "hlns_smooth_gap")
    output = parser.parse_args().output
    plot_transfer(output)
    compare_inviscid_core(output)
    plot_wavenumber_spectrum(output)

