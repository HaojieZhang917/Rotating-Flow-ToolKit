"""Plot the measurements and finest-grid fields from validate_hlns.jl."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


BLUE, ORANGE, INK = "#176ba0", "#bc5319", "#253249"
DPI = 450
plt.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
    "axes.edgecolor": "#8091a1", "grid.color": "#dce4eb", "axes.axisbelow": True,
})


def save(fig, folder, name):
    for extension in ("png", "pdf"):
        fig.savefig(folder / f"{name}.{extension}", dpi=DPI, facecolor="white")
    plt.close(fig)


def samples(rows, case, response):
    selected = rows[(rows["case"] == case) & (rows["response"] == response)]
    return np.sort(selected, order="r")


def amplitude(rows):
    return rows["amplitude_re"] + 1j * rows["amplitude_im"]


def propagation(rows, folder, best_case):
    inlet = samples(rows, best_case, "inlet")
    r = inlet["r"]
    a = amplitude(inlet)
    alpha = inlet["local_alpha_re"] + 1j * inlet["local_alpha_im"]
    integral = np.r_[0, np.cumsum(np.diff(r) * (alpha[:-1] + alpha[1:]) / 2)]
    lst = np.exp(1j * integral)
    phase = np.unwrap(np.angle(a / a[0]))

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.6), layout="constrained")
    fig.suptitle(r"Type-I propagation in the rotor layer  ·  $Re_h=1000$, $n=16$, $\omega_{lab}=24$",
                 fontsize=15, fontweight="semibold")
    left, right = axes
    left.set_title("Downstream growth")
    left.plot(r, np.abs(lst), "--", color=INK, lw=2, label="Integrated local LST")
    left.plot(r, np.abs(a / a[0]), "o-", color=BLUE, ms=4, lw=1.5, label="HLNS inlet mode")
    left.set_ylabel(r"Normalized amplitude  $|A(r)| / |A(330\delta)|$")
    left.legend(frameon=False, loc="upper left")

    right.set_title("Phase difference relative to local LST")
    right.axhline(0, color=INK, ls="--", lw=1)
    right.plot(r, 1000 * (phase - integral.real), "o-", color=BLUE, lw=1.5, ms=4)
    right.set_ylabel("HLNS − local LST  (mrad)")
    for ax in axes:
        ax.set_xlabel(r"Radius  $r/\delta$")
        ax.grid(axis="y")
    save(fig, folder, "step2_hlns_propagation")


def diagnostics(rows, folder, best_case):
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.6), layout="constrained")
    fig.suptitle("Grid, outlet and modal fit checks", fontsize=15, fontweight="semibold")
    comparisons = [("coarse", "refined", "Coarse to\nrefined"), ("refined", "finest", r"$N=52$ to" "\n" r"$N=64$")]
    if best_case == "high_resolution":
        comparisons.append(("finest", best_case, r"$N=64$ to" "\n" r"$N=88$"))
    comparisons.append(("refined", "extended", "Outlet and\nsponge shift"))
    left, right = axes
    for i, (response, label, color, marker) in enumerate((
        ("inlet", "Type-I inlet", BLUE, "o"), ("force", "Stator body force", ORANGE, "s"),
    )):
        changes = []
        for a, b, _ in comparisons:
            x, y = (amplitude(samples(rows, case, response)) for case in (a, b))
            changes.append(100 * np.linalg.norm(x - y) / np.linalg.norm(y))
        bars = left.bar(np.arange(len(comparisons)) + (i - 0.5) * 0.36, changes, width=0.24,
                        color=color, label=label)
        left.bar_label(bars, labels=[f"{value:.2g}%" for value in changes], padding=3, color=INK,
                       fontsize=9)

        finest = samples(rows, best_case, response)
        right.semilogy(finest["r"], 100 * finest["shape_residual"], color=color, lw=1.6,
                       marker=marker, ms=4, label=label)

    left.set_title("Change in downstream complex amplitude")
    left.set_xticks(range(len(comparisons)), [label for _, _, label in comparisons])
    left.set_ylabel("Relative change (%)")
    left.set_yscale("log")
    left.set_ylim(top=42)
    left.legend(frameon=False, loc="upper right", fontsize=9)
    right.set_title("Residual after fitting one Type-I mode")
    right.set_xlabel(r"Radius  $r/\delta$")
    right.set_ylabel("Relative shape residual (%)")
    right.legend(frameon=False, loc="center right", fontsize=9)
    for ax in axes:
        ax.grid(axis="y", which="major")
    save(fig, folder, "step2_hlns_diagnostics")


def fields(folder):
    rows = np.genfromtxt(folder / "step2_hlns_azimuthal_fields.csv", delimiter=",", names=True)
    r, z = np.unique(rows["r"]), np.unique(rows["z_over_gap"])
    shape = (len(r), len(z))
    v_inlet = rows["inlet_v_re"].reshape(shape).T
    v_force = np.hypot(rows["force_v_re"], rows["force_v_im"]).reshape(shape).T
    fig, axes = plt.subplots(2, 1, figsize=(10.8, 7.6), sharex=True, layout="constrained")
    fig.suptitle(rf"Azimuthal velocity response  ·  $N_z={len(z)-1}$, $\Delta r/\delta={r[1]-r[0]:g}$",
                 fontsize=15, fontweight="semibold")
    upper, lower = axes

    core = (z <= 0.19)[:, None] & (r <= 360)[None, :]
    peak = np.max(np.abs(v_inlet[core]))
    im = upper.pcolormesh(r, z, v_inlet, shading="gouraud", cmap="RdBu_r", vmin=-peak, vmax=peak,
                          rasterized=True)
    upper.set_ylim(0, 0.18)
    upper.set_title(r"(a) Type-I inlet mode, rotor layer  ·  $\mathrm{Re}\,\hat v$")
    fig.colorbar(im, ax=upper, label=r"$\mathrm{Re}\,\hat v/(\Omega\delta)$", aspect=22, pad=0.02,
                 extend="both")

    peak = np.max(v_force)
    floor = peak * 1e-5
    im = lower.pcolormesh(r, z, np.maximum(v_force, floor), shading="gouraud", cmap="viridis",
                          norm=LogNorm(vmin=floor, vmax=peak), rasterized=True)
    lower.set_ylim(0, 1)
    lower.set_title(r"(b) Stator body-force response, full gap  ·  $|\hat v|$ on a log scale")
    lower.scatter(304, 0.955, marker="+", s=85, color="white", linewidths=1.4)
    lower.annotate("Force center", (304, 0.955), (309, 0.85), color="white", fontsize=9,
                   arrowprops={"arrowstyle": "-", "color": "white", "lw": 0.8})
    fig.colorbar(im, ax=lower, label=r"$|\hat v|/(\Omega\delta)$", aspect=22, pad=0.02, extend="min")
    for ax in axes:
        ax.axvspan(360, r[-1], color="#60768a", alpha=0.2)
        for station in (330, 356):
            ax.axvline(station, color="#7a899a", alpha=0.9, lw=1.1, ls="--")
        ax.set_ylabel(r"Gap coordinate  $\zeta/Z$")
        ax.set_xlim(r[0], r[-1])
    upper.text(343, 0.174, "Measurement interval", color=INK, ha="center", va="top", fontsize=9)
    upper.text(375, 0.174, "Outlet sponge", color=INK, ha="center", va="top", fontsize=9)
    lower.set_xlabel(r"Radius  $r/\delta$")
    save(fig, folder, "step2_hlns_fields")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "global_check"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    rows = np.genfromtxt(folder / "step2_hlns_profiles.csv", delimiter=",", names=True,
                         dtype=None, encoding="utf-8")
    best_case = "high_resolution" if np.any(rows["case"] == "high_resolution") else "finest"
    propagation(rows, folder, best_case)
    diagnostics(rows, folder, best_case)
    fields(folder)
    print(f"Wrote three HLNS figures as {DPI} dpi PNGs and PDFs to {folder}")


if __name__ == "__main__":
    main()
