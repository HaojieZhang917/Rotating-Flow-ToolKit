"""Check the radial development of the incident HLNS core response."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


DPI = 450
INK = "#243448"
CASES = {
    "baseline": ("Baseline", INK, "-"),
    "inner_shift": ("Shifted inner boundary", "#236fa1", "--"),
    "outer_shift": ("Shifted outer boundary", "#b44836", "-."),
    "strong_sponge": ("Stronger sponges", "#188176", ":"),
    "fine_baseline": ("Finer baseline grid", "#785998", (0, (5, 1, 1, 1, 1, 1))),
}


def plot_growth(rows, output):
    profiles = {
        case: np.sort(rows[rows["case"] == case], order="r")
        for case in np.unique(rows["case"])
    }
    baseline = profiles["baseline"]
    r = baseline["r"]
    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "grid.color": "#dce5ed", "axes.axisbelow": True,
    })
    fig, ((levels, dependence), (forcing, difference)) = plt.subplots(
        2, 2, figsize=(11.4, 6.15), sharex=True, layout="constrained",
        gridspec_kw={"height_ratios": (2.45, 1)},
    )
    dependence.sharey(levels)
    fig.suptitle(r"Incident core growth  ·  $n=-10$, $\omega_{\rm rot}/\Omega=8$",
                 fontsize=15, fontweight="semibold")

    for column, label, color in (
        ("core_peak", "Core peak", INK),
        ("stator_peak", "Stator-side peak", "#b44836"),
        ("rotor_peak", "Rotor-side peak", "#236fa1"),
    ):
        levels.semilogy(r, baseline[column], color=color, lw=1.7, label=label)
    levels.set(title="(a) Baseline amplitude", ylabel=r"Peak $|\hat v_f|/(\Omega\delta)$")
    levels.legend(frameon=False, loc="best")

    envelope = baseline["force_envelope"]
    relative_envelope = envelope / np.max(envelope)
    forcing.plot(r, relative_envelope, color="#657b90", lw=1.5)
    forcing.fill_between(r, 0, relative_envelope, color="#657b90", alpha=0.14)
    forcing.set(title="Radial body-force envelope", ylabel="Relative force", ylim=(0, 1.08))

    for name in (*CASES, *(case for case in profiles if case not in CASES)):
        if name not in profiles:
            continue
        case = profiles[name]
        label, color, linestyle = CASES.get(name, (name, "#748a9d", "-"))
        rc, peak = case["r"], case["core_peak"]
        dependence.semilogy(rc, peak, color=color, lw=1.55, linestyle=linestyle, label=label)
        if name != "baseline":
            overlap = (r >= rc[0]) & (r <= rc[-1])
            relative = 100 * (np.interp(r[overlap], rc, peak) / baseline["core_peak"][overlap] - 1)
            difference.plot(r[overlap], relative, color=color, lw=1.4, linestyle=linestyle)

    lst = baseline["lst_amplitude"]
    valid_lst = np.isfinite(lst) & (lst > 0)
    if np.any(valid_lst):
        start = r[valid_lst][0]
        dependence.semilogy(r[valid_lst], lst[valid_lst], color="#72685c",
                            linestyle=(0, (6, 4)), lw=1.9,
                            label=rf"LST trend anchored at $r/\delta={start:g}$")
    dependence.set(title="(b) Core peak and spatial-growth trend")
    dependence.legend(frameon=False, fontsize=8.5, loc="best")

    difference.axhline(0, color="#879bad", lw=0.8)
    difference.set(title="Core peak relative to the baseline", ylabel="Difference (%)")
    for axis in (forcing, difference):
        axis.set_xlabel(r"Radius $r/\delta$")
    for axis in (levels, dependence, forcing, difference):
        axis.set_xlim(r[0], r[-1])
        axis.grid(axis="y", linewidth=0.65)
    dependence.tick_params(axis="y", labelleft=False)

    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_incident_growth"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    profiles = np.genfromtxt(folder / "profiles.csv", names=True, delimiter=",", dtype=None,
                             encoding="utf-8")
    output = folder / "hlns_incident_growth_check.png"
    plot_growth(profiles, output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
