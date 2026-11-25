"""Plot the rotor-layer velocity shape comparison from the Type-I inlet check."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


BLUE, ORANGE, GREEN, INK = "#176ba0", "#bc5319", "#16806a", "#253249"
DPI = 450
plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
    "axes.edgecolor": "#8091a1", "grid.color": "#dce4eb", "axes.axisbelow": True,
})


def save(fig, folder, stem):
    fig.savefig(folder / f"{stem}.png", dpi=DPI, facecolor="white")
    plt.close(fig)


def plot_profiles(rows, radius, folder):
    station = np.sort(rows[rows["r"] == radius], order="z_over_gap")
    z = station["z_over_gap"]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.5), sharey=True, layout="constrained")
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.885))
    fig.suptitle(
        rf"Type-I inlet mode at $r/\delta={radius:g}$  ·  "
        r"Profiles scaled by their complex $v$ at $\zeta/Z=0.0478$",
        y=0.985, fontsize=14, fontweight="semibold",
    )

    for component, upper, lower in zip("uvw", *axes):
        for part, label, color, marker in (("re", "Re", BLUE, "o"), ("im", "Im", ORANGE, "s")):
            hlns = station[f"hlns_{component}_{part}"]
            lst = station[f"lst_{component}_{part}"]
            upper.plot(hlns, z, color=color, lw=1.8, label=f"HLNS {label}")
            upper.plot(lst, z, color=color, marker=marker, mfc="white", ms=3.3,
                       linestyle="none", markevery=10, label=f"LST {label}")
            lower.plot(100 * (hlns - lst), z, color=color, lw=1.6, label=label)

        upper.set_title(rf"Normalized ${component}$")
        lower.set_title(rf"Difference in ${component}$")
        lower.set_xlabel("HLNS − LST (% of reference speed)")
        for axis in (upper, lower):
            axis.axvline(0, color="#a5b2bf", lw=0.8, zorder=0)
            axis.grid(axis="y")
            axis.set_ylim(z[0], z[-1])

    for axis in axes[:, 0]:
        axis.set_ylabel(r"Gap coordinate $\zeta/Z$")
    legend_lines, legend_labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(legend_lines, legend_labels, loc="upper center",
               bbox_to_anchor=(0.5, 0.943), ncols=4, frameon=False, columnspacing=2.0)
    save(fig, folder, "step2_hlns_type_i_shape_profiles")


def plot_errors(rows, high, folder):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    fig.suptitle("Type-I inlet mode in the rotor layer", fontsize=14, fontweight="semibold")
    left, right = axes
    for case, label, color, style in (
        ("finest", r"$N_z=64$, $\Delta r/\delta=0.25$", INK, "--"),
        ("extended", r"$N_z=64$, shifted outlet and sponge", GREEN, "-."),
        ("high_resolution", r"$N_z=88$, $\Delta r/\delta=0.125$", BLUE, "-"),
    ):
        data = np.sort(rows[rows["case"] == case], order="r")
        left.plot(data["r"], 100 * data["anchored_error"], linestyle=style,
                  color=color, lw=1.65, label=label)
    left.plot(high["r"], 100 * high["best_fit_error"], color=ORANGE, lw=1.5,
              linestyle=":", label=r"$N_z=88$, best common complex fit")
    left.set_title(r"Combined $u,v,w$ shape error")

    for component, color, marker in (("u", BLUE, "o"), ("v", GREEN, "s"), ("w", ORANGE, "^")):
        right.plot(high["r"], 100 * high[f"{component}_error"], color=color,
                   lw=1.65, ms=3.4, marker=marker, markevery=2, label=rf"${component}$")
    right.set_title(r"Component shape errors at $N_z=88$")

    for axis in axes:
        axis.set_xlabel(r"Radius $r/\delta$")
        axis.set_ylabel("Relative weighted error (%)")
        axis.set_ylim(bottom=0)
        axis.grid(axis="y")
        axis.legend(frameon=False, fontsize=9)
    save(fig, folder, "step2_hlns_type_i_shape_errors")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "global_check"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    errors = np.genfromtxt(folder / "step2_hlns_type_i_shape_errors.csv", delimiter=",", names=True,
                           dtype=None, encoding="utf-8")
    profiles = np.genfromtxt(folder / "step2_hlns_type_i_shape_profiles.csv", delimiter=",", names=True)
    high = np.sort(errors[errors["case"] == "high_resolution"], order="r")
    radius = high["r"][np.argmax(high["anchored_error"])]
    plot_profiles(profiles, radius, folder)
    plot_errors(errors, high, folder)
    print(f"Wrote two {DPI} dpi Type-I velocity shape figures to {folder}")


if __name__ == "__main__":
    main()
