"""Plot Type-I complex amplitudes at the common reference radius."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def plot(folder):
    rows = np.genfromtxt(folder / "step3_type_i_modal_windows.csv", delimiter=",", names=True,
                         dtype=None, encoding="utf-8")
    first = rows[0]
    reference = first["reference_radius"]
    width = first["window_right"] - first["window_left"]
    order, step = first["axial_order"], first["radial_step"]
    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "axes.grid.axis": "y", "axes.axisbelow": True,
                         "grid.color": "#dce4eb", "text.color": "#253249"})

    fig, axes = plt.subplots(2, 2, figsize=(10.4, 6.7), sharex=True, layout="constrained")
    fig.suptitle(rf"Type-I complex amplitude at $r_0/\delta={reference:g}$", fontsize=16,
                 fontweight="semibold")
    axes[0, 0].set_title(r"Magnitude $|A_0|$")
    axes[0, 1].set_title(r"Unwrapped phase $\arg A_0$")

    for i, (response, title) in enumerate((("inlet", "Type-I inlet"), ("force", "Stator body force"))):
        phase_anchor = None
        order_of_magnitude = None
        for method, label, color, style in (
            ("adjoint", "Spatial adjoint projection", "#176ba0", "o-"),
            ("fit", "Velocity shape fit", "#b85522", "s--"),
        ):
            data = rows[(rows["response"] == response) & (rows["method"] == method)]
            data = np.sort(data, order="window_center")
            amplitude = data["amplitude_re"] + 1j * data["amplitude_im"]
            phase = np.rad2deg(np.unwrap(np.angle(amplitude)))
            if phase_anchor is None:
                phase_anchor = phase[0]
                order_of_magnitude = int(np.floor(np.log10(np.max(np.abs(amplitude)))))
            phase -= 360 * np.round((phase[0] - phase_anchor) / 360)
            axes[i, 0].plot(data["window_center"], np.abs(amplitude) / 10.**order_of_magnitude,
                            style, color=color, ms=4, lw=1.5, label=label)
            axes[i, 1].plot(data["window_center"], phase, style, color=color, ms=4, lw=1.5)
        factor = rf"  ($\times 10^{{{order_of_magnitude}}}$)" if order_of_magnitude else ""
        axes[i, 0].set_ylabel(f"{title}\nMagnitude{factor}")
        axes[i, 1].set_ylabel("Phase (°)")

    for ax in axes.flat:
        ax.yaxis.set_major_locator(MaxNLocator(6))
    for ax in axes[-1]:
        ax.set_xticks(np.unique(rows["window_center"]))
        ax.set_xlabel(r"Measurement-window center  $r_c/\delta$")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=2, frameon=False,
               title=rf"Window width ${width:g}\delta$  ·  $N_z={order}$, $\Delta r/\delta={step:g}$")
    target = folder / "step3_type_i_modal_windows.png"
    fig.savefig(target, dpi=450, facecolor="white")
    plt.close(fig)
    print(f"Wrote {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "global_check"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    plot(parser.parse_args().folder)
