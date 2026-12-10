#!/usr/bin/env python3
"""
Unified Journal of Fluid Mechanics (JFM) plotting style, semantic color palette,
colormaps, and helper utilities for the 16-figure suite in notes/figs/.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

# Remove Matplotlib's default "\mathdefault" wrapper so STIX math renders crisply
_orig_log_call = ticker.LogFormatterSciNotation.__call__
ticker.LogFormatterSciNotation.__call__ = (
    lambda self, x, pos=None: _orig_log_call(self, x, pos).replace(r"\mathdefault", "")
)

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGS = ROOT / "notes" / "figs"
FIGS.mkdir(parents=True, exist_ok=True)
DELTA_UM = 500.0  # Reference rotor boundary-layer thickness delta = 0.5 mm = 500 um

# ---------------------------------------------------------------------------
# Unified JFM Semantic Color Palette (Colorblind-Safe, Restrained Academic Tone)
# ---------------------------------------------------------------------------
NAVY = "#1B4F72"       # Narrow gap (Re_h=1000), laminar baseline, direct smooth path
STEEL = "#4B79A1"      # Secondary cool curve (Re_h=1000 / W_f=45)
CRIMSON = "#A93226"    # Wide gap (Re_h=2000), primary scattering (n_f=-8), roughness patch
CORAL = "#CD6155"      # Secondary warm curve (Re_h=2000 / W_f=45)
TEAL = "#1F7A6E"       # Inertial-wave passband (n_f=-11), SA turbulent base flow, Re_h=3000
AMBER = "#B9770E"      # Triadic resonance (n_f=-10), mixing_length base flow, reflected ray
SLATE = "#4A5568"      # 1D local theory, plane-wave asymptotic bound, wall-slip component
VIOLET = "#5B4B8A"     # Adjoint sensitivity profile |u^\dagger|
SHADE = "#EAEEF2"      # Neutral cool-gray window / passband shading
SHADE_DARK = "#D8DFE6" # Subtle gray region for nonlinear bypass (h/delta > 0.1)
BORDER = "#1E293B"     # Axis spine and wall border dark slate
GRID_COL = "#E5E9F0"   # Subtle background grid
BOX_BG = "#F8FAFC"     # Minimal schematic box fill
BLACK = "#1A202C"      # High-contrast charcoal black


# ---------------------------------------------------------------------------
# Unified 2D Colormaps (Refined Navy -> Sky-Blue -> White -> Coral -> Crimson)
# ---------------------------------------------------------------------------
CMAP_WAVE = LinearSegmentedColormap.from_list(
    "jfm_navy_white_crimson",
    [
        (0.00, "#0D2F4F"),
        (0.20, "#2D6A9F"),
        (0.38, "#9AC7E4"),
        (0.50, "#FBFBFD"),
        (0.62, "#F4A481"),
        (0.80, "#C44536"),
        (1.00, "#751414"),
    ],
    N=512,
)

CMAP_AMP = CMAP_WAVE


def set_jfm_style():
    """Register clean CJK Regular font + STIX math and enforce unified JFM defaults."""
    for fp in (
        "/usr/share/fonts/truetype/arphic-gbsn00lp/gbsn00lp.ttf",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
    ):
        if Path(fp).exists():
            fm.fontManager.addfont(fp)

    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["AR PL SungtiL GB", "DejaVu Serif", "Droid Sans Fallback"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "STIXGeneral",
        "mathtext.it": "STIXGeneral:italic",
        "mathtext.cal": "STIXGeneral:italic",
        "mathtext.fallback": "stix",
        "axes.unicode_minus": False,
        "font.size": 9.4,
        "axes.titlesize": 9.6,
        "axes.titleweight": "normal",
        "axes.labelsize": 9.4,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "axes.linewidth": 0.8,
        "axes.edgecolor": BORDER,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.minor.width": 0.45,
        "ytick.minor.width": 0.45,
        "grid.color": GRID_COL,
        "grid.linewidth": 0.5,
        "grid.alpha": 0.85,
        "savefig.dpi": 320,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def style_axes(ax, grid=True):
    """Apply clean frame styling and optional subtle grid."""
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
        spine.set_color(BORDER)
    if grid:
        ax.grid(True, which="major", color=GRID_COL, lw=0.5, alpha=0.85)
    else:
        ax.grid(False)


def draw_cavity_walls(ax, r_min, r_max, z_max, has_roughness=True, r0=304.0, w0=12.0, normalized_z=True):
    """
    Draw minimalist rotor (bottom) and stator (top) solid wall strips.
    If has_roughness=True, mark the active micro-roughness patch on the rotor wall
    with a crisp 2.4 pt CRIMSON segment over [r0 - w0, r0 + w0] (no cartoon hills).
    """
    if normalized_z:
        y_bot, y_top = -0.048, 1.038
        z_top_wall = 1.0
    else:
        y_bot, y_top = -0.048 * z_max, 1.038 * z_max
        z_top_wall = z_max

    ax.add_patch(
        Rectangle((r_min, z_top_wall), r_max - r_min, y_top - z_top_wall,
                  facecolor="#E2E8F0", edgecolor=BORDER, lw=0.75, zorder=6)
    )
    ax.add_patch(
        Rectangle((r_min, y_bot), r_max - r_min, -y_bot,
                  facecolor="#E2E8F0", edgecolor=BORDER, lw=0.75, zorder=6)
    )
    ax.plot([r_min, r_max], [0.0, 0.0], color=BORDER, lw=0.85, zorder=7)
    ax.plot([r_min, r_max], [z_top_wall, z_top_wall], color=BORDER, lw=0.85, zorder=7)
    if has_roughness:
        ax.plot([r0 - w0, r0 + w0], [0.0, 0.0], color=CRIMSON, lw=2.6, solid_capstyle="butt", zorder=9)
    ax.set_ylim(y_bot, y_top)


def add_micron_axis(ax, show_label=True):
    """Add synchronized right-hand y-axis in microns using delta_ref = 500 um."""
    ax_um = ax.twinx()
    ax_um.set_yscale("log")
    lo, hi = ax.get_ylim()
    ax_um.set_ylim(lo * DELTA_UM, hi * DELTA_UM)
    ax_um.yaxis.set_major_locator(ticker.LogLocator(base=10.0, numticks=10))
    ax_um.yaxis.set_minor_locator(ticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12))
    ax_um.yaxis.set_minor_formatter(ticker.NullFormatter())
    ax_um.tick_params(direction="in", width=0.65)
    for sp in ax_um.spines.values():
        sp.set_linewidth(0.8)
        sp.set_color(BORDER)
    if show_label:
        ax_um.set_ylabel(r"对应微米高度 $h_{\mathrm{phys}}\ (\mu\mathrm{m})$ ($\delta=0.5\,\mathrm{mm}$)")
    else:
        ax_um.set_yticklabels([])
    return ax_um


def read_dict_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_struct_csv(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def cplx_col(arr, prefix):
    return arr[prefix + "_re"] + 1j * arr[prefix + "_im"]


def load_fast_2d(path):
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    ur = np.unique(data[:, 0])
    uz = np.unique(data[:, 1])
    nr, nz = len(ur), len(uz)
    cols = [data[:, c].reshape(nr, nz).T for c in range(2, data.shape[1])]
    return ur, uz, cols


def sci_tex(val, digits=2):
    if val == 0:
        return "0"
    exp = int(np.floor(np.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return fr"{mant:.{digits}f}\times 10^{{{exp}}}"
