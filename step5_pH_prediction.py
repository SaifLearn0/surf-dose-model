# Fig. 6: measured and predicted day-1 pH vs dose (charge balance, Eq. S1)
# Data: measured day-1 pH (Table S1); predicted pH from
# step4_titration_v2.run_series (baseline: PO4 23.9 mM, TIC 20 mM,
# ideal solution).
# Output: 600 dpi TIFF and PNG at Elsevier double-column width (190 mm).

import glob
import subprocess

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.ticker import AutoMinorLocator


# ---------- Font: real Arial (OriginPro default); never DejaVu Sans ----------
# Order: (1) installed Arial; (2) Arial files beside this script;
# (3) Microsoft core fonts in Colab; (4) Liberation Sans as last fallback.
def _names():
    return {font.name for font in font_manager.fontManager.ttflist}


def _add(pattern):
    for filename in glob.glob(pattern):
        try:
            font_manager.fontManager.addfont(filename)
        except Exception:
            pass


def set_font():
    if "Arial" in _names():
        return "Arial"

    _add("arial*.ttf")
    _add("Arial*.ttf")
    if "Arial" in _names():
        return "Arial"

    subprocess.run(
        "echo ttf-mscorefonts-installer "
        "msttcorefonts/accepted-mscorefonts-eula select true "
        "| debconf-set-selections; "
        "apt-get -qq install -y ttf-mscorefonts-installer",
        shell=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    _add("/usr/share/fonts/truetype/msttcorefonts/[Aa]rial*.ttf")
    if "Arial" in _names():
        return "Arial"

    if "Liberation Sans" not in _names():
        subprocess.run(
            "apt-get -qq install -y fonts-liberation",
            shell=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    _add("/usr/share/fonts/truetype/liberation/LiberationSans*.ttf")
    if "Liberation Sans" in _names():
        print(
            "WARNING: Arial not found, using Liberation Sans (Arial metrics). "
            "Upload arial.ttf and arialbd.ttf for true Arial."
        )
        return "Liberation Sans"

    raise RuntimeError(
        "Neither Arial nor Liberation Sans is available; refusing to use DejaVu Sans."
    )


FONT = set_font()
print("Figure font:", FONT, "->", font_manager.findfont(FONT, fallback_to_default=False))

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": [FONT],
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT,
        "mathtext.it": FONT + ":italic",
        "mathtext.bf": FONT + ":bold",
        "mathtext.default": "regular",
        "font.size": 9,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
        # Origin-style open frame: left and bottom axes only.
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.top": False,
        "ytick.right": False,
        "xtick.major.size": 4,
        "ytick.major.size": 4,
        "xtick.minor.size": 2,
        "ytick.minor.size": 2,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.minor.width": 0.6,
        "ytick.minor.width": 0.6,
        "xtick.major.pad": 2.5,
        "ytick.major.pad": 2.5,
        # Frameless legend, matching the revised reference figure.
        "legend.frameon": False,
        "legend.handletextpad": 0.3,
        "legend.columnspacing": 1.0,
        "savefig.dpi": 600,
    }
)


# ---------- Colours (fixed per acid, from the base-paper palette) ----------
C_CIT, C_VIN = "#E8743B", "#3DAA70"


# ---------- Original numeric data (unchanged) ----------
# dose (% v/v), measured day-1 pH, predicted day-1 pH
# (control: SID calibrated to measured pH)
VIN = dict(
    dose=[0, 5, 10, 15, 20],
    meas=[6.540, 4.450, 4.100, 3.850, 3.740],
    sd=[0.07, 0.02, 0.02, 0.02, 0.01],  # Table S1, day 1
    pred=[6.540, 4.641, 4.215, 4.007, 3.869],
)
CIT = dict(
    dose=[0, 1.25, 2.5, 3.75, 5.0],
    meas=[6.456, 4.679, 3.714, 3.640, 3.181],
    sd=[0.01, 0.01, 0.02, 0.01, 0.03],  # Table S1, day 1
    pred=[6.456, 4.291, 3.368, 3.082, 2.923],
)

for name, data in (("Vinegar", VIN), ("Citric acid", CIT)):
    difference = np.array(data["pred"][1:]) - np.array(data["meas"][1:])
    print(
        f"{name:12s} offsets {difference.min():+.2f} to {difference.max():+.2f}   "
        f"RMSE {np.sqrt(np.mean(difference**2)):.2f}"
    )


# ---------- Figure ----------
MM = 1 / 25.4
fig, axes = plt.subplots(1, 2, figsize=(190 * MM, 72 * MM))

panels = (
    (axes[0], VIN, C_VIN, "(a)", "Vinegar dose (% v/v)"),
    (axes[1], CIT, C_CIT, "(b)", "Citric acid dose (% v/v)"),
)

for ax, data, colour, panel_label, x_label in panels:
    # SD is retained and drawn on every measured point. Because the SD values
    # are small relative to the marker diameter, much of each error-bar stem is
    # naturally hidden by the filled marker; the caps remain at the true SD.
    measured = ax.errorbar(
        data["dose"],
        data["meas"],
        yerr=data["sd"],
        fmt="-o",
        color=colour,
        lw=1.0,
        ms=5.5,
        mfc=colour,
        mec=colour,
        elinewidth=0.7,
        capsize=2,
        capthick=0.7,
        label="Measured",
        zorder=3,
    )
    predicted, = ax.plot(
        data["dose"],
        data["pred"],
        "--s",
        color=colour,
        lw=1.0,
        ms=5.5,
        mfc="white",
        mec=colour,
        mew=1.0,
        dashes=(4, 2),
        markevery=slice(1, None),
        label="Predicted",
        zorder=2,
    )

    xmax = data["dose"][-1]
    ax.set_xlim(-0.04 * xmax, 1.04 * xmax)
    ax.set_xticks(data["dose"])
    ax.set_ylim(2.0, 7.0)
    ax.set_yticks(np.arange(2, 7.01, 1))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_xlabel(x_label)
    ax.set_ylabel("Day-1 pH")
    # Use only the measured line and marker in the legend.
    ax.legend(
        [measured.lines[0], predicted],
        [measured.get_label(), predicted.get_label()],
        loc="lower center",
        ncol=2,
        bbox_to_anchor=(0.5, 1.0),
        handlelength=2.4,
        frameon=False,
    )
    ax.text(
        -0.17,
        1.05,
        panel_label,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        ha="left",
        va="bottom",
    )

# Use compact decimal labels for the exact tested citric-acid doses.
axes[1].set_xticklabels(["0", "1.25", "2.5", "3.75", "5"])

fig.tight_layout()
fig.subplots_adjust(top=0.84, wspace=0.32)

out = "Fig6_dose_pH"
fig.savefig(out + ".tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(out + ".png", dpi=600)
print("Saved:", out + ".tif / " + out + ".png  (600 dpi, font: " + FONT + ")")

# In Google Colab, uncomment to download:
# from google.colab import files
# files.download(out + ".tif")
# files.download(out + ".png")

plt.show()
