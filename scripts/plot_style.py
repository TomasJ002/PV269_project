import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

# Slide size; the smallest text stays at 18 pt.
SLIDE = (13.33, 7.5)

CHROMS = [*map(str, range(1, 23)), "X"]
ARM_ORDER = [f"chr{c}{a}" for c in CHROMS for a in "pq"]

CLASS_COLORS = {
    "conserved": "#3B75AF",
    "variable": "#E1812C",
    "rare": "#9A9A9A",
}

# Number of common alleles at a locus: 1, 2, 3 or more.
ALLELE_COLORS = {1: "#3B75AF", 2: "#E1812C", 3: "#7A4EAB"}

G4_YES = "#3B75AF"
G4_NO = "#C8C8C8"


def apply():
    plt.rcParams.update({
        "font.size": 24,
        "axes.labelsize": 24,
        "axes.titlesize": 24,
        "axes.titlelocation": "left",
        "figure.titlesize": 24,
        "xtick.labelsize": 18,
        "ytick.labelsize": 18,
        "legend.fontsize": 20,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    })
