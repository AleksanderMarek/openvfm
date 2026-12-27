"""Look of the overviews: one colour for one thing in every slide and in the video."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

INK, SOFT, GRID = "#191919", "#5c5c5c", "#e3e3e3"
MEASURED = INK
MODEL = {"hill": "#f47230", "yld": "#257de0"}  # Hill48, Yld2000-2D
FREE = "#d3302f"  # Yld2000-2D fitted to notched tests only
BIAXIAL, TENSION = "#6a4ce2", {0: "#257de0", 45: "#00a888", 90: "#b8860b"}  # bulge; dogbones
NAMES = {"hill": "Hill48", "yld": "Yld2000-2D"}
REGION, ROLLING = "#c2185b", "#0b8f5a"
ANGLE = {30: "#00a888", 45: "#6a4ce2", 60: "#b8860b"}  # pull to rolling direction

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Inter", "Noto Sans", "DejaVu Sans"], "font.size": 15,
    "axes.edgecolor": "#9a9a9a", "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 16, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.grid": True, "grid.color": GRID,
    "xtick.color": SOFT, "ytick.color": SOFT, "lines.linewidth": 2.4, "legend.frameon": False,
    "text.color": INK, "pdf.fonttype": 42, "axes.axisbelow": True, "axes.unicode_minus": False,
})


class Deck:
    """Slides of 13.33 by 7.5 inches: a title which states the finding, a figure, one line of text."""

    def __init__(self, folder: Path, footer: str) -> None:
        folder.mkdir(parents=True, exist_ok=True)
        self.folder, self.footer, self.count = folder, footer, 0
        self.pdf = PdfPages(folder / "slides.pdf")

    def slide(self, title: str, note: str = "", private: bool = False):
        self.count += 1
        fig = plt.figure(figsize=(13.333, 7.5))
        fig.text(0.045, 0.93, title, fontsize=22, weight="bold", va="center")
        fig.text(0.045, 0.085, note, fontsize=14.5, color=INK, va="center", linespacing=1.35)
        fig.text(0.955, 0.018, f"{self.footer}   {self.count}", fontsize=10, color=SOFT, ha="right")
        if private:
            fig.text(0.045, 0.018, "NOT PUBLIC: unpublished photographs", fontsize=11, color="#b3261e", weight="bold")
        return fig

    def add(self, fig) -> None:
        self.pdf.savefig(fig)
        fig.savefig(self.folder / f"slide_{self.count:02d}.png", dpi=100)
        plt.close(fig)

    def close(self) -> None:
        self.pdf.close()
