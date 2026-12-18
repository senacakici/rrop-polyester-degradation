"""Stage 6: all figures of the report, from the result tables. Run after the analysis scripts (see README).

    python make_figures.py

Writes figures/fig1_hydrolysis.png, fig2_biodegradation.png, fig3_structure_effects.png, fig4_uncertainty.png,
fig_summary.png and figures/validation/figS1_fit_diagnostics.png, figS2_digitisation_check.png,
figS3_nmr_windows.png. Takes a few seconds.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from degkin import figures as F  # noqa: E402

MAIN = {
    "fig1_hydrolysis.png": F.fig_hydrolysis,
    "fig2_biodegradation.png": F.fig_biodegradation,
    "fig3_structure_effects.png": F.fig_structure_effects,
    "fig4_uncertainty.png": F.fig_uncertainty,
    "fig_summary.png": F.fig_summary,
}
VALIDATION = {
    "figS1_fit_diagnostics.png": F.fig_fit_diagnostics,
    "figS2_digitisation_check.png": F.fig_digitisation_check,
    "figS3_nmr_windows.png": F.fig_nmr_spectra,
}


def main(close=True):
    plt.rcParams.update(F.STYLE)
    out = ROOT / "figures"
    (out / "validation").mkdir(parents=True, exist_ok=True)
    figs = {}
    for folder, table in ((out, MAIN), (out / "validation", VALIDATION)):
        for name, make in table.items():
            fig = make(ROOT)
            fig.savefig(folder / name)
            figs[str((folder / name).relative_to(ROOT))] = fig
            if close:
                plt.close(fig)
    return figs


if __name__ == "__main__":
    for k in main():
        print("wrote", k)
