"""Plot fixed-parameter real spectra and reconstructed relaxation loss for a TFSI series."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b775_dielectric_spectra"


def read_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    measured = read_csv(BASE / "model_vs_measured_eps.csv")
    losses = read_csv(BASE / "synthesized_loss_spectra.csv")
    colors = ["#2166ac", "#329a80", "#df8f2d", "#9c4b7e"]
    figure, axes = plt.subplots(1, 2, figsize=(11, 4.7), constrained_layout=True)
    for chain, color in zip([2, 4, 6, 8], colors, strict=True):
        points = [r for r in measured if r["salt"] == f"C{chain}C1im NTf2"]
        points.sort(key=lambda r: float(r["freq_GHz"]))
        axes[0].plot([float(r["freq_GHz"]) for r in points],
                     [float(r["model_beta"]) for r in points], color=color, linewidth=1.8)
        axes[0].scatter([float(r["freq_GHz"]) for r in points],
                        [float(r["measured"]) for r in points], facecolors="none",
                        edgecolors=color, s=22)
        spectral = [r for r in losses if r["salt"] == f"C{chain}MIMTFSI"
                    and float(r["freq_Hz"]) <= 2e10]
        axes[1].plot([float(r["freq_Hz"]) / 1e9 for r in spectral],
                     [float(r["eps_imag"]) for r in spectral], color=color,
                     linewidth=1.8, label=f"C{chain}")
    axes[0].set(xlabel="Frequency (GHz)", ylabel="Real permittivity, ε′",
                title="Independent microwave comparison")
    axes[1].set(xlabel="Frequency (GHz)", ylabel="Relaxational loss, ε″",
                title="Published-model reconstruction", xscale="log", xlim=(1e-3, 20))
    axes[1].axvspan(1, 18, color="#d9dfe8", alpha=0.5, zorder=0)
    axes[0].legend(handles=[
        Line2D([0], [0], color="#444444", label="Nakamura Eq. (3)"),
        Line2D([0], [0], color="#444444", marker="o", markerfacecolor="none",
               linestyle="none", label="Bennett measurements")], frameon=False, fontsize=9)
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles + [Patch(facecolor="#d9dfe8")],
                   labels + ["1–18 GHz comparison window"], frameon=False,
                   title="[CnMIM][TFSI]", fontsize=9)
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.18)
    figure.suptitle("Ionic-liquid spectra with the source equation restored", fontsize=13)
    figure.supxlabel("Model parameters at 298.15 K; microwave measurements at nominal 298 K",
                     fontsize=9)
    figure.savefig(BASE / "equation3_spectral_validation.png", dpi=180)
    plt.close(figure)


if __name__ == "__main__":
    main()
