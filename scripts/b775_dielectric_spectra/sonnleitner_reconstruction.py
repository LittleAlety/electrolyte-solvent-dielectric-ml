"""Reconstruct conductivity-corrected DR fits from Sonnleitner Tables 3.4–3.5."""

import csv
from math import exp, pi, sqrt
from pathlib import Path

from scipy.special import dawsn

ROOT = Path(__file__).resolve().parents[2]
PARAMETERS = ROOT / "outputs/b771_independent_data/sonnleitner_table34_35_parameters_wide.csv"
OUTPUT = ROOT / "outputs/b775_dielectric_spectra/sonnleitner_reconstructed.csv"
DHO2_THZ = {"EAN": 7.9, "d3-EAN": 7.7, "PAN": 9.0}


def gaussian(frequency, center, width):
    """Normalized Appendix A.14 expressed in the epsilon' - i epsilon'' convention."""
    scale = sqrt(2) * width
    plus, minus = (frequency + center) / scale, (frequency - center) / scale
    real = 2 / sqrt(pi) * (dawsn(plus) - dawsn(minus))
    loss = exp(-minus**2) - exp(-plus**2)
    return complex(real, -loss) / (4 / sqrt(pi) * dawsn(center / scale))


def permittivity(row, frequency):
    """Frequency in THz, tau in ps, gamma_lib in reciprocal ps."""
    tau = float(row["tau_alpha_ps"])
    beta = float(row["beta_CD"])
    z = 1 + 2j * pi * frequency * tau
    inertial_shift = 5 * tau
    cd = (z**-beta - (z + inertial_shift)**-beta) / (1 - (1 + inertial_shift)**-beta)
    response = float(row["epsilon_infinity"]) + float(row["S_alpha"]) * cd
    for mode, center in [("DHO1", float(row["nu0_DHO1_THz"])), ("DHO2", DHO2_THZ[row["source_name"]])]:
        damping = float(row[f"gamma_{mode}_THz"])
        response += float(row[f"S_{mode}"]) * center**2 / (
            center**2 - frequency**2 + 1j * frequency * damping
        )
    for mode in ("G1", "G2", "G3"):
        response += float(row[f"S_{mode}"]) * gaussian(
            frequency, float(row[f"nu0_{mode}_THz"]), float(row[f"gamma_{mode}_THz"])
        )
    return response


def main():
    with PARAMETERS.open() as source, OUTPUT.open("w", newline="") as target:
        writer = csv.writer(target, lineterminator="\n")
        writer.writerow(["source_name", "T_K", "cohort", "experimental_source_cluster",
                         "frequency_THz", "model_epsilon_prime", "model_loss"])
        for row in csv.DictReader(source):
            for frequency in [0.0] + [10 ** (i / 10) for i in range(-40, 11)]:
                response = permittivity(row, frequency)
                writer.writerow([row["source_name"], row["T_K"], row["cohort"],
                                 row["experimental_source_cluster"], f"{frequency:.10g}",
                                 f"{response.real:.10g}", f"{-response.imag:.10g}"])


if __name__ == "__main__":
    main()
