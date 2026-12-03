#!/usr/bin/env python
"""Synthesize Nakamura Eq. (3) loss spectra from published fit parameters.

The first two processes are Debye terms. The optional slow third process
uses the tabulated Cole-Cole exponent and its ns time is converted to ps.
The generated spectra are model values with their source-window coverage recorded.
"""

from __future__ import annotations

import csv
import io
import json
import math
from datetime import UTC, datetime
from pathlib import Path

from model_vs_measured import published_response

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
GEN = "synth_loss_spectra/2.0.0"


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def fnum(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def eps_complex(f, einf, proc, beta):
    w = 2 * math.pi * f
    z = complex(einf, 0.0)
    for de, tau_ps in proc:
        if tau_ps is None or de is None:
            continue
        tau = tau_ps * 1e-12
        z += de / (1 + (1j * w * tau) ** beta)
    return z


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows_src = load_csv(REPO_ROOT / "outputs" / "b760_ionic_data" / "nakamura_measurements.csv")

    grid = [10 ** (6 + i * 0.05) for i in range(121)]  # 1e6 .. 1e12 Hz, log-spaced
    spectrum_rows = []
    per_salt = []
    for r in rows_src:
        name = r["source_name"].strip()
        einf = fnum(r["epsilon_high_frequency_fit"])
        de1, t1 = fnum(r["relaxation_strength_1"]), fnum(r["tau1_ps"])
        de2, t2 = fnum(r["relaxation_strength_2"]), fnum(r["tau2_ps"])
        beta = fnum(r["cole_cole_beta"]) or 1.0
        de3, t3_ns = fnum(r["relaxation_strength_3"]), fnum(r["tau3_ns"])
        if (de3 is None) != (t3_ns is None):
            raise ValueError("Incomplete third relaxation term")
        third = (de3, t3_ns * 1000.0) if de3 is not None else None
        if einf is None:
            continue
        proc = [(de1, t1), (de2, t2)]
        stat = einf + (de1 or 0) + (de2 or 0) + (de3 or 0)

        # find loss peaks (local maxima of eps'')
        freqs, epp, ep = [], [], []
        for f in grid:
            z = published_response(f, einf, proc, third, beta)
            freqs.append(f)
            ep.append(z.real)
            epp.append(-z.imag)
        peaks = []
        for i in range(1, len(epp) - 1):
            if epp[i] > epp[i - 1] and epp[i] >= epp[i + 1]:
                peaks.append((freqs[i], epp[i]))
        peaks_sorted = sorted(peaks, key=lambda p: -p[1])[:2]
        fpeak_HI = peaks_sorted[0][0] if peaks_sorted else None
        epp_max = peaks_sorted[0][1] if peaks_sorted else None
        for f, e1, e2 in zip(freqs, ep, epp):
            spectrum_rows.append(
                {
                    "salt": name,
                    "freq_Hz": f"{f:.3e}",
                    "eps_real": round(e1, 3),
                    "eps_imag": round(e2, 3),
                    "within_source_nominal_window": 1e6 <= f <= 2e10,
                }
            )
        per_salt.append(
            {
                "salt": name,
                "epsilon_inf": einf,
                "delta_eps_1": de1,
                "tau1_ps": t1,
                "delta_eps_2": de2,
                "tau2_ps": t2,
                "delta_eps_3": de3,
                "tau3_ns": t3_ns,
                "cole_cole_beta": beta,
                "source_static": float(r["value"]),
                "static_rounding_residual": stat - float(r["value"]),
                "static_from_model": round(stat, 2),
                "loss_peak_freq_Hz": f"{fpeak_HI:.3e}" if fpeak_HI else None,
                "loss_peak_eps_imag": round(epp_max, 3) if epp_max else None,
                "n_loss_peaks_found": len(peaks),
            }
        )

    with (OUT / "synthesized_loss_spectra.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["salt", "freq_Hz", "eps_real", "eps_imag", "within_source_nominal_window"],
        )
        w.writeheader()
        w.writerows(spectrum_rows)

    doc = {
        "schema": "b775.synth_loss/v1",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_salts": len(per_salt),
        "n_grid_points_per_salt": len(grid),
        "model": "Published Eq. (3), two Debye terms and optional slow Cole-Cole term",
        "source_equation": "10.1002/cphc.200900642, p. 289, Eq. (3)",
        "source_nominal_window_Hz": [1e6, 2e10],
        "grid_window_Hz": [1e6, 1e12],
        "outside_source_window": "Model extrapolation; per-row flag provided",
        "PROVENANCE_WARNING": (
            "eps''(f) here is MODEL-SYNTHESISED from the fitted "
            "parameters, NOT a measured loss spectrum. It states what "
            "the fit implies; it is not a new measurement and must not "
            "be reported as data."
        ),
        "per_salt": per_salt,
        "what_this_fixes": (
            "Bennett had no eps''; for the Nakamura 11 salts the loss peak "
            "and relaxation strengths ARE identifiable from the fit, so "
            "f_peak / Delta-eps / tau are reported here AS MODEL VALUES."
        ),
        "status": "MODEL_SYNTHESIS (not measurement)",
    }
    (OUT / "b775_loss_spectra_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(f"salts: {len(per_salt)}  spectrum points: {len(spectrum_rows)}")
    for p in per_salt[:6]:
        print(
            f"  {p['salt']:10s} static~{p['static_from_model']:>5} "
            f"loss_peak={p['loss_peak_freq_Hz']} eps''max={p['loss_peak_eps_imag']} peaks={p['n_loss_peaks_found']}"
        )


if __name__ == "__main__":
    main()
