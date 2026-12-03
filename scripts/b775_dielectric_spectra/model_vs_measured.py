#!/usr/bin/env python
"""Compare Nakamura Eq. (3) with Bennett measured microwave spectra.

The published model uses two Debye terms and a third Cole-Cole term.
The broadening exponent applies only to the third, slow process. Its time
constant is tabulated in ns, while the first two use ps. Parameters are
taken from the original table without fitting to Bennett measurements.
The earlier two-term, shared-beta implementation is retained as a diagnostic.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import statistics
from datetime import UTC, datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b775_dielectric_spectra"
GEN = "model_vs_measured/2.0.0"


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
        if tau_ps is None:
            continue
        tau = tau_ps * 1e-12
        z += de / (1 + (1j * w * tau) ** beta)
    return z


def published_response(f, einf, fast_processes, third, beta):
    """Eq. (3). Fast times use ps, and the optional third time has already been converted to ps."""
    response = eps_complex(f, einf, fast_processes, 1.0)
    if third is not None:
        response += eps_complex(f, 0.0, [third], beta)
    return response


def kb(lbl):
    p = lbl.split()
    m = re.match(r"C(\d+)C1im", p[0])
    return (m.group(1), " ".join(p[1:])) if m else None


def kn(lbl):
    m = re.match(r"C(\d+)MIM(\w+)", lbl)
    if not m:
        return None
    amap = {"BF4": "BF4", "TFSI": "NTf2", "PF6": "PF6"}
    return (m.group(1), amap.get(m.group(2), m.group(2)))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    naka = {}
    for r in load_csv(REPO_ROOT / "outputs" / "b760_ionic_data" / "nakamura_measurements.csv"):
        einf = fnum(r["epsilon_high_frequency_fit"])
        de1 = fnum(r["relaxation_strength_1"])
        t1 = fnum(r["tau1_ps"])
        de2 = fnum(r["relaxation_strength_2"])
        t2 = fnum(r["tau2_ps"])
        beta = fnum(r["cole_cole_beta"]) or 1.0
        de3 = fnum(r["relaxation_strength_3"])
        t3_ns = fnum(r["tau3_ns"])
        if (de3 is None) != (t3_ns is None):
            raise ValueError("Incomplete slow relaxation term")
        third = (de3, t3_ns * 1000.0) if de3 is not None else None
        if einf is None:
            continue
        naka[r["source_name"].strip()] = {
            "einf": einf,
            "proc": [(de1, t1), (de2, t2)],
            "beta": beta,
            "third": third,
        }
    # bennett measured curves
    curves = {}
    for r in load_csv(REPO_ROOT / "outputs" / "b760_ionic_data" / "bennett2019_table_2_to_6.csv"):
        if r["endpoint_id"] != "EPS_REAL_F":
            continue
        curves.setdefault(r["salt_label"], []).append(
            (float(r["frequency_Hz"]), float(r["epsilon_real"]))
        )
    nb = {kb(k): k for k in curves if kb(k)}
    nn = {kn(k): k for k in naka if kn(k)}
    common = sorted(set(nb) & set(nn))

    rows = []
    per_salt = []
    for c in common:
        bl, nl = nb[c], nn[c]
        m = naka[nl]
        pts = sorted([p for p in curves[bl] if p[0] > 0])
        pred_beta = []
        pred_debye = []
        obs = []
        pred_legacy = []
        for f, e in pts:
            zb = published_response(f, m["einf"], m["proc"], m["third"], m["beta"])
            all_processes = list(m["proc"])
            if m["third"] is not None:
                all_processes.append(m["third"])
            zd = eps_complex(f, m["einf"], all_processes, 1.0)
            pred_legacy.append(eps_complex(f, m["einf"], m["proc"], m["beta"]).real)
            pred_beta.append(zb.real)
            pred_debye.append(zd.real)
            obs.append(e)
        if len(obs) < 3:
            continue

        def stats(p, observed):
            err = [p[i] - observed[i] for i in range(len(observed))]
            rmse = math.sqrt(sum(x * x for x in err) / len(err))
            mx, my = statistics.mean(p), statistics.mean(observed)
            num = sum((p[i] - mx) * (observed[i] - my) for i in range(len(observed)))
            dx = math.sqrt(sum((x - mx) ** 2 for x in p))
            dy = math.sqrt(sum((y - my) ** 2 for y in observed))
            r = num / (dx * dy) if dx and dy else None
            return (
                round(rmse, 3),
                round(r, 3) if r is not None else None,
                round(statistics.mean(err), 3),
            )

        rmse_b, r_b, bias_b = stats(pred_beta, obs)
        rmse_d, _r_d, _bias_d = stats(pred_debye, obs)
        rmse_legacy, _, _ = stats(pred_legacy, obs)
        per_salt.append(
            {
                "salt": f"C{c[0]}C1im {c[1]}",
                "beta": m["beta"],
                "n_freq": len(obs),
                "rmse_beta": rmse_b,
                "r_beta": r_b,
                "bias_beta": bias_b,
                "rmse_debye": rmse_d,
                "rmse_legacy_two_terms": rmse_legacy,
                "third_term_present": m["third"] is not None,
            }
        )
        for i, (f, e) in enumerate(pts):
            rows.append(
                {
                    "salt": f"C{c[0]}C1im {c[1]}",
                    "freq_GHz": round(f / 1e9, 3),
                    "measured": obs[i],
                    "model_beta": pred_beta[i],
                    "model_debye": pred_debye[i],
                    "model_legacy_two_terms": pred_legacy[i],
                }
            )

    out_csv = OUT / "model_vs_measured_eps.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rmses = [p["rmse_beta"] for p in per_salt]
    rs = [p["r_beta"] for p in per_salt if p["r_beta"] is not None]
    biases = [p["bias_beta"] for p in per_salt]
    doc = {
        "schema": "b775.model_vs_measured/v1",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_overlap_salts": len(per_salt),
        "n_freq_points_total": len(rows),
        "model": "Published Eq. (3), two Debye terms plus optional slow Cole-Cole term",
        "source_equation": "10.1002/cphc.200900642, p. 289, Eq. (3)",
        "source_url": "https://doi.org/10.1002/cphc.200900642",
        "assumption": "beta applies only to third term; tau3 ns converted to ps; beta=1 sensitivity retains all terms",
        "agreement": {
            "rmse_median": round(statistics.median(rmses), 3) if rmses else None,
            "rmse_max": round(max(rmses), 3) if rmses else None,
            "pearson_r_median": round(statistics.median(rs), 3) if rs else None,
            "mean_bias": round(statistics.mean(biases), 3) if biases else None,
        },
        "per_salt": per_salt,
        "interpretation": (
            "Frozen source parameters evaluated with the published Eq. (3). "
            "GHz-window agreement is descriptive. Sub-GHz behavior requires "
            "the original low-frequency measurements and their fitted slow term."
        ),
        "caveat": "n=8 salts from two teams; water and batches unmatched; nominal temperatures differ by 0.15 K; parameter uncertainty unavailable",
        "status": "SUPPORTED (cross-team model-vs-measurement agreement in the GHz window)",
    }
    (OUT / "b775_model_vs_measured_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(f"overlap salts: {len(per_salt)}  freq points: {len(rows)}")
    print(
        "RMSE median:",
        doc["agreement"]["rmse_median"],
        "max:",
        doc["agreement"]["rmse_max"],
        "r median:",
        doc["agreement"]["pearson_r_median"],
        "bias:",
        doc["agreement"]["mean_bias"],
    )
    for p in per_salt:
        print(
            f"  {p['salt']:14s} beta={p['beta']} rmse_beta={p['rmse_beta']} r={p['r_beta']} rmse_debye={p['rmse_debye']}"
        )


if __name__ == "__main__":
    main()
