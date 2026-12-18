"""Descriptive single-process fits, never a cross-salt prediction experiment.

Use ordinary frequency in Hz and relaxation time in seconds. Complex response
uses epsilon*=epsilon'-i*epsilon''. The Cole-Cole parameter q is 1-alpha;
Cole-Davidson beta is a different exponent. Published multicomponent CDi fits
are deliberately not relabelled as this standard single-process model.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import least_squares, nnls

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SOURCE = "outputs/b760_ionic_data/bennett2019_table_2_to_6.csv"
SOURCE_SHA = "c3d5951f196eef4d70806742ef45dc3a0e86532a32c608c721fe5442d8f2ad4b"
OUT = ROOT / "outputs/b775_dielectric_spectra/standard_family_baselines_20261215_v1"
FAMILIES = ("Debye", "Cole-Cole", "Cole-Davidson")
PROTOCOL = {
    "schema": "b775.standard_family_descriptive/20261215-v1",
    "status": "LOCAL_PENDING_INDEPENDENT_REVIEW",
    "estimand": "in-sample finite-frequency real-part reconstruction; not generalization",
    "source": SOURCE,
    "source_sha256": SOURCE_SHA,
    "selection": "all EPS_REAL_F records; no exclusions by response or residual",
    "group_columns": ["doi", "table_number", "salt_label", "temperature_K_table", "sample_type"],
    "families": list(FAMILIES),
    "equations": {
        "Debye": "epsilon_inf + strength/(1+i*2*pi*f_Hz*tau_s)",
        "Cole-Cole": "epsilon_inf + strength/(1+(i*2*pi*f_Hz*tau_s)^q)",
        "Cole-Davidson": "epsilon_inf + strength*(1+i*2*pi*f_Hz*tau_s)^(-beta)",
    },
    "bounds": {"epsilon_inf": "[0,max_observed_real]", "strength": "[0,100*max_observed_real]",
               "log10_tau_s": [-14.0, -5.0], "q_or_beta": [0.05, 1.0]},
    "initial_tau_s": [1e-12, 1e-11, 1e-10, 1e-9, 1e-8],
    "initial_shape": [0.3, 0.7, 1.0],
    "initial_amplitudes": "nonnegative linear least squares at each initial tau/shape, then clipped",
    "optimizer": {"method": "trf", "max_nfev": 1000, "ftol": 1e-10, "xtol": 1e-10, "gtol": 1e-10},
    "parameter_count": {"Debye": 3, "Cole-Cole": 4, "Cole-Davidson": 4},
    "objective": "unweighted SSE of real part; measurement uncertainties unavailable",
    "tie_rule": "lowest SSE, then earliest fixed initial-condition index",
    "bound_warning_fraction": 0.001,
    "weak_jacobian_condition_threshold": 1e8,
    "endpoint_policy": "exclude EPS_POLY_EXTRAP_0; no new EPS_RELAX_0 labels or endpoint extrapolation output",
    "split_policy": "no train/test split; complete curve is an indivisible descriptive unit",
    "scope_limits": ["single published source; no source/team transfer inference",
                     "real part only; no physical parameter identification claim",
                     "numerical bounds are not physical priors or confidence intervals",
                     "AICc is descriptive with unknown error covariance, not a significance test",
                     "not the published CDi+DHO+Gaussian model; no fitted values enter ML predictors"],
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def kernel(family, frequency_hz, tau_s, shape=1.0):
    """Normalized causal standard relaxation; negative frequencies allowed."""
    f = np.asarray(frequency_hz, dtype=float)
    if not np.isfinite(f).all() or not math.isfinite(tau_s) or tau_s <= 0:
        raise ValueError("Finite frequency and positive finite tau required")
    if not math.isfinite(shape) or not 0 < shape <= 1:
        raise ValueError("Shape must be in (0,1]")
    z = 1j * (2 * math.pi) * f * tau_s
    if family == "Debye":
        return 1 / (1 + z)
    if family == "Cole-Cole":
        return 1 / (1 + z**shape)
    if family == "Cole-Davidson":
        return (1 + z)**(-shape)
    raise ValueError(f"Unknown family: {family}")


def load_curves(root=ROOT):
    path = root / SOURCE
    if sha(path) != SOURCE_SHA:
        raise ValueError("Source hash changed")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    groups = defaultdict(list)
    excluded = Counter()
    for index, row in enumerate(rows, 1):
        if row["endpoint_id"] != "EPS_REAL_F":
            excluded[row["endpoint_id"]] += 1
            continue
        f, y = float(row["frequency_Hz"]), float(row["epsilon_real"])
        if not (math.isfinite(f) and f > 0 and math.isfinite(y) and y > 0):
            raise ValueError("Invalid measured finite-frequency record")
        key = tuple(row[col] for col in PROTOCOL["group_columns"])
        groups[key].append((f, y, index, row))
    if len(groups) != 64 or sum(map(len, groups.values())) != 1152:
        raise ValueError("Frozen source cohort changed")
    for records in groups.values():
        records.sort(key=lambda r: r[0])
        if [r[0] for r in records] != [1e9 * i for i in range(1, 19)]:
            raise ValueError("Frequency grid changed or duplicate frequency")
    if dict(excluded) != {"EPS_POLY_EXTRAP_0": 64}:
        raise ValueError("Excluded endpoint inventory changed")
    return groups, dict(excluded)


def predict(family, frequency, parameters):
    shape = 1.0 if family == "Debye" else parameters[3]
    return parameters[0] + parameters[1] * kernel(family, frequency, 10**parameters[2], shape).real


def fit_curve(family, frequency, observed):
    """Fit every fixed start; retain only a converged solution, report all starts."""
    scale = float(np.max(observed))
    lo = np.array([0.0, 0.0, -14.0] + ([] if family == "Debye" else [0.05]))
    hi = np.array([scale, 100 * scale, -5.0] + ([] if family == "Debye" else [1.0]))
    shapes = [1.0] if family == "Debye" else PROTOCOL["initial_shape"]
    attempts = []
    best = None
    for tau in PROTOCOL["initial_tau_s"]:
        for shape in shapes:
            design = np.column_stack([np.ones_like(frequency), kernel(family, frequency, tau, shape).real])
            amplitudes, _ = nnls(design, observed)
            initial = np.array([*amplitudes, math.log10(tau)] + ([] if family == "Debye" else [shape]))
            initial = np.clip(initial, lo + 1e-10, hi - 1e-10)
            result = least_squares(lambda p: (predict(family, frequency, p) - observed) / scale,
                                   initial, bounds=(lo, hi), x_scale="jac", **PROTOCOL["optimizer"])
            error = predict(family, frequency, result.x) - observed
            sse = float(error @ error)
            attempts.append({"index": len(attempts), "initial_tau_s": tau, "initial_shape": shape,
                             "success": bool(result.success), "status": int(result.status),
                             "nfev": int(result.nfev), "sse": sse})
            if result.success and (best is None or sse < best[0]):
                best = (sse, result, len(attempts) - 1)
    if best is None:
        return {"status": "NO_CONVERGED_START", "attempts": attempts}, None
    sse, result, chosen = best
    prediction = predict(family, frequency, result.x)
    singular = np.linalg.svd(result.jac, compute_uv=False)
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else None
    near = np.minimum((result.x - lo) / (hi - lo), (hi - result.x) / (hi - lo))
    names = ["epsilon_inf", "strength", "log10_tau_s"] + ([] if family == "Debye" else ["q" if family == "Cole-Cole" else "beta"])
    n, k = len(observed), len(result.x)
    aicc = n * math.log(max(sse / n, np.finfo(float).tiny)) + 2*k + 2*k*(k+1)/(n-k-1)
    return {"status": "CONVERGED_NUMERICAL_FIT", "parameters": dict(zip(names, map(float, result.x))),
            "tau_s": float(10**result.x[2]), "sse": sse, "rmse": float(np.sqrt(sse/n)),
            "mae": float(np.mean(np.abs(prediction-observed))), "aicc_descriptive": aicc,
            "n": n, "k": k, "chosen_start": chosen, "attempts": attempts,
            "near_numerical_bounds": [name for name, value in zip(names, near) if value <= PROTOCOL["bound_warning_fraction"]],
            "jacobian_condition": condition,
            "weak_jacobian": condition is None or condition > PROTOCOL["weak_jacobian_condition_threshold"],
            "physical_identification_claim": False}, prediction


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run(output: Path, root=ROOT):
    groups, excluded = load_curves(root)
    output.mkdir(parents=True, exist_ok=False)
    # Commit the settings to disk before calculating or inspecting any fit error.
    write_json(output / "PROTOCOL.json", PROTOCOL)
    fits, points = [], []
    for number, (key, records) in enumerate(sorted(groups.items()), 1):
        identity = dict(zip(PROTOCOL["group_columns"], key))
        identity["curve_id"] = f"BENNETT_{number:03d}"
        frequency = np.array([r[0] for r in records])
        observed = np.array([r[1] for r in records])
        for family in FAMILIES:
            fit, prediction = fit_curve(family, frequency, observed)
            fits.append({**identity, "family": family, **fit})
            for index, (f, y, source_index, _) in enumerate(records):
                points.append({**identity, "family": family, "source_csv_record_number": source_index,
                               "frequency_Hz": f, "observed_epsilon_real": y,
                               "fitted_epsilon_real": None if prediction is None else float(prediction[index]),
                               "endpoint_id": "EPS_REAL_F", "role": "IN_SAMPLE_RECONSTRUCTION"})
        print(f"completed {number}/64 whole curves", flush=True)
    write_json(output / "FITS.json", fits)
    with (output / "RECONSTRUCTIONS.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(points[0]))
        writer.writeheader()
        writer.writerows(points)
    panels = {}
    for panel in ("all_source_curves", "nominal_neat_only", "reported_non_neat_only"):
        panels[panel] = {}
        for family in FAMILIES:
            selected = [r for r in fits if r["family"] == family and
                        (panel == "all_source_curves" or
                         ((r["sample_type"] == "nominal_neat_ionic_liquid") == (panel == "nominal_neat_only")))]
            good = [r for r in selected if r["status"] == "CONVERGED_NUMERICAL_FIT"]
            panels[panel][family] = {"curves": len(selected), "converged": len(good),
                                    "median_rmse": float(np.median([r["rmse"] for r in good])) if good else None,
                                    "near_bound_curves": sum(bool(r["near_numerical_bounds"]) for r in good),
                                    "weak_jacobian_curves": sum(r["weak_jacobian"] for r in good)}
    write_json(output / "SUMMARY.json", {"status": PROTOCOL["status"], "source_rows": 1216,
               "measured_points": 1152, "curve_units": 64, "excluded": excluded,
               "fit_records": len(fits), "reconstruction_rows": len(points), "panels": panels,
               "no_static_label_created": True, "no_train_test_or_transfer_claim": True,
               "uncertainty": "not estimated; no known point covariance or per-point uncertainty",
               "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
               "source_sha256": sha(root / SOURCE), "generator_sha256": sha(Path(__file__))})
    files = [p for p in output.iterdir() if p.is_file()]
    write_json(output / "ARTIFACT_SHA256.json", {p.name: sha(p) for p in sorted(files)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    run(parser.parse_args().output)
