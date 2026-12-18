#!/usr/bin/env python
"""DESIGN-01: runnable inverse_design CLI.

Given two solvents (names or SMILES), a target permittivity (range), temperature and
an allowed composition range, recommend a composition and report predicted properties,
uncertainty, applicability domain and required experiments.

Modes
  --endpoint-source craft|m0|experimental
      craft        : CRAFT-epsilon endpoint prediction (298.15 K, xTB conformer ensemble)
      m0           : RDKit-ridge M0 endpoint prediction (n=79 training)
      experimental : user supplies measured endpoints via --eps1/--eps2

  Mixing rules: mole_linear, lichtenecker, looyenga (default: both, plus report).
  --calib-points "x:eps,x:eps" : optional mixture measurements to calibrate a
      Redlich-Kister excess term (k=1 for 1 point, k=2 for 3 points).

Output: JSON to stdout or --out file with recommendation, predicted epsilon,
interval, applicability domain, required experiments, risk flags.

Example:
  python scripts/design01/inverse_design.py --s1 DMSO --s2 EEE --target 20 \
      --xmin 0.1 --xmax 0.9 --endpoint-source craft
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"

# name -> InChIKey/SMILES quick lookup from the local v04 dataset + COMBAT
def load_known():
    import pandas as pd
    known = {}
    try:
        v = pd.read_csv(ROOT / "data/dielectric_v04.csv")
        for _, r in v.iterrows():
            if isinstance(r.get("smiles"), str):
                known[str(r["name"]).lower()] = {"smiles": r["smiles"], "inchikey": r["inchikey"],
                                                 "eps": float(r["dielectric"]) if r["dielectric"] == r["dielectric"] else None}
    except Exception:
        pass
    try:
        c = pd.read_csv(ROOT / "data/external_raw/combat/data.csv")
        for _, r in c.iterrows():
            if isinstance(r.get("CanonicalSMILES"), str):
                known[str(r["Abbreviation"]).lower()] = {"smiles": r["CanonicalSMILES"],
                                                         "inchikey": r["InChI Key"],
                                                         "eps": float(r["De"]) if r["De"] == r["De"] else None}
                known[str(r["IUPACName"]).lower()] = {"smiles": r["CanonicalSMILES"],
                                                      "inchikey": r["InChI Key"],
                                                      "eps": float(r["De"]) if r["De"] == r["De"] else None}
    except Exception:
        pass
    return known


def resolve(s, known):
    if s in known:
        return known[s]
    key = s.lower()
    if key in known:
        return known[key]
    m = Chem.MolFromSmiles(s)
    if m is not None:
        return {"smiles": s, "inchikey": None, "eps": None}
    raise SystemExit(f"cannot resolve solvent '{s}' (give a SMILES or a known name)")


def m0_descriptors(smiles):
    m = Chem.MolFromSmiles(smiles)
    return np.array([[Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                      rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                      rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                      rdMolDescriptors.CalcNumAromaticRings(m), rdMolDescriptors.CalcFractionCSP3(m),
                      Crippen.MolLogP(m), m.GetNumHeavyAtoms()]], float)


def m0_predict(smiles):
    import pandas as pd
    exp = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    die = pd.read_csv(ROOT / "data/dielectric_v04.csv").drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"])
    X = []
    for s in exp.smiles:
        X.append(m0_descriptors(s)[0])
    X = np.array(X)
    X = np.hstack([X, exp.T_K.to_numpy(float)[:, None]])
    y = exp.epsilon.to_numpy(float)
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1
    Z = (X - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    reg = np.eye(A.shape[1]); reg[0, 0] = 0
    w = np.linalg.solve(A.T @ A + reg, A.T @ y)
    d = m0_descriptors(smiles)
    d = np.hstack([d, np.array([[298.15]])])
    z = (d - mu) / sd
    return float((np.hstack([np.ones((1, 1)), z]) @ w).ravel()[0])


def craft_predict(smiles):
    try:
        from craft_epsilon import predict
        p = predict(smiles)
        return float(p.get("epsilon")), p
    except Exception as e:
        return None, {"error": str(e)[:200]}


def mix(x, e1, e2, rule):
    if rule == "mole_linear":
        return x * e1 + (1 - x) * e2
    if rule == "lichtenecker":
        return np.exp(x * np.log(e1) + (1 - x) * np.log(e2))
    if rule == "looyenga":
        return (x * e1 ** (1 / 3) + (1 - x) * e2 ** (1 / 3)) ** 3
    raise KeyError(rule)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--s1", required=True, help="component 1 (name or SMILES)")
    ap.add_argument("--s2", required=True, help="component 2 (name or SMILES)")
    ap.add_argument("--target", type=float, default=None, help="target permittivity centre")
    ap.add_argument("--target-lo", type=float, default=None)
    ap.add_argument("--target-hi", type=float, default=None)
    ap.add_argument("--xmin", type=float, default=0.1)
    ap.add_argument("--xmax", type=float, default=0.9)
    ap.add_argument("--endpoint-source", choices=["craft", "m0", "experimental"], default="craft")
    ap.add_argument("--eps1", type=float, default=None, help="measured eps of component 1 (experimental mode)")
    ap.add_argument("--eps2", type=float, default=None)
    ap.add_argument("--calib-points", default="", help="'x:eps,x:eps' mixture measurements for RK calibration")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    known = load_known()
    s1 = resolve(args.s1, known)
    s2 = resolve(args.s2, known)
    warnings = []
    eps1 = eps2 = None
    if args.endpoint_source == "craft":
        eps1, p1 = craft_predict(s1["smiles"]); eps2, p2 = craft_predict(s2["smiles"])
        if eps1 is None or eps2 is None:
            warnings.append("CRAFT-epsilon endpoint prediction failed; falling back to experimental")
            eps1 = s1.get("eps"); eps2 = s2.get("eps")
    elif args.endpoint_source == "m0":
        eps1 = m0_predict(s1["smiles"]); eps2 = m0_predict(s2["smiles"])
    else:
        eps1 = args.eps1 if args.eps1 is not None else s1.get("eps")
        eps2 = args.eps2 if args.eps2 is not None else s2.get("eps")
    if eps1 is None or eps2 is None or eps1 <= 1 or eps2 <= 1:
        raise SystemExit(f"invalid endpoints eps1={eps1} eps2={eps2}")
    xg = np.linspace(args.xmin, args.xmax, 801)
    rules = {}
    for r in ("mole_linear", "lichtenecker", "looyenga"):
        rules[r] = mix(xg, eps1, eps2, r)
    # optional RK calibration
    calib = []
    if args.calib_points.strip():
        for tok in args.calib_points.split(","):
            x, e = tok.split(":")
            calib.append((float(x), float(e)))
    if calib:
        base_cal = np.array([mix(x, eps1, eps2, "mole_linear") for x, _ in calib])
        resid = np.array([e for _, e in calib]) - base_cal
        z = 2 * np.array([x for x, _ in calib]) - 1
        A = np.column_stack([np.array([x for x, _ in calib]) * (1 - np.array([x for x, _ in calib])) * (z ** j)
                             for j in range(3)])
        coef, *_ = np.linalg.lstsq(A, resid, rcond=None)
        zg = 2 * xg - 1
        corr = sum(coef[j] * xg * (1 - xg) * (zg ** j) for j in range(3))
        rules["rk_calibrated_mole"] = mix(xg, eps1, eps2, "mole_linear") + corr
    # choose target
    if args.target is None:
        lo = args.target_lo; hi = args.target_hi
        if lo is None or hi is None:
            raise SystemExit("give --target or --target-lo/--target-hi")
        center = (lo + hi) / 2; half = (hi - lo) / 2
    else:
        center = args.target; half = 1.0
    recs = {}
    for r, arr in rules.items():
        i = int(np.argmin(np.abs(arr - center)))
        recs[r] = {"x_rec": float(xg[i]), "eps_pred": float(arr[i]),
                   "in_target": bool(abs(arr[i] - center) <= half)}
    # interval: empirical residual half width
    q = 7.46 if args.endpoint_source == "craft" else 18.03
    best_rule = min(recs, key=lambda r: abs(recs[r]["eps_pred"] - center))
    out = {
        "schema": "design01.inverse_design/v1",
        "s1": {"input": args.s1, "smiles": s1["smiles"], "eps_endpoint": eps1},
        "s2": {"input": args.s2, "smiles": s2["smiles"], "eps_endpoint": eps2},
        "endpoint_source": args.endpoint_source,
        "target": {"center": center, "half_width": half, "xmin": args.xmin, "xmax": args.xmax},
        "recommendation": {"rule": best_rule, **recs[best_rule]},
        "by_rule": recs,
        "interval": {"half_width": q, "lo": max(1.0, recs[best_rule]["eps_pred"] - q),
                     "hi": recs[best_rule]["eps_pred"] + q,
                     "source": "empirical conformal q90 (CRAFT 7.46 / M0 18.03; benchmark v2)"},
        "applicability_domain": {
            "endpoint_model": args.endpoint_source,
            "warning": "CRAFT training overlap unknown for new molecules (class C); "
                       "M0 trained on n=79 only; check structural similarity to training set",
            "viscosity_constraint": "NOT_TESTABLE (no mixture viscosity model/data)",
        },
        "required_experiments": ["measure eps(x) at 2-3 interior compositions (0.25/0.5/0.75) to calibrate Redlich-Kister",
                                 "measure density and refractive index for the chosen mixture",
                                 "measure viscosity if a viscosity constraint applies"],
        "risk_flags": warnings + [
            "endpoint error dominates design error (S0 MAE ~6-10; mixing rules ~1-2)",
            "no electrolyte/salt validation; pure-solvent design only"],
    }
    txt = json.dumps(out, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
