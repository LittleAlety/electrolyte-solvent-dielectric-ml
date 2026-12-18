"""INNOVATION-3: LOBO / LODO / LOMO comparison of mixture rules and excess-polarization models.

Follows docs/innov3_mixture/PREREGISTRATION_INNOV3_MIXTURE.md.
Development set: outputs/b750_completion/mixtures/mixture_cm_corrected.csv
(2278 points, 36 pairs, 13 DOIs).  External set (frozen):
outputs/b752_mixture/independent_mixture_points.csv (55 points, 5 pairs, 1 DOI).
"""
from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
EXT = ROOT / "outputs/b752_mixture/independent_mixture_points.csv"
OUT = ROOT / "outputs/b752_mixture"
BOOT = 4000
SEED = 20261216


def read(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def pk(r):
    return tuple(sorted((r["ik1"], r["ik2"])))


def fnum(r, k, default=0.0):
    v = r.get(k, "")
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def prep_dev():
    rows = read(DEV)
    out = []
    for r in rows:
        e1 = fnum(r, "epsilon_1_pure")
        e2 = fnum(r, "epsilon_2_pure")
        ph = fnum(r, "phi1")
        x = fnum(r, "x1")
        out.append({
            "doi": r["doi"], "ik1": r["ik1"], "ik2": r["ik2"],
            "pair": pk(r), "x": x, "phi": ph, "e1": e1, "e2": e2,
            "meas": fnum(r, "epsilon_meas"),
            "protic": 1.0 if r.get("association_class") == "PROTIC_PRESENT" else 0.0,
            "ln_contrast": abs(math.log(e1 / e2)) if e1 > 0 and e2 > 0 else 0.0,
        })
    return out


def prep_ext():
    rows = read(EXT)
    by_pair = defaultdict(list)
    for r in rows:
        by_pair[pk(r)].append(r)
    pure = {}
    for p, rs in by_pair.items():
        e1 = e2 = None
        for r in rs:
            x = fnum(r, "x1")
            if abs(x - 1.0) < 1e-9:
                e1 = fnum(r, "epsilon_meas")
            if abs(x) < 1e-9:
                e2 = fnum(r, "epsilon_meas")
        pure[p] = (e1, e2)
    out = []
    for r in rows:
        p = pk(r)
        e1, e2 = pure[p]
        out.append({
            "doi": r["doi"], "ik1": r["ik1"], "ik2": r["ik2"], "pair": p,
            "x": fnum(r, "x1"), "phi": fnum(r, "phi1"), "e1": e1, "e2": e2,
            "meas": fnum(r, "epsilon_meas"),
            "protic": 1.0 if r.get("association_class") == "PROTIC_PRESENT" else 0.0,
            "ln_contrast": abs(math.log(e1 / e2)) if e1 and e2 else 0.0,
        })
    return out


# ---------------------------------------------------------------- baselines
def b_linear_mole(r):
    return r["x"] * r["e1"] + (1 - r["x"]) * r["e2"]


def b_linear_vol(r):
    return r["phi"] * r["e1"] + (1 - r["phi"]) * r["e2"]


def b_lichtenecker(r):
    return math.exp(r["phi"] * math.log(r["e1"]) + (1 - r["phi"]) * math.log(r["e2"]))


def _cm_inv(P):
    if P <= -0.999:
        return 0.001
    if P >= 0.999:
        P = 0.999
    return (1 + 2 * P) / (1 - P)


def b_cm(r):
    p1 = (r["e1"] - 1) / (r["e1"] + 2)
    p2 = (r["e2"] - 1) / (r["e2"] + 2)
    return _cm_inv(r["phi"] * p1 + (1 - r["phi"]) * p2)


def b_bruggeman(r):
    e1, e2, ph = r["e1"], r["e2"], r["phi"]
    K = 2 * ph * e1 + 2 * (1 - ph) * e2 - ph * e2 - (1 - ph) * e1
    disc = K * K + 8 * e1 * e2
    return (K + math.sqrt(max(disc, 0.0))) / 4.0


def b_looyenga(r):
    return (r["phi"] * r["e1"] ** (1 / 3) + (1 - r["phi"]) * r["e2"] ** (1 / 3)) ** 3


def b_power(r, alpha):
    return (r["phi"] * r["e1"] ** alpha + (1 - r["phi"]) * r["e2"] ** alpha) ** (1.0 / alpha)


BASE = {
    "linear_mole": b_linear_mole,
    "linear_vol": b_linear_vol,
    "lichtenecker": b_lichtenecker,
    "cm": b_cm,
    "bruggeman": b_bruggeman,
    "looyenga": b_looyenga,
}


# ------------------------------------------------------- excess models
def _P(r, space):
    if space == "ln":
        return math.log(r["meas"])
    if space == "cm":
        return (r["meas"] - 1) / (r["meas"] + 2)
    if space == "looyenga":
        return r["meas"] ** (1 / 3)
    raise ValueError(space)


def _P_from_eps(e, space):
    if space == "ln":
        return math.log(max(e, 1e-9))
    if space == "cm":
        return (e - 1) / (e + 2)
    return max(e, 1e-9) ** (1 / 3)


def _eps_from_P(P, space):
    if space == "ln":
        return math.exp(P)
    if space == "cm":
        return _cm_inv(P)
    return max(P, 0.0) ** 3 if P > 0 else P ** 3


def _P_ref(r, space):
    if space == "ln":
        return r["phi"] * math.log(r["e1"]) + (1 - r["phi"]) * math.log(r["e2"])
    if space == "cm":
        p1 = (r["e1"] - 1) / (r["e1"] + 2)
        p2 = (r["e2"] - 1) / (r["e2"] + 2)
        return r["phi"] * p1 + (1 - r["phi"]) * p2
    return r["phi"] * r["e1"] ** (1 / 3) + (1 - r["phi"]) * r["e2"] ** (1 / 3)


def _design(r, terms):
    z = [1.0]
    if "protic" in terms:
        z.append(r["protic"])
    if "contrast" in terms:
        z.append(r["ln_contrast"])
    return r["x"] * (1 - r["x"]) * np.array(z)


def fit_excess(train, space, terms):
    Z = np.array([_design(r, terms) for r in train])
    y = np.array([_P(r, space) - _P_ref(r, space) for r in train])
    # pair-equal weights
    cnt = defaultdict(int)
    for r in train:
        cnt[r["pair"]] += 1
    w = np.array([1.0 / cnt[r["pair"]] for r in train])
    Zw = Z * w[:, None]
    yw = y * w
    coef, *_ = np.linalg.lstsq(Zw, yw, rcond=None)
    return coef


def pred_excess(r, space, terms, coef):
    P = _P_ref(r, space) + float(_design(r, terms) @ coef)
    return _eps_from_P(P, space)


# --------------------------------------------------------------- metrics
def pair_mae(errors_by_pair):
    vals = [np.mean(np.abs(e)) for e in errors_by_pair.values() if len(e)]
    if not errors_by_pair:
        return float("nan"), float("nan")
    flat = np.concatenate([np.asarray(e) for e in errors_by_pair.values()])
    return float(np.mean(vals)), float(np.sqrt(np.mean(flat ** 2)))


def evaluate(rows, pred_fn):
    by = defaultdict(list)
    for r in rows:
        by[r["pair"]].append(pred_fn(r) - r["meas"])
    pm, rmse = pair_mae(by)
    e = np.array([pred_fn(r) - r["meas"] for r in rows])
    return {"pair_mae": pm, "mae": float(np.mean(np.abs(e))),
            "rmse": float(np.sqrt(np.mean(e ** 2))),
            "bias": float(np.mean(e))}


def loo(rows, unit, fit_and_predict):
    """Generic leave-one-unit-out: unit is 'pair', 'doi' or 'molecule'."""
    if unit == "pair":
        unit_of = lambda r: r["pair"]
    elif unit == "doi":
        unit_of = lambda r: r["doi"]
    else:
        unit_of = lambda r: None
    if unit == "molecule":
        groups = defaultdict(list)
        mols = sorted({r["ik1"] for r in rows} | {r["ik2"] for r in rows})
        for m in mols:
            groups[m] = [r for r in rows if m in (r["ik1"], r["ik2"])]
    else:
        groups = defaultdict(list)
        for r in rows:
            groups[unit_of(r)].append(r)
    all_preds = {}
    for u, test in groups.items():
        test_ids = {id(r) for r in test}
        train = [r for r in rows if id(r) not in test_ids]
        model = fit_and_predict(train)
        for r in test:
            all_preds[id(r)] = model(r)
    preds = [all_preds[id(r)] for r in rows]
    by = defaultdict(list)
    for r, p in zip(rows, preds):
        by[r["pair"]].append(p - r["meas"])
    e = np.array(preds) - np.array([r["meas"] for r in rows])
    return {"pair_mae": pair_mae(by)[0], "mae": float(np.mean(np.abs(e))),
            "rmse": float(np.sqrt(np.mean(e ** 2))),
            "bias": float(np.mean(e))}


def main():
    dev = prep_dev()
    ext = prep_ext()
    res = {"schema": "innov3_lobo_excess/v1", "n_dev": len(dev),
           "n_pairs": len({r["pair"] for r in dev}),
           "n_doi": len({r["doi"] for r in dev}),
           "n_ext": len(ext), "baselines": {}, "excess": {},
           "protocols": {}}

    # baselines on dev (in-sample formula, no fitting)
    for name, fn in BASE.items():
        res["baselines"][name] = evaluate(dev, fn)

    # excess models fitted on full dev (for reporting in-sample only)
    spaces = {"ln": ("ln", ["protic", "contrast"]),
              "cm": ("cm", ["protic", "contrast"]),
              "looyenga": ("looyenga", ["protic", "contrast"])}
    termsets = {"w0": [], "w0+w1": ["protic"], "w0+w1+w2": ["protic", "contrast"]}

    for sname, (space, _) in spaces.items():
        for tname, terms in termsets.items():
            coef = fit_excess(dev, space, terms)
            res["excess"].setdefault(sname, {})[tname] = evaluate(
                dev, lambda r, sp=space, tm=terms, cf=coef: pred_excess(r, sp, tm, cf))

    # LOBO / LODO / LOMO for baselines and the full excess model
    protocols = {}
    for unit in ("pair", "doi", "molecule"):
        row = {}
        for name, fn in BASE.items():
            row[name] = loo(dev, unit, lambda train, f=fn: (lambda r: f(r)))
        for sname, (space, _) in spaces.items():
            for tname, terms in termsets.items():
                def fp(train, space=space, terms=terms):
                    cf = fit_excess(train, space, terms)
                    return lambda r: pred_excess(r, space, terms, cf)
                row["excess_%s_%s" % (sname, tname)] = loo(dev, unit, fp)
        protocols[unit] = row
    res["protocols"] = protocols

    # paired bootstrap (by pair) for the main comparisons, LOBO
    rng = np.random.default_rng(SEED)
    pair_keys = sorted({r["pair"] for r in dev})

    def per_pair_err(pred_fn):
        by = defaultdict(list)
        for r in dev:
            by[r["pair"]].append(abs(pred_fn(r) - r["meas"]))
        return np.array([np.mean(by[p]) for p in pair_keys])

    def boot_diff(pred_a, pred_b):
        ea, eb = per_pair_err(pred_a), per_pair_err(pred_b)
        diffs = []
        for _ in range(BOOT):
            idx = rng.integers(0, len(pair_keys), len(pair_keys))
            diffs.append(ea[idx].mean() - eb[idx].mean())
        return {"mean_diff": float((ea - eb).mean()),
                "ci95": [float(np.percentile(diffs, 2.5)),
                         float(np.percentile(diffs, 97.5))]}

    cf_ln = fit_excess(dev, "ln", ["protic", "contrast"])
    pred_ln = lambda r: pred_excess(r, "ln", ["protic", "contrast"], cf_ln)
    res["bootstrap_lobo"] = {
        "looyenga_vs_lichtenecker": boot_diff(b_looyenga, b_lichtenecker),
        "excess_ln_vs_lichtenecker": boot_diff(pred_ln, b_lichtenecker),
        "excess_ln_vs_best_baseline": boot_diff(
            pred_ln, b_looyenga),
    }

    # external test: fit on all dev, predict frozen external once
    ext_res = {}
    for name, fn in BASE.items():
        ext_res[name] = evaluate(ext, fn)
    for sname, (space, _) in spaces.items():
        for tname, terms in termsets.items():
            cf = fit_excess(dev, space, terms)
            ext_res["excess_%s_%s" % (sname, tname)] = evaluate(
                ext, lambda r, sp=space, tm=terms, c=cf: pred_excess(r, sp, tm, c))
    res["external"] = ext_res

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "innov3_lobo_excess.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    print("== dev in-sample baselines ==")
    for k, v in res["baselines"].items():
        print("  %-14s pairMAE=%.4f MAE=%.4f" % (k, v["pair_mae"], v["mae"]))
    print("== LOBO (pair-equal MAE) ==")
    for k, v in protocols["pair"].items():
        print("  %-28s %.4f" % (k, v["pair_mae"]))
    print("== LODO ==")
    for k, v in protocols["doi"].items():
        print("  %-28s %.4f" % (k, v["pair_mae"]))
    print("== external ==")
    for k, v in res["external"].items():
        print("  %-28s pairMAE=%.4f MAE=%.4f" % (k, v["pair_mae"], v["mae"]))
    print("== bootstrap ==")
    print(json.dumps(res["bootstrap_lobo"], indent=1))


if __name__ == "__main__":
    main()
