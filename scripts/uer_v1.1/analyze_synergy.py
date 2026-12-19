#!/usr/bin/env python3
"""U11-C09/C10: dimer interaction energies, synergy (DD E) and non-ideality test.

Definitions
-----------
dE_AB  = E(AB dimer) - E(A) - E(B)                (pair interaction energy)
DD E   = dE_AB - 0.5*(dE_AA + dE_BB)              (synergy / non-additivity of
                                                   unlike vs like contacts)

Non-ideality indicator (frozen design06 mixture data, descriptive only):
   dev_mean = mean |eps_meas - [phi*eps_a + (1-phi)*eps_b]|

We test (descriptively, Spearman) whether |DD E| is associated with dev_mean
across pairs.  No fitting, no causal claim, small n is reported explicitly.
"""
from __future__ import annotations

import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

WS = Path(__file__).resolve().parents[4]
RUN = WS / "07_runs" / "06_分子间相互作用" / "u11_interaction_energies"
RES = RUN / "results" / "orca_jobs"
EVID = WS / "08_evidence" / "07_分子间相互作用"
EVID.mkdir(parents=True, exist_ok=True)
H2K = 627.5094740631

FINAL_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
DIP_RE = re.compile(r"Magnitude \(Debye\)\s*:\s*([0-9.]+)")


def parse(path: Path) -> dict:
    txt = path.read_text(encoding="utf-8", errors="replace")
    fins = FINAL_RE.findall(txt)
    dips = DIP_RE.findall(txt)
    return {
        "E": float(fins[-1]) if fins else None,
        "n_sp": len(fins),
        "ok": ("ORCA TERMINATED NORMALLY" in txt),
        "conv": ("THE OPTIMIZATION HAS CONVERGED" in txt),
        "dipole": float(dips[-1]) if dips else None,
    }


def load_all() -> dict[str, dict]:
    out = {}
    for d in sorted(RES.iterdir()):
        f = d / "job.out"
        if f.exists():
            out[d.name] = parse(f)
    return out


def dev_mean_from_design06(_ik2sm=None) -> dict:
    """mean |dev| per unordered InChIKey pair from frozen design06 mixture data."""
    import gzip
    p = WS / "05_code" / "electrolyte-solvent-multiscale" / "outputs" / "design06" / "data" / "points.csv.gz"
    if not p.exists():
        return {}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        d = pd.read_csv(f)
    d = d.dropna(subset=["eps_meas", "phi_meas", "eps_a", "eps_b"]).copy()
    d["dev"] = d["eps_meas"] - (d["phi_meas"] * d["eps_a"] + (1 - d["phi_meas"]) * d["eps_b"])
    d = d.dropna(subset=["ik_a", "ik_b"])
    g = d.groupby(["ik_a", "ik_b"]).agg(n=("dev", "size"), meanabs=("dev", lambda s: s.abs().mean()))
    g = g[g.n >= 5].reset_index()
    out = {}
    for _, r in g.iterrows():
        out[frozenset((r.ik_a, r.ik_b))] = (float(r.meanabs), int(r.n))
    return out


def main() -> int:
    man = json.loads((RUN / "DIMER_GEOMETRY_MANIFEST.json").read_text(encoding="utf-8"))
    res = load_all()
    rows = [{"job": k, **v} for k, v in res.items()]
    pd.DataFrame(rows).to_csv(EVID / "U11_C09_ORCA_JOB_STATUS.csv", index=False)

    # monomer energies
    mono = {}
    for k, v in res.items():
        if k.startswith("monomer_") and v["E"] is not None:
            mono[k[len("monomer_"):]] = v["E"]

    pairs = {}
    status = []
    for d in man["dimers"]:
        a, b, name = d["a"], d["b"], d["name"]
        k = f"dimer_{name}"
        if k not in res or a not in mono or b not in mono:
            status.append({"dimer": name, "status": "waiting_monomer"})
            continue
        e_d, e_a, e_b = res[k]["E"], mono[a], mono[b]
        if e_d is None:
            status.append({"dimer": name, "status": "no_energy"})
            continue
        de = e_d - e_a - e_b
        pairs[frozenset((a, b))] = {"a": a, "b": b, "name": name, "dE_kcal": de * H2K,
                                     "conv": res[k]["conv"] and res[k]["ok"],
                                     "n_atoms": d["n_atoms"]}

    inter = pd.DataFrame(list(pairs.values()))
    if len(inter):
        inter = inter.sort_values("dE_kcal")
        inter.to_csv(EVID / "U11_C09_INTERACTION_ENERGIES.csv", index=False)
        print("Interaction energies (kcal/mol):")
        print(inter[["name", "dE_kcal", "conv"]].to_string(index=False))

    # synergy for unordered unlike pairs
    syn = []
    for key, rec in pairs.items():
        if len(key) != 2:
            continue
        a, b = sorted(key)
        if a == b:
            continue
        aa = pairs.get(frozenset((a, a)))
        bb = pairs.get(frozenset((b, b)))
        if not (aa and bb):
            continue
        syn_half = rec["dE_kcal"] - 0.5 * (aa["dE_kcal"] + bb["dE_kcal"])
        syn.append({"pair": f"{a}+{b}", "dE_AB": rec["dE_kcal"], "dE_AA": aa["dE_kcal"],
                     "dE_BB": bb["dE_kcal"], "synergy_kcal": syn_half})
    syn_df = pd.DataFrame(syn)

    summary = {
        "schema": "uer.u11_c09_synergy/1.0",
        "level_of_theory": "r2SCAN-3c (ORCA 7.0.0; D4 + gCP included)",
        "definition": {
            "dE": "E(AB)-E(A)-E(B) from separate r2SCAN-3c Opt minima",
            "synergy": "dE_AB - 0.5*(dE_AA + dE_BB)",
        },
        "n_pairs_done": len(pairs),
        "n_pairs_total": len(man["dimers"]),
        "monomers_done": sorted(mono),
        "pending": status,
        "interaction_energies": list(pairs.values()),
        "synergy": syn,
    }

    # correlation with design06 non-ideality, if we have both synergy and dev
    m = pd.read_csv(WS / "05_code/electrolyte-solvent-multiscale/outputs/cross_repo_v1/export/MOLECULE_IDENTITY_MASTER.csv")
    ik2sm = dict(zip(m.standard_inchikey, m.parent_smiles))
    sm2ik = {v: k for k, v in ik2sm.items()}
    dev = dev_mean_from_design06(ik2sm)
    # need InChIKey per monomer name (design06 keys on InChIKey, robust to tautomers)
    from rdkit import Chem
    name2sm = {
        "water": "O", "dmso": "CS(C)=O", "formamide": "NC=O", "dmf": "CN(C)C=O",
        "ethanolamine": "NCCO", "nitroethane": "CC[N+](=O)[O-]", "dme": "COCCOC",
        "ethylene_glycol": "OCCO", "ethanol": "CCO", "acetonitrile": "CC#N"}
    def smi2ik(smi):
        m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        return Chem.MolToInchiKey(m) if m else None
    name2ik = {k: smi2ik(v) for k, v in name2sm.items()}
    corr_rows = []
    if len(syn):
        for r in syn:
            a, b = r["pair"].split("+")
            ia, ib = name2ik.get(a), name2ik.get(b)
            d = dev.get(frozenset((ia, ib)))
            corr_rows.append({"pair": r["pair"], "synergy_kcal": r["synergy_kcal"],
                               "dev_mean": d[0] if d else None, "dev_n": d[1] if d else None})
    if corr_rows:
        cdf = pd.DataFrame(corr_rows)
        cdf.to_csv(EVID / "U11_C10_SYNERGY_VS_NONIDEALITY.csv", index=False)
        sub = cdf.dropna(subset=["dev_mean"])
        if len(sub) >= 3:
            from scipy.stats import spearmanr
            rho, pv = spearmanr(sub["synergy_kcal"].abs(), sub["dev_mean"])
            summary["nonideality_test"] = {
                "n_pairs": int(len(sub)),
                "spearman_rho_abs_synergy_vs_dev": float(rho),
                "p_value": float(pv),
                "note": ("descriptive only; n<6 too small for inference; "
                          "hypothesis-generating, not a causal or predictive claim")}
        print("\nSynergy vs non-ideality:")
        print(cdf.to_string(index=False))

    (EVID / "U11_C09_C10_SYNERGY.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nwritten {EVID}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
