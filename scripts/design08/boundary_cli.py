#!/usr/bin/env python
"""DESIGN-08 boundary CLI: recommend / measure next / abstain with evidence grade and Chinese reason."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design08"))
import bounds as B  # noqa: E402


def parse_obs(s):
    m = []; y = []; d = []
    if not s:
        return np.array([]), np.array([]), np.array([])
    for part in s.split(";"):
        part = part.strip()
        if not part:
            continue
        a, b, c = part.split(":")
        m.append(float(a)); y.append(float(b)); d.append(float(c))
    return np.array(m), np.array(y), np.array(d)


def run_cli(ea, eb, Va, Vb, T, target, tol, obs_s, L, budget=1, xmin=0.05, xmax=0.95, delta_L=None, amplitude=None, endpoint_error=None):
    m, y, delta = parse_obs(obs_s)
    out = {"inputs": {"eps_a": ea, "eps_b": eb, "V_a": Va, "V_b": Vb, "T_K": T, "target": target, "tol": tol, "obs": obs_s,
                      "L": L, "budget": budget, "x_min": xmin, "x_max": xmax, "amplitude": amplitude, "endpoint_error": endpoint_error},
           "domain": "neutral binary solvent with additive pure-volume phi; no salt/ternary/battery extrapolation",
           "assumptions": ["F0=phi*epsA+(1-phi)*epsB", "h=(F-F0)/(x(1-x))", "Lipschitz |h(x)-h(y)|<=L|x-y|" if L is not None else "NO LIPSCHITZ L: no deterministic derivative bound"],
           "cost_units": {"one_epsilon_measurement": 1.0}, "probability_note": "no calibrated probability; deterministic bounds only"}
    if endpoint_error is not None:
        de, dv = endpoint_error, endpoint_error * 0.05
    else:
        de = dv = 0.0
    if len(m) == 0:
        if amplitude is not None:
            xs = np.linspace(xmin, xmax, 181); Flo, Fhi, _, _ = B.amplitude_envelope(xs, amplitude[0], amplitude[1], ea=ea, eb=eb, Va=Va, Vb=Vb)
            worst = np.maximum(np.abs(Flo - target), np.abs(Fhi - target)); j = int(np.argmin(worst))
            state = "UNBOUNDED" if amplitude is None else ("GUARANTEED_HIT" if (Flo[j] >= target - tol and Fhi[j] <= target + tol) else "AMBIGUOUS")
            out.update({"decision": "ABSTAIN" if state != "GUARANTEED_HIT" else "RECOMMEND", "math_state": state, "evidence_grade": "MATHEMATICAL_AMPLITUDE_BOUND" if state == "GUARANTEED_HIT" else "UNRESOLVED", "x_recommended": float(xs[j]) if state == "GUARANTEED_HIT" else None, "worst_case_error": float(worst[j]), "witness_id": None,
                        "next_measurement": {"x": 0.5, "cost": 1.0, "why": "add nearest midpoint measurement"} if budget > 0 else None,
                        "reason": "无混合测量且无 L：导数界不能确定常数项；若有可追溯幅度界则用幅度包络。当前未达保证命中，建议先买中点测量。"})
            return out
        out.update({"decision": "MEASURE_NEXT" if budget > 0 else "ABSTAIN", "math_state": "UNBOUNDED", "evidence_grade": "INSUFFICIENT_ASSUMPTION",
                    "x_recommended": None, "worst_case_error": None, "witness_id": None,
                    "next_measurement": {"x": 0.5, "cost": 1.0, "why": "b=0 没有锚点/幅度/导数界，常数 h 未界定；必须购买一次中点测量"} if budget > 0 else None,
                    "reason": "无测量、无幅度/导数界：下界/上界不存在，无法给出推荐或放行；先测最近中点。"})
        return out
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    if L is None:
        out.update({"decision": "ABSTAIN", "math_state": "NO_DERIVATIVE_BOUND", "evidence_grade": "NO_LIPSCHITZ_L",
                    "x_recommended": None, "worst_case_error": None, "witness_id": None,
                    "next_measurement": {"x": 0.5, "cost": 1.0, "why": "缺 L 时不能出确定性证书；可给 L_crit/经验建议，需额外信息或测量"} if budget > 0 else None,
                    "reason": "缺少可事后获得的 Lipschitz 常数 L：观测只能给 L_min 下界；不能把经典插值结论当确定证书，故弃权并可先做中点测量。"})
        return out
    ok, gap = B.compatible(m, z, r, L)
    if not ok:
        out.update({"decision": "ABSTAIN", "math_state": "ASSUMPTION_CONFLICT", "evidence_grade": "INCONSISTENT_ASSUMPTION",
                    "x_recommended": None, "worst_case_error": None, "witness_id": None, "next_measurement": None,
                    "reason": f"在当前 L 与噪声/误差界下观测不相容（gap={gap:.3g}）；不能通过放大 L 继续宣称原假设成立。"})
        return out
    xs = np.linspace(xmin, xmax, 181)
    low, high, Flo, Fhi = B.envelope(xs, m, z, r, L, ea, eb, Va, Vb)
    if endpoint_error is not None:
        elo, ehi = B.endpoint_uncertainty_F0(xs, ea, eb, Va, Vb, de, 0.0, dv, 0.0)
        Flo = Flo + elo; Fhi = Fhi + ehi
    worst = np.maximum(np.abs(Flo - target), np.abs(Fhi - target)); j = int(np.argmin(worst))
    xstar = float(xs[j])
    dec = B.decision_at(xstar, target, tol, m, y, delta, L, ea, eb, Va, Vb)
    state = dec["state"]
    evidence = {"GUARANTEED_HIT": "MATHEMATICAL_GUARANTEE", "GUARANTEED_MISS": "MATHEMATICAL_GUARANTEE",
                "AMBIGUOUS": "TWO_LEGAL_WITNESSES", "UNRESOLVED": "UNRESOLVED_ENVELOPE", "ASSUMPTION_CONFLICT": "INCONSISTENT_ASSUMPTION"}.get(state, "UNKNOWN")
    if state == "GUARANTEED_HIT":
        decision = "RECOMMEND"; nextm = None
    elif state in ("GUARANTEED_MISS", "AMBIGUOUS", "UNRESOLVED"):
        decision = "MEASURE_NEXT" if budget > 0 else "ABSTAIN"
        # choose next measurement at x minimizing envelope width among unused grid (or midpoint if no obs)
        widths = Fhi - Flo
        cand = xs[np.argsort(widths)]
        next_x = None
        for cx in cand:
            if all(abs(cx - mm) > 1e-6 for mm in m):
                next_x = float(cx); break
        nextm = {"x": next_x, "cost": 1.0, "why": "chosen to reduce worst-case envelope width / resolve ambiguity"} if budget > 0 and next_x is not None else None
    else:
        decision = "ABSTAIN"; nextm = None
    out.update({"decision": decision, "math_state": state, "evidence_grade": evidence, "x_recommended": xstar if state == "GUARANTEED_HIT" else None,
                "worst_case_error": float(worst[j]), "witness_id": dec.get("witness_id"), "next_measurement": nextm,
                "reason": {"GUARANTEED_HIT": "在给定 Lipschitz 假设与观测误差界内，所有合法曲线在推荐组成处都在目标容差内（数学保证，非概率置信）。",
                           "GUARANTEED_MISS": "所有合法曲线在可行组成处都超出容差；应加测/改信息。",
                           "AMBIGUOUS": "存在两条同观测的合法曲线分别给出命中与失配，信息不足，不能保证命中；建议加测。",
                           "UNRESOLVED": "外包区间跨阈值但缺少双见证，不能判定；建议加测。"}.get(state, "未知状态，弃权。")})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ea", type=float, required=True); ap.add_argument("--eb", type=float, required=True)
    ap.add_argument("--Va", type=float, required=True); ap.add_argument("--Vb", type=float, required=True)
    ap.add_argument("--T", type=float, default=298.15); ap.add_argument("--target", type=float, required=True)
    ap.add_argument("--tol", type=float, default=1.0); ap.add_argument("--obs", default="")
    ap.add_argument("--L", type=float, default=None); ap.add_argument("--budget", type=int, default=1)
    ap.add_argument("--xmin", type=float, default=0.05); ap.add_argument("--xmax", type=float, default=0.95)
    ap.add_argument("--endpoint-error", type=float, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = run_cli(a.ea, a.eb, a.Va, a.Vb, a.T, a.target, a.tol, a.obs, a.L, a.budget, a.xmin, a.xmax, endpoint_error=a.endpoint_error)
    txt = json.dumps(res, indent=2, ensure_ascii=False)
    if a.out:
        Path(a.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
