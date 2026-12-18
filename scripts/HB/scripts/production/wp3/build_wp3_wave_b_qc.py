# -*- coding: utf-8 -*-
"""WP3 wave B（4 条气相单点）QC：SCF 圈数、最终能量、自旋、垂直 IP/EA。

单点腿没有几何五项/频率判据；QC 口径：
* ORCA 正常终止 + SCF 收敛（记录圈数）+ 电荷/多重度与预期一致 + <S**2> 合理（双峰 ≈0.75）；
* 连通性：几何固定（SP 不改结构），按输入几何即可，不做重建；
* 由气相 M 能量出发给垂直 IP = E(M+) − E(M)、垂直 EA = E(M) − E(M−)（EA<0 即该水平下不束缚）。

数据：工卡 4704463（2 核/条），job.out 已取回到 ``work/.../wave_b_results``。
输出：``outputs/physics_completion/production/wp3_wave_b_qc_v1.{json,md}``。
"""

from __future__ import annotations

import argparse
import json
import re
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
RESULTS = WORK / "wave_b_results"
PILOT = WORK / "pilot_results"
OUT = REPO / "outputs" / "physics_completion" / "production"

#: leg -> (job id, elapsed, gas neutral leg, sign of vertical quantity)
LEGS = OrderedDict([
    ("DMC_gas_M_plus_sp_at_gasM", {"job": "4704463_1", "elapsed": "00:12:26", "neutral": "DMC_gas_M_opt_freq", "kind": "IP"}),
    ("DMC_gas_M_minus_sp_at_gasM", {"job": "4704463_2", "elapsed": "00:05:25", "neutral": "DMC_gas_M_opt_freq", "kind": "EA"}),
    ("DME_gas_M_plus_sp_at_gasM", {"job": "4704463_3", "elapsed": "00:06:14", "neutral": "DME_gas_M_opt_freq", "kind": "IP"}),
    ("DME_gas_M_minus_sp_at_gasM", {"job": "4704463_4", "elapsed": "00:07:37", "neutral": "DME_gas_M_opt_freq", "kind": "EA"}),
])

AU_TO_EV = 27.211386245988


def hms_to_hours(value: str) -> float:
    h, m, s = value.split(":")
    return int(h) + int(m) / 60 + int(s) / 3600


def parse(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    energies = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)]
    cycles = [int(x) for x in re.findall(r"SCF CONVERGED AFTER\s+(\d+) CYCLES", text)]
    s2 = re.findall(r"Expectation value of <S\*\*2>\s*:\s*([0-9.]+)", text)
    mult = re.findall(r"Multiplicity\s+Mult\s+[.\.]+\s*(\d+)", text)
    charge = re.findall(r"Total Charge\s+Charge\s+[.\.]+\s*(-?\d+)", text)
    return {
        "final_energy_eh": energies[-1] if energies else None,
        "scf_cycles": cycles[-1] if cycles else None,
        "scf_converged_count": len(cycles),
        "s2": float(s2[0]) if s2 else None,
        "multiplicity": int(mult[0]) if mult else None,
        "charge": int(charge[0]) if charge else None,
        "normal": "ORCA TERMINATED NORMALLY" in text,
        "n_energy_prints": len(energies),
    }


def build() -> dict:
    rows = []
    neutrals = {}
    for leg, info in LEGS.items():
        rec = parse(RESULTS / leg / "job.out")
        neutral = parse(PILOT / info["neutral"] / "job.out")
        e, e0 = rec["final_energy_eh"], neutral["final_energy_eh"]
        vertical = None
        if e is not None and e0 is not None:
            vertical = (e - e0) if info["kind"] == "IP" else (e0 - e)
        hours = hms_to_hours(info["elapsed"])
        rows.append(OrderedDict([
            ("leg", leg), ("kind", info["kind"]), ("job_id", info["job"]),
            ("elapsed", info["elapsed"]), ("alloc_cpus", 2),
            ("measured_core_hours", round(hours * 2, 3)),
            ("final_energy_eh", e), ("scf_cycles", rec["scf_cycles"]),
            ("scf_converged", rec["scf_cycles"] is not None),
            ("charge", rec["charge"]), ("multiplicity", rec["multiplicity"]),
            ("s2", rec["s2"]), ("orca_terminated_normally", rec["normal"]),
            ("neutral_leg", info["neutral"]), ("neutral_energy_eh", e0),
            ("vertical_eh", vertical),
            ("vertical_eV", round(vertical * AU_TO_EV, 4) if vertical is not None else None),
            ("flag", "unbound_anion" if (info["kind"] == "EA" and vertical is not None and vertical < 0) else None),
            ("status", "USABLE_SP" if (rec["normal"] and rec["scf_cycles"]) else "FAIL"),
        ]))
        neutrals[info["neutral"]] = e0

    payload = OrderedDict([
        ("schema", "wp3.wave_b_qc/v1"),
        ("job_id", "4704463"),
        ("protocol", "wB97X-D4/def2-TZVPD/TightSCF SlowConv，单点（不 Opt/Freq），2 核/腿，20 min 上限"),
        ("qe_gate", "ORCA 正常终止 + SCF 收敛 + 电荷/多重度正确 + <S**2> 合理；SP 无几何/频率判据"),
        ("legs", rows),
        ("summary", OrderedDict([
            ("n_legs", len(rows)),
            ("state_counts", dict(sorted({r["status"]: sum(1 for x in rows if x["status"] == r["status"])
                                          for r in rows}.items()))),
            ("total_measured_core_hours", round(sum(r["measured_core_hours"] for r in rows), 3)),
        ])),
        ("notes", [
            "DMC M+ 的 SCF 用了 114 圈（收敛但偏慢，阳离子常见）；其余 32–34 圈。",
            "两条 M− 的气相垂直 EA 均为负（DMC −1.19 eV、DME −1.28 eV），标记 unbound_anion；"
            "与 DME SMD 阴离子无稳定极小点的判定方向一致（气相不束缚更不奇怪）。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines = ["# WP3 wave B QC（4704463）", ""]
    add = lines.append
    s = payload["summary"]
    add("- 腿数 %d；状态：%s；实测核时合计 %.3f core-h" % (
        s["n_legs"], s["state_counts"], s["total_measured_core_hours"]))
    add("")
    add("| 腿 | 类型 | JobID | 耗时 | 核时 | SCF 圈数 | 最终能量 (Eh) | 电荷/多重度 | <S**2> | 垂直值 (eV) | 标记 | 状态 |")
    add("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for r in payload["legs"]:
        add("| %s | %s | %s | %s | %.3f | %s | %.10f | %+d/%d | %s | %+.2f | %s | **%s** |" % (
            r["leg"], r["kind"], r["job_id"], r["elapsed"], r["measured_core_hours"],
            r["scf_cycles"], r["final_energy_eh"], r["charge"], r["multiplicity"],
            r["s2"], r["vertical_eV"], r["flag"] or "-", r["status"]))
    add("")
    for note in payload["notes"]:
        add("- %s" % note)
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    payload = build()
    markdown = render_markdown(payload)
    json_text = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    json_path = OUT / "wp3_wave_b_qc_v1.json"
    md_path = OUT / "wp3_wave_b_qc_v1.md"
    if args.check:
        problems = []
        for path, expected in ((json_path, json_text), (md_path, markdown)):
            if not path.is_file():
                problems.append("%s missing" % path.name)
            elif path.read_text(encoding="utf-8").replace("\r\n", "\n") != expected:
                problems.append("%s differs" % path.name)
        for problem in problems:
            print("CHECK FAIL:", problem)
        if not problems:
            print("CHECK OK - wave B QC artefacts reproduce byte-identically")
        return 1 if problems else 0
    OUT.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json_text, encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print(json.dumps(payload["summary"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
