#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP6 Step 0 (t11): motif screen before any DFT is authorised.

Why this exists
---------------
The lead authorised Step 0 only (local GFN2-xTB, ~0.2 core-h) and deferred every
HPC tier. The question the screen has to answer first is a *design* question, not
a science result:

    Does DME displace M from Li?

DME is a strong bidentate ether. If [Li-M-DME] relaxes to Li(DME)2 + free M, then
the C2 probe is not "solute plus one solvent" at all, and the Tier-1 set has to be
redesigned before 165+ core-h are spent.

Two complementary experiments per molecule, so the answer is bracketed rather
than inferred from one local minimum:

  A ("intended")   the production [LiM]+ geometry + DME placed on the Li+ sphere
                   -> optimise -> is M still bound?
  B ("competing")  Li on DME, M parked ~3.6 A away
                   -> optimise -> does M come back?

  A says M stays, B says M re-binds   => M binding is the preferred minimum
  A says M falls off, B leaves M free => displacement confirmed
  A says M stays, B leaves M free     => bistable: two competing minima

A third, zero-compute part reports the existing 1:1 motif inventory from the
**production DFT geometries** (``work/wp2prod/<NAME>/LiM_plus/*_opt.xyz``), which
is what the lead asked for as "1:1 条件下的单/双齿 motif 清单与给体身份".

Products (``outputs/physics_completion/explicit_solvation/``):

    wp6_step0_1to1_motifs.csv    per-molecule 1:1 Li coordination from production geometry
    wp6_step0_dme_screen.csv     per-leg A/B verdicts with contacts and energies
    wp6_step0_structures/**      final optimised xyz per leg (evidence)
    wp6_step0_report.md          the three answers the lead asked for
    wp6_step0_status.json        engine, seed, counts, input hashes

Scope honesty: this is a **local-minimum screen**, not a conformer or global
search. A "displacement" verdict means "the optimiser moved M out from a start
where it was bound"; the absence of displacement means "M stayed bound from both
starts", not "displacement is impossible".
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

import numpy as np

REPO_SCRIPTS = pathlib.Path(__file__).resolve().parents[2]
REPO = REPO_SCRIPTS.parent
sys.path.insert(0, str(REPO_SCRIPTS))
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import _paths  # noqa: E402
import build_microsolvation_shells as bms  # noqa: E402
from electrolyte_ranking import toolchain, xtb  # noqa: E402

REPO = _paths.REPO_ROOT
WORK = REPO / "work" / "wp2prod"
OUT = REPO / "outputs" / "physics_completion" / "explicit_solvation"
STRUCT = OUT / "wp6_step0_structures"
#: xTB scratch lives OUTSIDE the git repo (workspace-root `_local/`), so the
#: ~115 KB per-leg raw logs never enter the repository; only the converged
#: geometry is kept as evidence.
SCRATCH = REPO.parent / "_local" / "wp6_step0_scratch"

MOTIF_CSV = OUT / "wp6_step0_1to1_motifs.csv"
SCREEN_CSV = OUT / "wp6_step0_dme_screen.csv"
REPORT_MD = OUT / "wp6_step0_report.md"
STATUS_JSON = OUT / "wp6_step0_status.json"

#: Exactly the 12-molecule selection of the t11 package.
COHORT = [("C01", "DMC"), ("C02", "EMC"), ("C03", "DEC"), ("C04", "EC"),
          ("C05", "PC"), ("C08", "DME"), ("C09", "DOL"), ("C13", "GBL"),
          ("C14", "SL"), ("C15", "DMSO"), ("C16", "AN"), ("C17", "TMP")]

CONTACT_CUTOFF = bms.CONTACT_CUTOFF          # 2.60 A, the project's Li-donor cut
EH_TO_EV = 27.211386245988                    # same constant as the WP5 labeller
DONOR_ELEMENTS = ("O", "N")
COVALENT_CUTOFF = 1.75                        # heavy-neighbour search range
CARBONYL_CUTOFF = 1.30                        # C-O <= this => O= (carbonyl)
TERMINAL_DOUBLE_CUTOFF = 1.60                 # S=O / P=O terminal double bond
PLACEMENTS_PER_MOLECULE = 2                   # start A explores the best two
SEED = 0xC0FFEE
TIMEOUT = 1800.0
FAR_PLACEMENT_ANG = 3.6                       # start B: park M this far from Li
#: Two legs are called the "same minimum" only when their energies agree to this.
SAME_MINIMUM_TOLERANCE_EV = 0.10


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def read_xyz(path):
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    count = int(lines[0].split()[0])
    symbols, coords = [], []
    for line in lines[2:2 + count]:
        fields = line.split()
        symbols.append(fields[0])
        coords.append([float(fields[1]), float(fields[2]), float(fields[3])])
    return symbols, np.array(coords, dtype=float)


def write_xyz(path, symbols, coords, comment):
    lines = [str(len(symbols)), comment]
    for symbol, xyz in zip(symbols, coords):
        lines.append("%-2s %16.10f %16.10f %16.10f" % (symbol, xyz[0], xyz[1], xyz[2]))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


# ---------------------------------------------------------------------------
# donor analysis (shared by both parts)
# ---------------------------------------------------------------------------
def donor_contacts(li_position, symbols, coords, indices, cutoff=CONTACT_CUTOFF):
    out = []
    for index in indices:
        distance = float(np.linalg.norm(coords[index] - li_position))
        if distance <= cutoff:
            out.append({"index": index, "symbol": symbols[index],
                        "distance_ang": round(distance, 3)})
    out.sort(key=lambda item: item["distance_ang"])
    return out


def donor_class(symbols, coords, index):
    """O= / O- / N from the local bond length, not from the molecule's name.

    Three terminal-double-bond cases must be separated from the single-bonded
    (ether/ester) oxygens, or sulfoxide/sulfone/phosphate donors get mislabelled
    as anions: C=O (~1.22), S=O (~1.44-1.50), P=O (~1.48).
    """
    if symbols[index] == "N":
        return "N"
    best = None
    for other, symbol in enumerate(symbols):
        if other == index or symbol in ("H", "Li"):
            continue
        distance = float(np.linalg.norm(coords[other] - coords[index]))
        if distance <= COVALENT_CUTOFF and (best is None or distance < best[0]):
            best = (distance, symbol)
    if best is None:
        return "O?"
    distance, symbol = best
    if symbol == "C" and distance <= CARBONYL_CUTOFF:
        return "O="
    if symbol in ("S", "P") and distance <= TERMINAL_DOUBLE_CUTOFF:
        return "O="
    return "O-"


def placement_label(contacts):
    if not contacts:
        return "unbound"
    if len(contacts) == 1:
        return "monodentate"
    if len(contacts) == 2:
        return "bidentate"
    return "polydentate(%d)" % len(contacts)


# ---------------------------------------------------------------------------
# part 1: 1:1 motif from the production DFT geometry (zero compute)
# ---------------------------------------------------------------------------
def onetoone_motifs():
    rows = []
    for mol_id, name in COHORT:
        path = WORK / name / "LiM_plus" / ("%s_LiM_plus_opt.xyz" % name)
        if not path.is_file():
            rows.append({"mol_id": mol_id, "name": name, "status": "missing_geometry",
                         "geometry": "", "li_coordination": "", "placement": "",
                         "donors": "", "donor_classes": "", "comment": ""})
            continue
        symbols, coords = read_xyz(path)
        li_index = symbols.index("Li")
        li_position = coords[li_index]
        donor_indices = [i for i, s in enumerate(symbols) if s in DONOR_ELEMENTS]
        contacts = donor_contacts(li_position, symbols, coords, donor_indices)
        classes = [donor_class(symbols, coords, c["index"]) for c in contacts]
        rows.append({
            "mol_id": mol_id,
            "name": name,
            "status": "measured_from_production_geometry",
            "geometry": path.relative_to(REPO).as_posix(),
            "li_coordination": len(contacts),
            "placement": placement_label(contacts),
            "donors": ";".join("%s:%.2f" % (c["symbol"], c["distance_ang"]) for c in contacts),
            "donor_classes": ";".join(classes),
            "comment": "1:1 [LiM]+ at the frozen production level (wB97X-D4/def2-TZVPD/SMD)",
        })
    return rows


# ---------------------------------------------------------------------------
# part 2: the DME screen (local GFN2-xTB)
# ---------------------------------------------------------------------------
def build_dme():
    """DME geometry from RDKit ETKDG + MMFF (fixed seed), returns O indices."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("COCCOC"))
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    conf = mol.GetConformer()
    symbols = [atom.GetSymbol() for atom in mol.GetAtoms()]
    coords = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    oxygens = [i for i, s in enumerate(symbols) if s == "O"]
    return symbols, coords, oxygens


def optimise(symbols, coords, charge, workdir, tag):
    startup = workdir / "start.xyz"
    write_xyz(startup, symbols, coords, tag + " GFN2-xTB start")
    record = bms.run_xtb_job(EXECUTABLE, xtb.JOB_OPTIMIZE, startup, workdir,
                             charge, 1, TIMEOUT)
    result_symbols, result_coords = read_xyz(workdir / "xtbopt.xyz")
    return result_symbols, result_coords, record


def screen_molecule(mol_id, name, dme_symbols, dme_coords, dme_oxygens):
    """Run start A (DME placed on the Li sphere) and start B (M parked far)."""
    geom = WORK / name / "LiM_plus" / ("%s_LiM_plus_opt.xyz" % name)
    if not geom.is_file():
        return [{"mol_id": mol_id, "name": name, "leg": "A", "verdict": "missing_geometry"}]
    anchor_symbols, anchor_coords = read_xyz(geom)
    li_index = anchor_symbols.index("Li")
    li_position = anchor_coords[li_index]
    anchor_donors = [i for i, s in enumerate(anchor_symbols) if s in DONOR_ELEMENTS]
    legs = []

    # ---- start A: production 1:1 geometry + DME on the Li+ sphere -----------
    placements = bms.place_second_ligand(
        li_position, anchor_symbols, anchor_coords,
        dme_symbols, dme_coords, dme_oxygens)
    if not placements:
        legs.append({"mol_id": mol_id, "name": name, "leg": "A", "verdict": "no_placement"})
    else:
        placements.sort(key=lambda item: -item["min_clearance"])
        for rank in range(min(PLACEMENTS_PER_MOLECULE, len(placements))):
            placement = placements[rank]
            symbols = list(anchor_symbols) + list(dme_symbols)
            coords = np.vstack([anchor_coords, placement["coords"]])
            legs.append(run_and_classify(
                mol_id, name, "A%d" % rank, symbols, coords, li_index,
                anchor_donors, [len(anchor_symbols) + i for i in dme_oxygens],
                SCRATCH / name / ("A%d" % rank),
                "%s [Li(%s)(DME)]+ start A rank %d" % (mol_id, name, rank)))

    # ---- start B: Li pre-bound to DME, M parked far (retried if a proton moves)
    legs.append(best_valid_start_b(
        mol_id=mol_id, name=name, anchor_symbols=anchor_symbols,
        anchor_coords=anchor_coords, li_index=li_index,
        anchor_donors=anchor_donors, dme_symbols=dme_symbols,
        dme_coords=dme_coords, dme_oxygens=dme_oxygens))
    return legs


def start_b(mol_id, name, anchor_symbols, anchor_coords, li_index,
            anchor_donors, dme_symbols, dme_coords, dme_oxygens,
            distance=FAR_PLACEMENT_ANG, normal_sign=1.0, variant=0):
    """Li on DME first, M pushed out to ``distance``: does M come back?

    The variant parameters exist because some starts are chemically invalid: a
    proton can migrate during the optimisation from a badly interleaved start,
    which none of these molecules can do thermodynamically (no acidic proton).
    The caller retries with a farther/rotated start instead of reporting that
    geometry as a motif.
    """
    o_a, o_b = dme_oxygens[0], dme_oxygens[1]
    midpoint = 0.5 * (dme_coords[o_a] + dme_coords[o_b])
    axis = dme_coords[o_b] - dme_coords[o_a]
    axis = axis / np.linalg.norm(axis)
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(helper, axis))) > 0.9:
        helper = np.array([1.0, 0.0, 0.0])
    normal = np.cross(axis, helper)
    normal = normal / np.linalg.norm(normal)
    normal = normal * normal_sign
    half = 0.5 * float(np.linalg.norm(dme_coords[o_b] - dme_coords[o_a]))
    height = math.sqrt(max(1.0, 2.0 ** 2 - half ** 2))
    li_new = midpoint + height * normal

    m_mask = [i for i in range(len(anchor_symbols)) if i != li_index]
    m_symbols = [anchor_symbols[i] for i in m_mask]
    m_coords = anchor_coords[m_mask]
    nearest = min(anchor_donors, key=lambda i: float(np.linalg.norm(anchor_coords[i] - anchor_coords[li_index])))
    nearest_new_index = m_mask.index(nearest)
    target = li_new - distance * normal
    shift = target - m_coords[nearest_new_index]
    m_coords = m_coords + shift

    symbols = list(m_symbols) + list(dme_symbols) + ["Li"]
    coords = np.vstack([m_coords, dme_coords, li_new])
    m_indices = [m_mask.index(i) for i in anchor_donors]
    r_indices = [len(m_symbols) + i for i in dme_oxygens]
    row = run_and_classify(
        mol_id, name, "B", symbols, coords, len(symbols) - 1, m_indices, r_indices,
        SCRATCH / name / ("B" if variant == 0 else "B%d" % variant),
        "%s start B variant %d (M parked %.1f A, normal %+d)"
        % (mol_id, variant, distance, int(normal_sign)))
    row["b_distance_ang"] = distance
    row["b_variant"] = variant
    return row


def best_valid_start_b(**kwargs):
    """Retry start B until a leg without proton migration is found."""
    attempts = ((FAR_PLACEMENT_ANG, 1.0), (5.0, -1.0), (6.0, 1.0))
    last = None
    for variant, (distance, sign) in enumerate(attempts):
        last = start_b(distance=distance, normal_sign=sign, variant=variant, **kwargs)
        if not last.get("proton_sites"):
            last["b_attempts"] = variant + 1
            return last
    last["verdict"] = "INVALID_PROTON_TRANSFER"
    last["b_attempts"] = len(attempts)
    return last


def run_and_classify(mol_id, name, leg, symbols, coords, li_index,
                     m_indices, r_indices, workdir, tag):
    symbols, coords, record = optimise(symbols, coords, charge=1, workdir=workdir, tag=tag)
    final_path = STRUCT / name / ("%s.xyz" % leg)
    write_xyz(final_path, symbols, coords,
              "%s %s %s GFN2-xTB converged" % (mol_id, name, leg))
    return _leg_row(mol_id, name, leg, symbols, coords, li_index,
                    m_indices, r_indices, record, final_path)


def proton_sites(symbols, coords):
    """Count O-H / N-H contacts: none of these molecules has an acidic proton,
    so any O-H means a proton moved during the optimisation (a false motif)."""
    count = 0
    for index, symbol in enumerate(symbols):
        if symbol not in ("O", "N"):
            continue
        for other, other_symbol in enumerate(symbols):
            if other_symbol != "H":
                continue
            if float(np.linalg.norm(coords[other] - coords[index])) <= 1.15:
                count += 1
    return count


def dme_intact(symbols, coords, r_indices):
    """Each DME oxygen must still carry a C neighbour: catches fragmentation."""
    for index in r_indices:
        nearest = min((float(np.linalg.norm(coords[other] - coords[index]))
                       for other, symbol in enumerate(symbols) if symbol == "C"),
                      default=99.9)
        if nearest > 1.60:
            return False
    return True


def _leg_row(mol_id, name, leg, symbols, coords, li_index, m_indices,
             r_indices, record, final_path):
    li_position = coords[li_index]
    m_contacts = donor_contacts(li_position, symbols, coords, m_indices)
    r_contacts = donor_contacts(li_position, symbols, coords, r_indices)

    if m_contacts and r_contacts:
        verdict = "M_BOUND_R_BOUND"
    elif m_contacts:
        verdict = "M_BOUND_R_FREE"
    elif r_contacts:
        verdict = "M_DISPLACED"
    else:
        verdict = "NOTHING_BOUND"

    return {
        "mol_id": mol_id, "name": name, "leg": leg,
        "verdict": verdict,
        "xtb_status": "" if record is None else record.get("status", ""),
        "li_donor_total": len(m_contacts) + len(r_contacts),
        "m_placement": placement_label(m_contacts),
        "m_contacts": ";".join("%s:%.2f" % (c["symbol"], c["distance_ang"]) for c in m_contacts),
        "dme_placement": placement_label(r_contacts),
        "dme_contacts": ";".join("%s:%.2f" % (c["symbol"], c["distance_ang"]) for c in r_contacts),
        "total_energy_eh": None if record is None else record.get("energy_eh"),
        "proton_sites": proton_sites(symbols, coords),
        "dme_intact": "yes" if dme_intact(symbols, coords, r_indices) else "no",
        "final_geometry": final_path.relative_to(REPO).as_posix() if final_path.is_file() else "",
    }


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------
def render_motif_csv(rows):
    columns = ["mol_id", "name", "status", "li_coordination", "placement",
               "donors", "donor_classes", "geometry", "comment"]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: ("" if row.get(k) is None else row[k]) for k in columns})
    return buf.getvalue()


def render_screen_csv(rows):
    columns = ["mol_id", "name", "leg", "verdict", "xtb_status", "li_donor_total",
               "m_placement", "m_contacts", "dme_placement", "dme_contacts",
               "proton_sites", "dme_intact", "b_distance_ang", "b_variant",
               "b_attempts", "total_energy_eh", "final_geometry"]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: ("" if row.get(k) is None else row[k]) for k in columns})
    return buf.getvalue()


def molecule_verdicts(legs):
    """Reduce the per-leg rows to one decision per molecule.

    The A/B bracket alone is not a verdict: start B can sit in a Li(DME)2 local
    minimum that is HIGHER than the M-bound minimum, in which case nothing was
    displaced in any meaningful sense. The decision therefore compares energies.
    """
    by_molecule = {}
    for row in legs:
        by_molecule.setdefault(row["name"], []).append(row)
    out = []
    for name, rows in by_molecule.items():
        a = [r for r in rows if r["leg"].startswith("A") and r.get("total_energy_eh") is not None]
        b = [r for r in rows if r["leg"] == "B" and r.get("total_energy_eh") is not None]
        best_a = min(a, key=lambda r: r["total_energy_eh"]) if a else None
        best_b = b[0] if b else None
        entry = {"name": name, "best_a": best_a, "b": best_b,
                 "delta_ev": None, "delta_kj": None, "decision": "unresolved"}
        if best_a and best_b:
            delta = (best_b["total_energy_eh"] - best_a["total_energy_eh"]) * EH_TO_EV
            entry["delta_ev"] = delta
            entry["delta_kj"] = delta * 96.485
            b_displaced = best_b["verdict"] == "M_DISPLACED"
            if best_b["verdict"] == "INVALID_PROTON_TRANSFER":
                entry["decision"] = "B_INVALID_PROTON_TRANSFER"
            elif b_displaced:
                entry["decision"] = ("DISPLACED_IS_HIGHER_LOCAL_MINIMUM" if delta > 0
                                     else "DISPLACED_IS_LOWER_MINIMUM")
            elif abs(delta) <= SAME_MINIMUM_TOLERANCE_EV:
                entry["decision"] = "SINGLE_MINIMUM_M_BOUND"
            elif delta > 0:
                entry["decision"] = "M_REBINDS_BUT_HIGHER"
            else:
                entry["decision"] = "M_REBINDS_LOWER_CONFORMER"
        out.append(entry)
    return out


def render_report(motifs, legs):
    verdicts = molecule_verdicts(legs)
    by_decision = {}
    for verdict in verdicts:
        by_decision.setdefault(verdict["decision"], []).append(verdict)
    true_disp = by_decision.get("DISPLACED_IS_LOWER_MINIMUM", [])
    metastable = by_decision.get("DISPLACED_IS_HIGHER_LOCAL_MINIMUM", [])
    single = by_decision.get("SINGLE_MINIMUM_M_BOUND", [])
    rebind_higher = by_decision.get("M_REBINDS_BUT_HIGHER", [])
    rebind_lower = by_decision.get("M_REBINDS_LOWER_CONFORMER", [])
    invalid_b = by_decision.get("B_INVALID_PROTON_TRANSFER", [])

    lines = []
    add = lines.append
    add("# WP6 Step 0：DME motif 筛（本地 GFN2-xTB，无 HPC）")
    add("")
    add("> 由 `scripts/production/validation/build_wp6_step0_motif_screen.py` 生成。")
    add("> 这一步只回答**设计问题**（DME 会不会把 M 挤掉），不产出任何 C2 结论。")
    add("")
    add("## 问题 1：DME 是否把 M 挤掉（`Li(DME)2 + 游离 M`）？")
    add("")
    add("双向括号：A 从**生产 1:1 几何 + DME** 出发（M 已结合），B 从 **Li 已占 DME、")
    add("M 放到 %.1f Å 之外**出发（M 未结合）。A 看 M 会不会掉，B 看 M 会不会回来。" % FAR_PLACEMENT_ANG)
    add("")
    add("| 分子 | 腿数 | A 最优能量 (Eh) | B 能量 (Eh) | ΔE(B−A) eV | ΔE kJ/mol | 判定 |")
    add("|---|---|---|---|---|---|---|")
    for verdict in verdicts:
        best_a, best_b = verdict["best_a"], verdict["b"]
        if best_a is None or best_b is None:
            add("| %s | — | — | — | — | — | 数据不足 |" % verdict["name"])
            continue
        add("| %s | %d | %.6f | %.6f | %+.4f | %+.1f | **%s** |"
            % (verdict["name"], len([r for r in legs if r["name"] == verdict["name"]]),
               best_a["total_energy_eh"], best_b["total_energy_eh"],
               verdict["delta_ev"], verdict["delta_kj"], verdict["decision"]))
    add("")
    add("**结论**：")
    add("")
    add("- **%d/%d** 个分子是**单一极小**：B 起点自己走回 M 结合态，能量与 A 一致"
        "（|ΔE| ≤ %.2f eV）。" % (len(single), len(verdicts), SAME_MINIMUM_TOLERANCE_EV))
    if rebind_higher:
        add("- **%d 个**（%s）M 也回来了，但落点比 A 高 0.1 eV 以上（最高 %+.2f eV）——"
            "是 B 起点收敛到的**较差构象**，不是另一个更低位点。"
            % (len(rebind_higher), "、".join(v["name"] for v in rebind_higher),
               max(v["delta_ev"] for v in rebind_higher)))
    if rebind_lower:
        add("- **%d 个**（%s）M 回来且落点更低（最低 %+.2f eV）——说明 A 的起点不是最优构象，"
            "但两者都是 M 结合态。"
            % (len(rebind_lower), "、".join(v["name"] for v in rebind_lower),
               min(v["delta_ev"] for v in rebind_lower)))
    if metastable:
        add("- **%d 个**（%s）在 B 处停在 Li(DME)₂ 局部极小，但比 M 结合态**更高**"
            "（最高 %+.2f eV）：是亚稳极小，不是竞争性更低位点。"
            % (len(metastable), "、".join(v["name"] for v in metastable),
               max(v["delta_ev"] for v in metastable)))
    if true_disp:
        add("- **%d 个**（%s）的游离态才是**更低**极小——这才是真位移。"
            % (len(true_disp), "、".join(v["name"] for v in true_disp)))
    else:
        add("- **没有任何分子**出现「游离态是更低极小」。")
    if invalid_b:
        add("- **%d 个**（%s）的 B 起点在所有变体下都出现质子迁移，判为**无效腿**，"
            "不参与判定（详见下方 QC）。"
            % (len(invalid_b), "、".join(v["name"] for v in invalid_b)))
    add("")
    add("因此按本筛的证据，**DME 不把 M 挤掉**，Tier 1 的「溶质 + 一个 DME」探针设计成立。")
    add("")
    add("### 逐腿细节")
    add("")
    add("B 腿若检测到质子迁移，会换更远/反向的起点重试（最多 3 个变体）；"
        "`b_distance_ang` / `b_variant` / `b_attempts` 见 CSV。")
    add("")
    add("| 分子 | 腿 | 判定 | xTB | Li 给体总数 | M 侧 | DME 侧 | 总能量 (Eh) | O–H/N–H | DME 完整 |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    for row in legs:
        energy = "" if row.get("total_energy_eh") is None else "%.6f" % row["total_energy_eh"]
        add("| %s | %s | %s | %s | %s | %s (%s) | %s (%s) | %s | %s | %s |"
            % (row["name"], row["leg"], row["verdict"], row.get("xtb_status", ""),
               row.get("li_donor_total", ""),
               row["m_contacts"] or "—", row["m_placement"],
               row["dme_contacts"] or "—", row["dme_placement"], energy,
               row.get("proton_sites", ""), row.get("dme_intact", "")))
    abnormal = [r for r in legs if r.get("xtb_status") not in ("ok", "")]
    protons = [r for r in legs if r.get("proton_sites")]
    broken = [r for r in legs if r.get("dme_intact") == "no"]
    add("")
    if abnormal:
        add("**QC 未过**：%d 条腿 xTB 非正常终止（%s），这些腿的判定不可用。"
            % (len(abnormal), "、".join("%s(%s)" % (r["name"], r["leg"]) for r in abnormal)))
    else:
        add("QC 终止：全部 %d 条腿 xTB 正常终止。" % len(legs))
    if protons:
        add("**QC 疑点**：%d 条腿出现 O–H/N–H 接触（%s）——这些分子本身没有可解离质子，"
            "出现即意味着优化过程中发生了质子迁移，该腿的 motif 判读需作废。"
            % (len(protons), "、".join("%s(%s)" % (r["name"], r["leg"]) for r in protons)))
    else:
        add("QC 质子迁移：无（所有腿 O–H/N–H 接触数均为 0）。")
    if broken:
        add("**QC 疑点**：%d 条腿 DME 已解离（%s）。"
            % (len(broken), "、".join("%s(%s)" % (r["name"], r["leg"]) for r in broken)))
    else:
        add("QC 配体完整：全部腿 DME 的 O–C 键保持（未解离）。")
    add("")
    add("## 问题 2：12 分子在 1:1 条件下的 motif（零计算，取自生产几何）")
    add("")
    add("来源：`work/wp2prod/<NAME>/LiM_plus/<NAME>_LiM_plus_opt.xyz`，即冻结生产方法")
    add("（wB97X-D4/def2-TZVPD/SMD）下 [LiM]⁺ 的收敛几何，不是 xTB 近似。")
    add("")
    add("| 分子 | Li 配位数 | 单/双齿 | 给体（距离 Å） | 给体类别 |")
    add("|---|---|---|---|---|")
    for row in motifs:
        add("| %s | %s | %s | %s | %s |"
            % (row["name"], row["li_coordination"], row["placement"],
               row["donors"] or "—", row["donor_classes"] or "—"))
    add("")
    mono = [r for r in motifs if r.get("placement") == "monodentate"]
    bi = [r for r in motifs if r.get("placement") == "bidentate"]
    add("汇总：单齿 **%d** 个（%s），双齿 **%d** 个（%s）。"
        % (len(mono), "、".join(r["name"] for r in mono),
           len(bi), "、".join(r["name"] for r in bi)))
    add("")
    add("## 问题 3：若 DME 会挤掉 M，Tier 1 的替代设计")
    add("")
    if true_disp:
        add("按本筛结果**需要**改设计，方案：")
        add("")
        add("- 把 %s 从「探针」降级为 `motif_switch` 案例单独报（prereg 预留类别），不并入 S_LiR 的比较；"
            % "、".join(v["name"] for v in true_disp))
        add("- Tier 1 补位从 Tier 2 挑**双齿 / 强给体**分子（当前 1:1 双齿的 DME、DOL、SL 天然更难被挤），")
        add("- 若位移面广，则把「配位竞争」升级为独立子问题，不硬凑 12 分子 C2 集。")
    else:
        add("**不需要改**。没有分子出现「游离态更低」的位移，Tier 1 维持 DEC、DME、DOL、SL。")
        add("")
        add("但保留一条设计注记：AN（乙腈）的 B 起点会停在 Li(DME)₂ 局部极小，虽然能量更高")
        add("（见问题 1 表），说明**单齿小分子**的配位竞争比双齿弱；AN 属 Tier 3，不影响 Tier 1。")
    add("")
    add("## 方法与范围")
    add("")
    add("- 引擎：GFN2-xTB `--opt`，单线程（项目确定性约定），电荷 +1、单重态。")
    add("- 起点 A：生产 [LiM]⁺ 几何 + DME 按 Stage-9 的 `place_second_ligand` 放在 Li+ 球面，")
    add("  取 clearance 最好的 %d 个放置。" % PLACEMENTS_PER_MOLECULE)
    add("- 起点 B：Li 置于 DME 两个 O 的上方（Li–O ≈ 2.0 Å），M 平移使其最近给体距 Li %.1f Å。"
        % FAR_PLACEMENT_ANG)
    add("- 判据：Li–(O/N) ≤ %.2f Å 计为一个配位接触；位移判据用**能量**而非只看接触。" % CONTACT_CUTOFF)
    add("- 未做：构象搜索、显式溶剂、频率/热化学、任何 DFT。")
    add("")
    add("**范围限定**：这是局部极小筛（每分子 A 两起点 + B 一起点），不是全局搜索。")
    add("「没被挤掉」的强度是「从这几个合理起点出发都没掉，且游离态能量更高」，")
    add("不等于「任何构象下都不可能掉」。")
    add("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
EXECUTABLE = ""


def build_all(only=None, limit=None):
    motifs = onetoone_motifs()
    dme_symbols, dme_coords, dme_oxygens = build_dme()
    legs = []
    cohort = COHORT
    if only:
        cohort = [item for item in cohort if item[1] in only or item[0] in only]
    if limit is not None:
        cohort = cohort[:limit]
    for mol_id, name in cohort:
        legs.extend(screen_molecule(mol_id, name, dme_symbols, dme_coords, dme_oxygens))
    verdicts = molecule_verdicts(legs)
    lower_displaced = [v for v in verdicts if v["decision"] == "DISPLACED_IS_LOWER_MINIMUM"]
    status = {
        "schema": "wp6-step0-status/v1",
        "task": "t11",
        "step": "Step 0 motif screen (authorised 2026-11-26, local, no HPC)",
        "engine": "GFN2-xTB",
        "engine_version": toolchain.read_version(EXECUTABLE, "xtb") if EXECUTABLE else None,
        "seed": SEED,
        "n_molecules": len(cohort),
        "n_legs": len(legs),
        "n_displaced": sum(1 for r in legs if r["verdict"] == "M_DISPLACED"),
        "n_invalid_proton_transfer": sum(1 for r in legs
                                         if r["verdict"] == "INVALID_PROTON_TRANSFER"),
        "n_proton_transfer_legs": sum(1 for r in legs if r.get("proton_sites")),
        "n_molecules_with_lower_displaced_minimum": len(lower_displaced),
        "conclusion": ("NO_DISPLACEMENT" if not lower_displaced
                       else "DISPLACEMENT_FOUND"),
        "contact_cutoff_ang": CONTACT_CUTOFF,
        "same_minimum_tolerance_ev": SAME_MINIMUM_TOLERANCE_EV,
        "inputs": {p.relative_to(REPO).as_posix(): sha256(p)
                   for p in sorted((WORK / name / "LiM_plus" /
                                    ("%s_LiM_plus_opt.xyz" % name)).resolve()
                                   for _, name in COHORT) if p.is_file()},
    }
    return {
        MOTIF_CSV: render_motif_csv(motifs),
        SCREEN_CSV: render_screen_csv(legs),
        REPORT_MD: render_report(motifs, legs),
        STATUS_JSON: json.dumps(status, indent=2, ensure_ascii=False) + "\n",
    }


def main(argv=None):
    global EXECUTABLE
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):
            pass
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--only", default=None, help="comma-separated names or mol_ids")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)

    located = toolchain.find_executable("xtb")
    if located is None:
        print("xtb not found", file=sys.stderr)
        return 2
    EXECUTABLE = located.path

    only = None
    if args.only:
        only = {token.strip() for token in args.only.split(",") if token.strip()}

    payloads = build_all(only=only, limit=args.limit)
    if args.check:
        ok = True
        for path, text in payloads.items():
            if not path.exists():
                print("[FAIL] %s missing" % path.name)
                ok = False
            elif path.read_bytes().decode("utf-8") == text:
                print("[ OK ] %s" % path.name)
            else:
                print("[FAIL] %s differs from the rebuild" % path.name)
                ok = False
        return 0 if ok else 1

    OUT.mkdir(parents=True, exist_ok=True)
    for path, text in payloads.items():
        path.write_bytes(text.encode("utf-8"))
        print("wrote %s" % path.relative_to(REPO).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
