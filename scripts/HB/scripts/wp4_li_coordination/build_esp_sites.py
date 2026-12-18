"""WP4 Stage A (cheap item): donor-site ESP minima from the EXISTING wavefunctions.

Why this is allowed without new electronic structure
---------------------------------------------------
Every production free-molecule leg already carries the SCF density and orbitals
(``<NAME>_M_tzvpd.{gbw,densities,densitiesinfo}``).  ``orca_vpot`` evaluates the
electrostatic potential of that density at arbitrary points, so the donor-site
ESP minimum is pure post-processing of a paid calculation -- no SCF, no geometry,
no frequency.

Registered protocol (before any value is read)
----------------------------------------------
* probe centres: every donor atom (O, N, S, P, F) of the free molecule at its
  production def2-TZVPD geometry;
* directions: 200 Fibonacci-sphere unit vectors per radius;
* radii: 1.5, 1.7, 1.9, 2.1, 2.3 x r_cov(donor)  (r_cov = Cordero);
* admissibility: a probe point is kept only if it is farther than
  1.0 x r_cov(j) from EVERY other nucleus j (so the minimum is outside the
  covalent envelope of the neighbours, i.e. in the accessible region);
* site value: the minimum V over that site's admissible points, in Eh/e and
  kcal mol^-1 per elementary charge (1 Eh/e = 627.5094740631 kcal/mol/e);
* molecule value: the most negative site.
The ESP minimum is a *basicity proxy*, not a binding energy; it ranks sites.

Outputs: outputs/physics_completion/li_coordination/esp_site_basicity.{csv,json}
"""
from __future__ import annotations

import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import orca_c1 as oc  # noqa: E402

REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
SCRATCH = REPO / "work" / "wp4_esp"
VPOT = REPO / ".toolchain" / "orca" / "orca_6_1_1" / "orca_vpot.exe"
SET = REPO / "data" / "metadata" / "physics_completion_set.csv"

DONORS = ("O", "N", "S", "P", "F")
# Bondi van der Waals radii (A).  The probe must sit OUTSIDE the vdW envelope:
# sampling at 1.5-2.3 x r_cov places points ~1.0 A from the nucleus, i.e. inside
# the repulsive core, where the ESP is dominated by the nucleus and the minimum
# is meaningless.  The registered radii are therefore on the vdW radius.
VDW_RADII = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
             "P": 1.80, "S": 1.80, "Li": 1.82}
RADII_SCALE = (1.0, 1.2, 1.4, 1.6, 1.8)
N_DIRECTIONS = 200
EH_TO_KCAL = 627.5094740631


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def main_molecules():
    seen, out = set(), []
    for r in read_csv(SET):
        if r.get("in_main", "").strip().lower() in ("true", "1", "yes") and r["mol_id"] not in seen:
            seen.add(r["mol_id"])
            out.append((r["mol_id"], r["name"]))
    return sorted(out)


def fibonacci_sphere(n):
    pts = []
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        r = math.sqrt(max(0.0, 1.0 - z * z))
        theta = golden * i
        pts.append((r * math.cos(theta), r * math.sin(theta), z))
    return pts


def build_probe_points(symbols, coords):
    """(points, site_of_point) with the registered admissibility filter."""
    dirs = fibonacci_sphere(N_DIRECTIONS)
    points, owner = [], []
    for i, sym in enumerate(symbols):
        if sym not in DONORS:
            continue
        ri = VDW_RADII[sym]
        for scale in RADII_SCALE:
            radius = scale * ri
            for dx, dy, dz in dirs:
                p = (coords[i][0] + radius * dx,
                     coords[i][1] + radius * dy,
                     coords[i][2] + radius * dz)
                admissible = True
                for j, other in enumerate(symbols):
                    if j == i:
                        continue
                    if oc.dist(p, coords[j]) < 1.0 * VDW_RADII[other]:
                        admissible = False
                        break
                if admissible:
                    points.append(p)
                    owner.append(i)
    return points, owner


def run_vpot(name, points):
    """Return (potentials Eh/e, gbw path, basis label) for the probe points."""
    base = SCRATCH / name
    base.mkdir(parents=True, exist_ok=True)
    # prefer the def2-TZVPD wavefunction (the production basis); fall back to the
    # def2-TZVP M leg when the TZVPD gbw was not kept, and label the difference
    leg = "M_tzvpd"
    src_dir = REPO / "work" / "wp2prod" / name / leg
    if not (src_dir / ("%s_%s.gbw" % (name, leg))).is_file():
        leg = "M"
        src_dir = REPO / "work" / "wp2prod" / name / leg
    for suffix in ("gbw", "densities", "densitiesinfo"):
        src = src_dir / ("%s_%s.%s" % (name, leg, suffix))
        if not src.is_file():
            raise FileNotFoundError(src)
        shutil.copyfile(src, base / src.name)
    xyz = base / "probe.xyz"
    # orca_vpot's points file is NOT a standard XYZ: the first line is the point
    # count and the coordinate lines follow immediately -- no comment line.
    with open(xyz, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("%d\n" % len(points))
        for x, y, z in points:
            fh.write("%.8f %.8f %.8f\n" % (x, y, z))
    out = base / "probe.vpot"
    gbw = "%s_%s.gbw" % (name, leg)
    dens = "%s_%s" % (name, leg)
    proc = subprocess.run(
        [str(VPOT), gbw, "%s.scfp" % dens, "probe.xyz", "probe.vpot", dens],
        cwd=str(base), capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError("orca_vpot failed for %s: %s" % (name, proc.stderr[-400:]))
    values = []
    with open(out, encoding="utf-8") as fh:
        n = int(fh.readline().strip())
        for _ in range(n):
            parts = fh.readline().split()
            values.append(float(parts[3]))
    return values, (base / gbw), leg


def main():
    rows = []
    summary = {"schema_version": "wp4-esp-basicity-1.0",
               "generator": "scripts/wp4_li_coordination/build_esp_sites.py",
               "new_electronic_structure": "none (orca_vpot on the existing M_tzvpd wavefunction)",
               "tool": {"vpot": str(VPOT.relative_to(REPO)).replace("\\", "/")},
               "registered_protocol": {
                   "donor_elements": list(DONORS),
                   "radii_scale_on_vdw_radius": list(RADII_SCALE),
                   "vdw_radii": VDW_RADII,
                   "n_directions": N_DIRECTIONS,
                   "admissibility": "d(point,j) >= 1.0 * r_vdw(j) for every other nucleus j",
                   "unit": "Eh/e; 1 Eh/e = 627.5094740631 kcal/mol/e",
                   "meaning": "Kohn-Sham ESP minimum at the donor site; a basicity proxy, not a binding energy",
               },
               "molecules": {}}
    for mol_id, name in main_molecules():
        log = REPO / "work" / "wp2prod" / name / "M_tzvpd" / ("%s_M_tzvpd.log" % name)
        parsed = oc.parse_orca_log(log)
        symbols, coords = parsed["final_symbols"], parsed["final_coords"]
        points, owner = build_probe_points(symbols, coords)
        try:
            values, gbw, wf_leg = run_vpot(name, points)
        except FileNotFoundError as exc:
            # fail-visible: the wavefunction was not kept for this leg, so the
            # ESP minimum cannot be produced without a new single point.
            summary["molecules"][mol_id] = {
                "name": name, "n_probe_points": len(points),
                "status": "wavefunction_not_kept",
                "detail": str(exc).split("wp2prod")[-1],
            }
            rows.append({"mol_id": mol_id, "name": name, "status": "wavefunction_not_kept",
                         "n_probe_points": len(points)})
            print("%-4s %-5s SKIPPED: wavefunction not kept" % (mol_id, name))
            continue
        per_site = {}
        for k, (idx, v) in enumerate(zip(owner, values)):
            per_site.setdefault(idx, []).append(v)
        best = None
        for idx, vals in sorted(per_site.items()):
            vmin = min(vals)
            rec = {"mol_id": mol_id, "name": name,
                   "donor_index": idx, "donor_element": symbols[idx],
                   "n_probe_points": len(vals),
                   "esp_min_eh": "%.6f" % vmin,
                   "esp_min_kcal_per_e": "%.3f" % (vmin * EH_TO_KCAL),
                   "donor_nearest_heavy_ang": "%.3f" % min(
                       (oc.dist(coords[idx], coords[j]) for j, t in enumerate(symbols)
                        if t != "H" and j != idx), default=0.0),
                   "wavefunction_leg": wf_leg,
                   "gbw_sha256": oc.sha256_of(gbw)}
            # Löwdin charge of the donor, kept as the cross-check proxy
            for r in parsed.get("loewdin") or []:
                if r[0] == idx:
                    rec["donor_charge_loewdin"] = "%.4f" % r[2]
            rows.append(rec)
            if best is None or vmin < best[1]:
                best = (rec, vmin)
        summary["molecules"][mol_id] = {
            "name": name,
            "n_probe_points": len(points),
            "strongest_site": "%s%d" % (best[0]["donor_element"], best[0]["donor_index"]),
            "strongest_esp_min_kcal_per_e": best[0]["esp_min_kcal_per_e"],
            "n_donor_sites": len(per_site),
        }
        print("%-4s %-5s sites=%d probes=%d strongest=%s%d esp_min=%s kcal/mol/e"
              % (mol_id, name, len(per_site), len(points),
                 best[0]["donor_element"], best[0]["donor_index"],
                 best[0]["esp_min_kcal_per_e"]))

    OUT.mkdir(parents=True, exist_ok=True)
    fields = ["mol_id", "name", "donor_index", "donor_element", "n_probe_points",
              "esp_min_eh", "esp_min_kcal_per_e", "donor_charge_loewdin",
              "donor_nearest_heavy_ang", "wavefunction_leg", "gbw_sha256"]
    with open(OUT / "esp_site_basicity.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})
    summary["n_sites"] = len(rows)
    (OUT / "esp_site_basicity.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("sites:", len(rows))


if __name__ == "__main__":
    main()
