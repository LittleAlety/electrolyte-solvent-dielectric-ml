"""Reader for the C1 (Li-coordinated) ORCA legs -- WP4 evidence layer.

Why this module exists
----------------------
WP4 must record, per Li leg, the quantities the plan makes mandatory
(v3.0 §8.3): fragment charge/spin, Li-donor contacts, frontier orbital
composition, connectivity changes and the possibility of a dissociated
optimum.  The frozen tables already carry some of them, but a label whose
provenance is ``derived table`` cannot be audited when the question is
"is this really a Li-centred redox?".  This reader re-derives the raw
numbers from the ORCA logs/geometries so every WP4 claim has a log line
or a coordinate file behind it.

Nothing here runs electronic structure; it only reads finished legs.

Bond perception thresholds (registered BEFORE looking at any result;
the project's own Li contact rule is ``li_contact_a = 3.0`` A in
``outputs/physics_completion/state_identity/thresholds.json``):

  * Li donor contact  : d(Li, X) <= 3.0 A                 (project rule)
  * Li covalent bond  : d(Li, X) <= 1.20 * (r_Li + r_X)   (fragmentation)
  * heavy-atom bond   : d(X, Y) <= 1.30 * (r_X + r_Y)

Cordero covalent radii (A) are used; they are chemistry, not a fit to
this cohort.
"""
from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path

# Cordero et al. covalent radii (A).  Unknown elements raise, never guess.
COVALENT_RADII = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39,
    "Li": 1.28,
}
DONOR_ELEMENTS = ("O", "N", "S", "P", "F")  # F listed, flagged weak below
LI_CONTACT_A = 3.0
LI_BOND_SCALE = 1.20
HEAVY_BOND_SCALE = 1.30

FLOAT = r"[-+]?\d+\.\d+"
ATOM_LINE = re.compile(r"^\s*([A-Z][a-z]?)\s+(%s)\s+(%s)\s+(%s)\s*$" % (FLOAT, FLOAT, FLOAT))


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_xyz(path: Path):
    """Return (comment, symbols, coords).  Raises on a malformed file."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[0].strip())
    symbols, coords = [], []
    for line in lines[2:]:
        m = ATOM_LINE.match(line)
        if not m:
            continue
        symbols.append(m.group(1))
        coords.append((float(m.group(2)), float(m.group(3)), float(m.group(4))))
        if len(symbols) == n:
            break
    if len(symbols) != n:
        raise ValueError("%s: expected %d atoms, parsed %d" % (path, n, len(symbols)))
    comment = lines[1] if len(lines) > 1 else ""
    return comment, symbols, coords


def _last_block(lines, header):
    """Index just past the LAST occurrence of ``header`` (or None)."""
    found = None
    for i, line in enumerate(lines):
        if line.strip().startswith(header):
            found = i
    return found


def _parse_charge_block(lines, start, with_spin):
    """Parse an ORCA atomic-charge block starting at ``start`` (header line).

    Returns list of (index, symbol, charge, spin).  ``spin`` is None when the
    block has no spin column.
    """
    rows = []
    for line in lines[start + 1:start + 60]:
        if not line.strip():
            if rows:
                break
            continue
        if line.strip().startswith("Sum of atomic"):
            break
        m = re.match(r"^\s*(\d+)\s+([A-Z][a-z]?)\s*:\s*(%s)(?:\s+(%s))?\s*$"
                     % (FLOAT, FLOAT), line)
        if not m:
            continue
        rows.append((int(m.group(1)), m.group(2), float(m.group(3)),
                     float(m.group(4)) if m.group(4) is not None else None))
    return rows


def parse_orca_log(path: Path):
    """Extract the quantities WP4 needs from one finished ORCA log."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    out = {"log": str(path), "sha256": sha256_of(path)}

    m = re.search(r"Total Charge\s+Charge\s+\.\.\.\.\s+(-?\d+)", text)
    if m:
        out["charge"] = int(m.group(1))
    m = re.search(r"Multiplicity\s+Mult\s+\.\.\.\.\s+(\d+)", text)
    if m:
        out["multiplicity"] = int(m.group(1))

    energies = re.findall(r"FINAL SINGLE POINT ENERGY\s+(%s)" % FLOAT, text)
    out["final_sp_eh"] = float(energies[-1]) if energies else None
    tot = re.findall(r"Total Energy\s+:\s+(%s)\s+Eh" % FLOAT, text)
    out["total_eh"] = float(tot[-1]) if tot else None

    # closed shell prints "MULLIKEN ATOMIC CHARGES", open shell adds the spins
    spin_header = "MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS"
    charge_only = "MULLIKEN ATOMIC CHARGES"
    i_spin = _last_block(lines, spin_header)
    i_charge = _last_block(lines, charge_only)
    loew_spin = "LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS"
    loew_only = "LOEWDIN ATOMIC CHARGES"
    i_lspin = _last_block(lines, loew_spin)
    i_lcharge = _last_block(lines, loew_only)

    if i_spin is not None and i_spin >= (i_charge or -1):
        out["mulliken"] = _parse_charge_block(lines, i_spin, True)
        out["mulliken_basis"] = "spin_block"
    elif i_charge is not None:
        out["mulliken"] = _parse_charge_block(lines, i_charge, False)
        out["mulliken_basis"] = "charge_block"
    if i_lspin is not None and i_lspin >= (i_lcharge or -1):
        out["loewdin"] = _parse_charge_block(lines, i_lspin, True)
        out["loewdin_basis"] = "spin_block"
    elif i_lcharge is not None:
        out["loewdin"] = _parse_charge_block(lines, i_lcharge, False)
        out["loewdin_basis"] = "charge_block"

    # last orbital-energy table -> HOMO / LUMO
    idx = _last_block(lines, "ORBITAL ENERGIES")
    orbitals = []
    if idx is not None:
        for line in lines[idx + 1:]:
            if not line.strip():
                if orbitals:
                    break
                continue
            m = re.match(r"^\s*(\d+)\s+(%s)\s+(%s)\s+(%s)\s*$" % (FLOAT, FLOAT, FLOAT), line)
            if not m:
                continue
            orbitals.append((int(m.group(1)), float(m.group(2)), float(m.group(3)),
                             float(m.group(4))))
    if orbitals:
        occ = [o for o in orbitals if o[1] > 0.5]
        vir = [o for o in orbitals if o[1] == 0.0]
        if occ:
            out["homo_ev"] = max(occ, key=lambda o: o[2])[3]
        if vir:
            out["lumo_ev"] = min(vir, key=lambda o: o[2])[3]
        out["n_basis_orbitals"] = orbitals[-1][0] + 1

    geo = re.findall(r"CARTESIAN COORDINATES \(ANGSTROEM\)", text)
    if geo:
        start = [i for i, l in enumerate(lines)
                 if l.strip().startswith("CARTESIAN COORDINATES (ANGSTROEM)")][-1]
        syms, xyz = [], []
        for line in lines[start + 1:]:
            m = ATOM_LINE.match(line)
            if not m:
                if syms:
                    break
                continue
            syms.append(m.group(1))
            xyz.append((float(m.group(2)), float(m.group(3)), float(m.group(4))))
        out["final_symbols"], out["final_coords"] = syms, xyz
    return out


def dist(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def covalent(a, b):
    return COVALENT_RADII[a] + COVALENT_RADII[b]


def donor_contacts(symbols, coords, li_index, cutoff=LI_CONTACT_A):
    """Li-donor contacts within the project rule, sorted by distance."""
    li = coords[li_index]
    hits = []
    for i, (s, c) in enumerate(zip(symbols, coords)):
        if i == li_index or s not in DONOR_ELEMENTS:
            continue
        d = dist(li, c)
        if d <= cutoff:
            hits.append({"index": i, "symbol": s, "dist_ang": d,
                         "covalent_bond": d <= LI_BOND_SCALE * covalent("Li", s)})
    return sorted(hits, key=lambda h: h["dist_ang"])


def bond_graph(symbols, coords, li_scale=LI_BOND_SCALE, heavy_scale=HEAVY_BOND_SCALE):
    """Adjacency by scaled covalent radii.  Li uses the tighter bond rule."""
    adj = {i: set() for i in range(len(symbols))}
    for i in range(len(symbols)):
        for j in range(i + 1, len(symbols)):
            scale = li_scale if (symbols[i] == "Li" or symbols[j] == "Li") else heavy_scale
            if dist(coords[i], coords[j]) <= scale * covalent(symbols[i], symbols[j]):
                adj[i].add(j)
                adj[j].add(i)
    return adj


def components(adj):
    seen, comps = set(), []
    for start in sorted(adj):
        if start in seen:
            continue
        stack, comp = [start], []
        seen.add(start)
        while stack:
            k = stack.pop()
            comp.append(k)
            for n in adj[k]:
                if n not in seen:
                    seen.add(n)
                    stack.append(n)
        comps.append(sorted(comp))
    return comps


def bond_map(adj):
    """Normalised heavy-atom bond list as (element_i, element_j, distance-key)."""
    return {tuple(sorted((i, j))) for i in adj for j in adj[i] if i < j}


def structure_summary(symbols, coords, li_index=None, contacts=None):
    """Connectivity + Li attachment of one structure.

    Two different questions are kept apart on purpose (v3.0 §8.3):

    * ``molecule_fragmented`` -- do the HEAVY atoms still form one bonded
      component, using the tight covalent rule?  A broken C-O bond shows up
      here and nowhere else.
    * ``li_attachment`` -- is Li held by the molecule?  The project's registered
      Li contact rule (3.0 A) decides *whether* there is a contact at all; the
      tighter 1.20 (r_Li + r_X) rule decides whether that contact is a real
      bond (``intact``) or only a long contact (``intact_long_contact``).  The
      long-contact case is exactly the C09/C14 boundary the R1 review already
      flagged (Li-O 2.415 / 2.439 A), so it must not be reported as either a
      plain intact minimum or a dissociated product.
    """
    heavy = [i for i, s in enumerate(symbols) if s != "Li"]
    heavy_symbols = [symbols[i] for i in heavy]
    heavy_coords = [coords[i] for i in heavy]
    heavy_adj = bond_graph(heavy_symbols, heavy_coords, li_scale=0.0)
    heavy_comps = components(heavy_adj)
    if contacts is None:
        contacts = donor_contacts(symbols, coords, li_index) if li_index is not None else []
    if li_index is None:
        attachment = "not_applicable"
    elif not contacts:
        attachment = "dissociated"
    elif contacts[0]["covalent_bond"]:
        attachment = "intact"
    else:
        attachment = "intact_long_contact"
    return {
        "n_heavy_components": len(heavy_comps),
        "heavy_component_sizes": sorted((len(c) for c in heavy_comps), reverse=True),
        "molecule_fragmented": len(heavy_comps) > 1,
        "li_attachment": attachment,
        "n_donor_contacts": len(contacts),
        "n_donor_strong": sum(1 for c in contacts if c["covalent_bond"]),
        "shortest_li_donor": contacts[0]["dist_ang"] if contacts else None,
    }


def bond_change_table(symbols_a, coords_a, symbols_b, coords_b):
    """Bond lengths / connectivity difference between two same-order structures.

    Only valid when the two structures share atom ordering; the caller must
    verify the element sequences match.  Returns a dict with every bond present
    in both (with its length change), the bonds broken by the transition and
    the bonds formed by it -- the "key bond lengths and connectivity changes"
    requirement of v3.0 §8.3.
    """
    if symbols_a != symbols_b:
        raise ValueError("atom ordering differs; bond changes are undefined")
    adj_a = bond_graph(symbols_a, coords_a, li_scale=LI_BOND_SCALE)
    adj_b = bond_graph(symbols_b, coords_b, li_scale=LI_BOND_SCALE)
    set_a, set_b = bond_map(adj_a), bond_map(adj_b)
    common = set_a & set_b
    per_bond = []
    for i, j in sorted(common):
        d_a = dist(coords_a[i], coords_a[j])
        d_b = dist(coords_b[i], coords_b[j])
        coordinate = "Li" in (symbols_a[i], symbols_a[j])
        per_bond.append({"i": i, "j": j, "sym_i": symbols_a[i], "sym_j": symbols_a[j],
                         "d_a": d_a, "d_b": d_b, "delta": d_b - d_a,
                         "bond_kind": "coordination" if coordinate else "covalent"})
    broken = [{"i": i, "j": j, "sym_i": symbols_a[i], "sym_j": symbols_a[j],
               "d_a": dist(coords_a[i], coords_a[j]),
               "bond_kind": "coordination" if "Li" in (symbols_a[i], symbols_a[j]) else "covalent"}
              for i, j in sorted(set_a - set_b)]
    formed = [{"i": i, "j": j, "sym_i": symbols_b[i], "sym_j": symbols_b[j],
               "d_b": dist(coords_b[i], coords_b[j]),
               "bond_kind": "coordination" if "Li" in (symbols_b[i], symbols_b[j]) else "covalent"}
              for i, j in sorted(set_b - set_a)]
    return {"per_bond": per_bond, "broken": broken, "formed": formed}


def bond_changes(symbols_a, coords_a, symbols_b, coords_b):
    """(n_common_bonds, max_abs_change, per_bond) -- thin back-compat wrapper."""
    table = bond_change_table(symbols_a, coords_a, symbols_b, coords_b)
    per_bond = table["per_bond"]
    if not per_bond:
        return 0, 0.0, []
    worst = max(per_bond, key=lambda b: abs(b["delta"]))
    return len(per_bond), abs(worst["delta"]), per_bond
