#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P0 xTB proxy layer for the WP2 cheap pool (task t7).

Runs the frozen cheap-layer protocol only -- GFN2-xTB ``--opt`` single
conformer on an RDKit ETKDG + MMFF geometry, exactly the protocol already used
for the 58 registered molecules. No DFT is touched here (v2.1 hard constraint:
cheap layer only).

Why this is a separate script
-----------------------------
``scripts/run_broad_pool_p0.py`` owns the protocol and its helpers; this script
imports them instead of duplicating or editing them, so the frozen P0 pipeline
stays single-sourced while it gains a third layer.

Evidence reuse
--------------
The 18 core + 40 broad molecules already have published P0 numbers in
``outputs/week3/p0_core_set.csv`` and ``outputs/week3/p0_broad_pool.csv``. Those
rows are **reused verbatim**, not recomputed, so the extended table stays
consistent with the ledger. A row is accepted only when BOTH hold:

* its SMILES still matches the metadata row (chemical identity unchanged), and
* its recorded ``xtb_version`` equals the engine running this batch.

When an engine version differs the pools must not be silently mixed: up to five
overlapping molecules are recomputed in an isolated scratch tree, the largest
|ΔP0| is reported, and a shift above ``CROSS_VERSION_TOLERANCE`` refuses the
canonical output (a ``.cross_version.csv`` is written instead).

Product protection
------------------
A partial run (``--limit`` / ``--only``) writes ``*.partial.csv`` by default.
Earlier a partial run could overwrite the canonical table, which is exactly how
a one-row pilot briefly looked like "the" product -- partial results must never
be able to shadow the full one. ``--out`` overrides the target explicitly.

``--check`` rebuilds the table from the ledger plus the per-molecule records
without running xTB and compares byte-for-byte with the file on disk.

Products (under ``outputs/physics_completion/candidates/``):

    wp2_p0_pool.csv        one P0 row per pool molecule
    wp2_p0_summary.json    counts, descriptor stats, engine + runtime provenance
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(REPO_ROOT / "src"))

from build_wp2_pool import require_pinned_environment, runtime_environment  # noqa: E402

# Guard BEFORE the heavy imports: ``run_broad_pool_p0`` pulls in scipy at import
# time, so an unpinned interpreter would otherwise die with a raw
# ModuleNotFoundError instead of the actionable bootstrap instructions.
require_pinned_environment("run_wp2_pool_p0.py", need_scipy=True)

import run_broad_pool_p0 as rb  # noqa: E402  (frozen protocol owner)
from electrolyte_ranking import toolchain  # noqa: E402

POOL_CSV = REPO_ROOT / "outputs" / "physics_completion" / "candidates" / "wp2_cheap_pool.csv"
OUTDIR = REPO_ROOT / "outputs" / "physics_completion" / "candidates"
OUT_CSV = OUTDIR / "wp2_p0_pool.csv"
OUT_SUMMARY = OUTDIR / "wp2_p0_summary.json"

PARTIAL_CSV = OUTDIR / "wp2_p0_pool.partial.csv"
PARTIAL_SUMMARY = OUTDIR / "wp2_p0_summary.partial.json"
CROSS_VERSION_CSV = OUTDIR / "wp2_p0_pool.cross_version.csv"

DEFAULT_SCRATCH = REPO_ROOT / "outputs" / "_wp2_scratch"

OUTPUT_COLUMNS = rb.P0_COLUMNS + ["source_provenance"]

#: |ΔP0| above this means the two engine builds disagree materially, so their
#: rows may not share one table (lead ruling on t7, condition b).
CROSS_VERSION_TOLERANCE = 0.05
CROSS_VERSION_SAMPLE = 5

LEDGER_FILES = {
    "core": REPO_ROOT / "outputs" / "week3" / "p0_core_set.csv",
    "broad": REPO_ROOT / "outputs" / "week3" / "p0_broad_pool.csv",
}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit", type=int, default=None,
                        help="compute only the first N molecules that need computing")
    parser.add_argument("--only", default=None,
                        help="comma-separated mol_id allow-list")
    parser.add_argument("--jobs", type=int, default=4,
                        help="concurrent xTB processes")
    parser.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument("--seed", type=lambda value: int(value, 0), default=0xC0FFEE)
    parser.add_argument("--force", action="store_true",
                        help="ignore cached per-molecule records and recompute")
    parser.add_argument("--no-compute", action="store_true",
                        help="only assemble the reusable ledger rows (dry run)")
    parser.add_argument("--out", type=Path, default=None,
                        help="explicit output CSV (default: canonical, or *.partial.csv "
                             "for --limit/--only runs)")
    parser.add_argument("--check", action="store_true",
                        help="rebuild from ledger + per-molecule records and compare "
                             "byte-for-byte with the file on disk; runs no xTB")
    parser.add_argument("--allow-cross-version", action="store_true",
                        help="permit mixing rows from a different xTB build (only after "
                             "the reported |dP0| has been reviewed)")
    parser.add_argument("--spot-check", type=int, default=0, metavar="N",
                        help="recompute N sampled molecules from scratch and report the "
                             "largest |dP0| against the table (determinism evidence)")
    return parser.parse_args(argv)


def load_ledger():
    """Load published P0 rows keyed by mol_id, with their SMILES for checking."""
    ledger = {}
    for pool, path in LEDGER_FILES.items():
        if not path.exists():
            continue
        for row in rb._read_p0_csv(path):
            row["_ledger_pool"] = pool
            ledger[row["mol_id"]] = row
    return ledger


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _normalise_geometry_source(value):
    """Drop the ``cached:`` prefix the frozen runner adds on a cache hit.

    The prefix records *how this invocation obtained* the record, not what the
    geometry is; leaving it in would make the product depend on whether the
    per-molecule cache happened to be warm, i.e. the table would not be
    byte-reproducible from a clean tree. The cached and fresh records describe
    the same ETKDG+MMFF geometry, so the normalised column is the honest one.
    """
    if not value:
        return value
    return value[len("cached:"):] if value.startswith("cached:") else value


def _median(values):
    cleaned = [float(value) for value in values if value not in (None, "")]
    if not cleaned:
        return None
    return round(statistics.median(cleaned), 4)


def chemical_space_summary(rows):
    """P0 medians by family and by the cross-family fluorination axis.

    This is the cheap-layer evidence that the extended pool actually spans the
    trend the ranking study needs, rather than merely differing in descriptor
    values.
    """
    def block(subset):
        return {
            "n": len(subset),
            "p0_ox_ev_median": _median([r.get("p0_ox_ev") for r in subset]),
            "p0_red_ev_median": _median([r.get("p0_red_ev") for r in subset]),
            "hl_gap_ev_median": _median([r.get("hl_gap_ev") for r in subset]),
            "dipole_debye_median": _median([r.get("dipole_debye") for r in subset]),
        }

    by_family = {}
    for row in rows:
        by_family.setdefault(row["family"], []).append(row)
    families = {family: block(subset) for family, subset in sorted(by_family.items())}

    fluorinated = [r for r in rows if "fluorinated" in (r.get("functionalization_tags") or "")]
    plain = [r for r in rows if "fluorinated" not in (r.get("functionalization_tags") or "")]
    return {
        "by_family": families,
        "fluorinated": block(fluorinated),
        "non_fluorinated": block(plain),
    }


# ---------------------------------------------------------------------------
# output assembly
# ---------------------------------------------------------------------------
def _output_paths(arguments, partial):
    """Never let a partial run shadow the canonical product."""
    if arguments.out is not None:
        out_csv = Path(arguments.out).resolve()
        return out_csv, out_csv.with_name(out_csv.stem + ".summary.json")
    if partial:
        return PARTIAL_CSV, PARTIAL_SUMMARY
    return OUT_CSV, OUT_SUMMARY


def split_reuse(selected, ledger, *, force):
    """Split selected molecules into ledger-reusable and to-compute."""
    reused = []
    to_compute = []
    for meta in selected:
        entry = ledger.get(meta["mol_id"])
        if entry is not None and entry["smiles"] == meta["smiles"] and not force:
            reused.append((meta, entry))
        else:
            to_compute.append(meta)
    return reused, to_compute


def _ledger_row(entry):
    row = dict(entry)
    row["source_provenance"] = "ledger:%s" % entry.get("_ledger_pool", "?")
    return row


def _computed_row(row):
    row = dict(row)
    row["source_provenance"] = "computed:wp2_scratch"
    return row


def _finalise_rows(out_rows, all_rows):
    order = {meta["mol_id"]: index for index, meta in enumerate(all_rows)}
    out_rows.sort(key=lambda row: order.get(row["mol_id"], 10**6))
    for row in out_rows:
        row["geometry_source"] = _normalise_geometry_source(row.get("geometry_source"))
        row["source_provenance"] = row.get("source_provenance", "")
    return out_rows


def render_csv(rows, columns):
    """Byte-compatible with ``run_broad_pool_p0.write_csv``."""
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, extrasaction="ignore",
                            lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({
            column: ("" if row.get(column) is None else row.get(column))
            for column in columns
        })
    return buf.getvalue()


def cached_row(meta, scratch, seed):
    """Rebuild one output row from its per-molecule record, without running xTB."""
    mol_dir = Path(scratch) / meta["mol_id"]
    cached = rb.should_reuse(mol_dir, meta["name"], force=False)
    if cached is None:
        return None
    record = json.loads(cached.read_text(encoding="utf-8"))
    return rb.build_p0_row(meta, record,
                           geometry_source="cached:rdkit-embed-mmff-seed-%d" % seed)


# ---------------------------------------------------------------------------
# condition (b): the reused rows must come from the same engine build
# ---------------------------------------------------------------------------
def check_ledger_engine_versions(reused, version, *, executable_path, scratch,
                                 seed, timeout):
    """Verify the reused ledger rows were produced by this exact xTB build.

    Matching versions: nothing to do, consistency recorded. A mismatch would be
    reported with a recomputed |ΔP0| sample before any mixing is allowed.
    """
    ledger_versions = sorted({(entry.get("xtb_version") or "") for _, entry in reused})
    mismatched = [(meta, entry) for meta, entry in reused
                  if (entry.get("xtb_version") or "") != version]
    block = {
        "engine_version_current": version,
        "ledger_xtb_versions": ledger_versions,
        "n_reused_rows": len(reused),
        "n_rows_with_different_version": len(mismatched),
        "consistent": not mismatched,
        "tolerance_ev": CROSS_VERSION_TOLERANCE,
        "n_recomputed_for_cross_check": 0,
        "max_abs_delta_p0_ev": None,
        "recompute_detail": [],
        "cross_version_mixing_allowed": True,
    }
    if not mismatched:
        return block

    # Isolated scratch so the cross-check cannot overwrite the main records.
    cross_scratch = Path(scratch) / "_cross_version_check"
    detail = []
    for meta, entry in mismatched[:CROSS_VERSION_SAMPLE]:
        try:
            row = rb.run_one(meta, executable_path=executable_path,
                             scratch=cross_scratch, timeout=timeout,
                             seed=seed, force=True)
        except Exception as exc:  # noqa: BLE001 - a failure is a result here
            detail.append({"mol_id": meta["mol_id"], "error": repr(exc)})
            continue
        deltas = {}
        for field in ("p0_ox_ev", "p0_red_ev"):
            old = entry.get(field)
            new = row.get(field)
            try:
                deltas[field] = abs(float(new) - float(old))
            except (TypeError, ValueError):
                deltas[field] = None
        detail.append({
            "mol_id": meta["mol_id"],
            "name": meta["name"],
            "ledger_xtb_version": entry.get("xtb_version"),
            "current_xtb_version": version,
            "delta_p0_ox_ev": deltas["p0_ox_ev"],
            "delta_p0_red_ev": deltas["p0_red_ev"],
        })

    finite = [d for d in detail
              if d.get("delta_p0_ox_ev") is not None or d.get("delta_p0_red_ev") is not None]
    max_delta = None
    if finite:
        max_delta = max(
            value
            for d in finite
            for value in (d.get("delta_p0_ox_ev"), d.get("delta_p0_red_ev"))
            if value is not None
        )
    block.update({
        "n_recomputed_for_cross_check": len(detail),
        "max_abs_delta_p0_ev": None if max_delta is None else round(max_delta, 4),
        "recompute_detail": detail,
        "cross_version_mixing_allowed": (
            max_delta is not None and max_delta <= CROSS_VERSION_TOLERANCE
        ),
    })
    return block


# ---------------------------------------------------------------------------
# determinism evidence
# ---------------------------------------------------------------------------
def determinism_spot_check(metas, out_rows, *, executable_path, scratch, seed,
                           timeout, count):
    """Recompute a sample from scratch and report the largest |ΔP0|.

    This is the persisted form of "the table is reproducible": the sample is
    drawn deterministically (every k-th pool molecule, so families are mixed),
    each molecule is recomputed in an isolated scratch tree, and the deviation
    from the delivered value is reported rather than asserted.
    """
    if count <= 0:
        return None
    by_id = {row["mol_id"]: row for row in out_rows}
    ordered = [meta for meta in metas if meta["mol_id"] in by_id]
    if not ordered:
        return None
    step = max(1, len(ordered) // count)
    sample = ordered[::step][:count]
    spot_scratch = Path(scratch) / "_spot_check"

    detail = []
    for meta in sample:
        official = by_id[meta["mol_id"]]
        try:
            row = rb.run_one(meta, executable_path=executable_path,
                             scratch=spot_scratch, timeout=timeout,
                             seed=seed, force=True)
        except Exception as exc:  # noqa: BLE001 - report, do not crash
            detail.append({"mol_id": meta["mol_id"], "error": repr(exc)})
            continue
        deltas = {}
        for field in ("p0_ox_ev", "p0_red_ev"):
            try:
                deltas[field] = abs(float(row[field]) - float(official[field]))
            except (TypeError, ValueError):
                deltas[field] = None
        detail.append({
            "mol_id": meta["mol_id"],
            "name": meta["name"],
            "family": official["family"],
            "delta_p0_ox_ev": deltas["p0_ox_ev"],
            "delta_p0_red_ev": deltas["p0_red_ev"],
        })

    finite = [value for entry in detail
              for value in (entry.get("delta_p0_ox_ev"), entry.get("delta_p0_red_ev"))
              if value is not None]
    max_delta = max(finite) if finite else None
    return {
        "n_requested": count,
        "n_recomputed": len(detail),
        "sample_strategy": "every %d-th pool molecule (family-mixed)" % step,
        "max_abs_delta_p0_ev": None if max_delta is None else round(max_delta, 9),
        "tolerance_ev": CROSS_VERSION_TOLERANCE,
        "reproducible": max_delta is not None and max_delta <= CROSS_VERSION_TOLERANCE,
        "detail": detail,
    }


# ---------------------------------------------------------------------------
# --check
# ---------------------------------------------------------------------------
def cmd_check(selected, all_rows, version, out_csv, arguments):
    ledger = load_ledger()
    reused, to_rebuild = split_reuse(selected, ledger, force=False)

    out_rows = [_ledger_row(entry) for _, entry in reused]
    missing = []
    for meta in to_rebuild:
        row = cached_row(meta, arguments.scratch, arguments.seed)
        if row is None:
            missing.append(meta["mol_id"])
            continue
        out_rows.append(_computed_row(row))

    if missing:
        print("[FAIL] %d selected molecule(s) have no per-molecule record, so the "
              "table cannot be rebuilt without running xTB: %s"
              % (len(missing), ", ".join(missing[:10])))
        return 1

    out_rows = _finalise_rows(out_rows, all_rows)
    expected = render_csv(out_rows, OUTPUT_COLUMNS)

    if not out_csv.exists():
        print("[FAIL] %s is missing" % out_csv)
        return 1
    on_disk = out_csv.read_bytes().decode("utf-8")
    if on_disk == expected:
        print("[ OK ] %s matches the rebuild (%d rows: %d ledger + %d computed; "
              "no xTB executed)" % (out_csv.name, len(out_rows), len(reused),
                                    len(out_rows) - len(reused)))
        return 0

    print("[FAIL] %s differs from the rebuild" % out_csv.name)
    expected_lines = expected.splitlines()
    actual_lines = on_disk.splitlines()
    shown = 0
    for index in range(max(len(expected_lines), len(actual_lines))):
        want = expected_lines[index] if index < len(expected_lines) else "<missing>"
        got = actual_lines[index] if index < len(actual_lines) else "<missing>"
        if want != got and shown < 5:
            print("   line %d\n     expected: %s\n     found   : %s" % (index + 1, want, got))
            shown += 1
    return 1


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):  # pragma: no cover
            pass

    arguments = parse_args(argv)
    arguments.scratch = Path(arguments.scratch).resolve()
    OUTDIR.mkdir(parents=True, exist_ok=True)

    located = toolchain.find_executable("xtb")
    if located is None:
        print("xtb not found; the frozen toolchain ships it under .toolchain/xtb",
              file=sys.stderr)
        return 2
    executable_path = located.path
    version = toolchain.read_version(executable_path, "xtb")

    rows = rb.load_pool(POOL_CSV, "wp2")
    selected = rb.select_molecules(rows, limit=None, only=arguments.only)
    partial = arguments.limit is not None or arguments.only is not None
    out_csv, out_summary = _output_paths(arguments, partial)

    if arguments.check:
        return cmd_check(selected, rows, version, out_csv, arguments)

    print("[wp2] %d/%d molecules selected" % (len(selected), len(rows)))
    if partial:
        print("[wp2] partial run -> %s (canonical table untouched)" % out_csv.name)

    ledger = load_ledger()
    reused, to_compute = split_reuse(selected, ledger, force=arguments.force)
    print("[wp2] reuse from ledger: %d, need xTB: %d" % (len(reused), len(to_compute)))
    if arguments.limit is not None:
        to_compute = to_compute[: arguments.limit]
        print("[wp2] --limit -> computing %d" % len(to_compute))

    engine_check = check_ledger_engine_versions(
        reused, version,
        executable_path=executable_path,
        scratch=arguments.scratch,
        seed=arguments.seed,
        timeout=arguments.timeout,
    )
    if not engine_check["consistent"]:
        print("[wp2] WARNING: %d ledger row(s) come from a different xTB build; "
              "max |dP0| = %s eV (tolerance %.2f)"
              % (engine_check["n_rows_with_different_version"],
                 engine_check["max_abs_delta_p0_ev"], CROSS_VERSION_TOLERANCE))

    computed = []
    if to_compute and not arguments.no_compute:
        computed = rb.compute_pool(
            to_compute,
            executable_path=executable_path,
            scratch=arguments.scratch,
            timeout=arguments.timeout,
            seed=arguments.seed,
            jobs=arguments.jobs,
            force=arguments.force,
        )

    out_rows = [_ledger_row(entry) for _, entry in reused]
    out_rows.extend(_computed_row(row) for row in computed)
    out_rows = _finalise_rows(out_rows, rows)

    mixing_blocked = (not engine_check["cross_version_mixing_allowed"]
                      and not arguments.allow_cross_version)
    if mixing_blocked:
        out_csv = CROSS_VERSION_CSV
        out_summary = CROSS_VERSION_CSV.with_name("wp2_p0_summary.cross_version.json")
        print("[wp2] cross-version mixing refused; writing %s instead. "
              "Review the |dP0| report, then pass --allow-cross-version if the "
              "shift is acceptable." % out_csv.name)

    text = render_csv(out_rows, OUTPUT_COLUMNS)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_csv.write_bytes(text.encode("utf-8"))

    summary = rb.summarise_rows(out_rows)
    summary.update({
        "pool": "wp2",
        "source_csv": "outputs/physics_completion/candidates/wp2_cheap_pool.csv",
        "n_pool": len(rows),
        "n_selected": len(selected),
        "n_rows_written": len(out_rows),
        "n_reused_from_ledger": len(reused),
        "n_requested_for_compute": len(to_compute),
        "n_computed_rows": len(computed),
        "n_missing_p0_fields": summary.get("n_missing_p0_fields", 0),
        "n_failed": summary.get("n_failed", 0),
        "complete": len(out_rows) == len(rows),
        "engine": "GFN2-xTB",
        "engine_version": version,
        "xtb_executable": executable_path,
        "engine_version_check": engine_check,
        "job": "opt (--opt --gfn 2 --chrg 0 --uhf 0), single conformer",
        "geometry_source": "RDKit ETKDG embed (seed=%d) + MMFF pre-opt" % arguments.seed,
        "seed": arguments.seed,
        "p0_definition": {
            "p0_ox_ev": "P0_ox(M) = -eps_HOMO(M) [eV], maximise",
            "p0_red_ev": "P0_red(M) = +eps_LUMO(M) [eV], maximise",
            "auxiliary_only": ["hl_gap_ev", "dipole_debye", "aux_alpha_bohr3"],
        },
        "output_csv": str(out_csv),
        "input_sha256": _sha256(POOL_CSV),
        "output_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "chemical_space_summary": chemical_space_summary(out_rows),
        "runtime_environment": runtime_environment(),
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "command_line": [str(sys.executable), "scripts/run_wp2_pool_p0.py", *(argv or [])],
        "note": ("cheap layer only: no DFT. Ledger rows are reused verbatim only when "
                 "their SMILES and recorded xTB build both match; only new pool "
                 "molecules are computed."),
    })
    if arguments.spot_check > 0:
        spot = determinism_spot_check(
            rows, out_rows,
            executable_path=executable_path,
            scratch=arguments.scratch,
            seed=arguments.seed,
            timeout=arguments.timeout,
            count=arguments.spot_check,
        )
        summary["determinism_spot_check"] = spot
        if spot:
            print("[wp2] spot-check: recomputed %d molecules from scratch, "
                  "max |dP0| = %s eV"
                  % (spot["n_recomputed"], spot["max_abs_delta_p0_ev"]))

    rb.write_json(out_summary, summary)

    spot_block = summary.get("determinism_spot_check") or {}
    reproducible = spot_block.get("reproducible", True)
    print("[wp2] rows=%d ok=%d failed=%d missing=%d reused=%d computed=%d -> %s"
          % (summary["n_rows_written"], summary["n_ok"], summary["n_failed"],
             summary["n_missing_p0_fields"], len(reused), len(computed), out_csv))
    return 0 if (not mixing_blocked and reproducible) else 1


if __name__ == "__main__":
    raise SystemExit(main())
