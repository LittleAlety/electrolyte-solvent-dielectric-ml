#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Acceptance tests for the WP2 cheap pool (task t7).

These pin the properties the v2.1 dataset definition actually promises, so a
later edit to the builder cannot quietly shrink the pool, re-admit a frozen
molecule under a new id, or put a fluorinated analogue into its own family:

* the cheap pool reaches 300+ molecules with one row per structure
  (unique ``mol_id`` *and* unique ``InChIKey``);
* every ``family`` / ``role`` value stays inside the frozen controlled
  vocabulary, and fluorination never becomes a family;
* the 58 already-registered molecules keep their original ids and are not
  duplicated by the new layer;
* the core selection lands in the promised 60-100 window, retains all 18 seed
  molecules plus the 5 frozen extension molecules, and keeps all 11 families
  covered even after the documented budget cut to 60;
* the generated products are byte-reproducible from the authored tables.

Run with an interpreter that has rdkit, e.g.::

    python -m pytest tests/test_build_wp2_pool.py -q
"""

from __future__ import annotations

import csv
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
BUILDER = REPO / "scripts" / "build_wp2_pool.py"


def _load_builder():
    spec = importlib.util.spec_from_file_location("build_wp2_pool", BUILDER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def bwp():
    return _load_builder()


@pytest.fixture(scope="module")
def built(bwp):
    rd = bwp._rdkit()
    pool, diagnostics = bwp.build_pool(rd)
    core18 = [row for row in pool if row["source_layer"] == "existing_core"]
    core_sel = bwp.select_core(pool)
    return {"rd": rd, "pool": pool, "diagnostics": diagnostics,
            "core18": core18, "core_sel": core_sel}


# ---------------------------------------------------------------------------
# pool scale and identity
# ---------------------------------------------------------------------------
def test_pool_reaches_the_300_molecule_target(built):
    assert len(built["pool"]) >= 300, len(built["pool"])


def test_every_structure_appears_once(built):
    pool = built["pool"]
    assert len({row["mol_id"] for row in pool}) == len(pool)
    keys = [row["inchikey"] for row in pool]
    assert len(set(keys)) == len(keys), "duplicate InChIKey in the pool"
    assert all(key.count("-") == 2 for key in keys), "malformed InChIKey"


def test_frozen_layers_are_preserved_verbatim(built):
    pool = built["pool"]
    by_id = {row["mol_id"]: row for row in pool}
    # 18 core + 40 broad must all still be there under their original ids.
    assert len(built["core18"]) == 18
    frozen_broad = [row for row in pool if row["source_layer"] == "existing_broad"]
    assert len(frozen_broad) == 40
    assert by_id["C01"]["name"] == "DMC"
    assert by_id["B37"]["family"] == "sulfite"


def test_no_new_molecule_repeats_a_frozen_structure(built):
    frozen = {row["inchikey"] for row in built["pool"]
              if row["source_layer"].startswith("existing_")}
    new = [row for row in built["pool"] if row["source_layer"].startswith("wp2_")]
    assert new, "the WP2 layer contributed nothing"
    assert not (frozen & {row["inchikey"] for row in new})


# ---------------------------------------------------------------------------
# controlled vocabulary
# ---------------------------------------------------------------------------
def test_families_and_roles_stay_in_the_controlled_vocabulary(built):
    bwp = _load_builder()
    for row in built["pool"]:
        assert row["family"] in bwp.FAMILIES, row
        assert row["role"] in bwp.ROLES, row


def test_fluorination_is_never_a_family(built):
    families = {row["family"] for row in built["pool"]}
    for forbidden in ("fluorinated", "fluoroether", "fluorocarbonate",
                      "fluoroester", "halogenated"):
        assert forbidden not in families
    # ... but the axis itself must be populated, across more than one family.
    fluorinated = [row for row in built["pool"]
                   if "fluorinated" in row["functionalization_tags"]]
    assert len(fluorinated) >= 20
    assert len({row["family"] for row in fluorinated}) >= 4


def test_required_metadata_fields_are_populated(built):
    required = ("mol_id", "canonical_smiles", "inchikey", "family",
                "functionalization_tags", "role", "donor_atoms",
                "formal_charge", "rotatable_bonds", "flexibility_class",
                "structural_distance_to_core")
    for row in built["pool"]:
        for key in required:
            assert row.get(key) not in (None, ""), (row["mol_id"], key)
        assert row["formal_charge"] == 0
        assert row["donor_atoms"], row["mol_id"]


def test_every_family_has_members(built):
    bwp = _load_builder()
    present = {row["family"] for row in built["pool"]}
    assert set(bwp.FAMILIES) <= present


# ---------------------------------------------------------------------------
# core selection
# ---------------------------------------------------------------------------
def test_core_selection_is_within_the_promised_window(built):
    core_sel = built["core_sel"]
    assert 60 <= len(core_sel) <= 100, len(core_sel)


def test_core_selection_retains_every_seed_and_frozen_extension(built):
    bwp = _load_builder()
    ids = {row["mol_id"] for row in built["core_sel"]}
    seed = {row["mol_id"] for row in built["core18"]}
    assert seed <= ids
    assert set(bwp.EXTENSION_MOL_IDS) <= ids


def test_core_selection_covers_every_family(built):
    bwp = _load_builder()
    families = {row["family"] for row in built["core_sel"]}
    assert families == set(bwp.FAMILIES)


def test_core_selection_within_pool(built):
    pool_ids = {row["mol_id"] for row in built["pool"]}
    assert {row["mol_id"] for row in built["core_sel"]} <= pool_ids


def test_budget_cut_to_60_keeps_every_family(built):
    first60 = [row for row in built["core_sel"] if row["priority_rank"] <= 60]
    assert len(first60) == 60
    assert len({row["family"] for row in first60}) == 11
    flagged = [row for row in built["core_sel"] if row["included_in_core60"] == "true"]
    assert len(flagged) == 60


def test_core_selection_is_deterministic(built):
    bwp = _load_builder()
    again = bwp.select_core(built["pool"])
    assert again == built["core_sel"]


# ---------------------------------------------------------------------------
# products
# ---------------------------------------------------------------------------
def test_products_on_disk_match_a_rebuild(built):
    bwp = _load_builder()
    payloads = bwp.build_all(built["rd"])
    for path, text in payloads.items():
        assert path.exists(), path
        # The manifest records the runtime environment; that block legitimately
        # differs between machines, so it is excluded from the comparison just
        # as --check excludes it.
        assert (bwp._for_check(path, path.read_bytes().decode("utf-8"))
                == bwp._for_check(path, text)), (
            "%s is stale: re-run scripts/build_wp2_pool.py" % path.name)


def test_pool_csv_header_is_the_documented_schema():
    pool_csv = REPO / "outputs" / "physics_completion" / "candidates" / "wp2_cheap_pool.csv"
    if not pool_csv.exists():
        pytest.skip("pool CSV not built yet")
    with pool_csv.open(encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle))
    bwp = _load_builder()
    assert header == bwp.POOL_COLUMNS
