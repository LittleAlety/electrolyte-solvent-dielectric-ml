#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP2 cheap-pool builder (task t7).

Deterministically rebuilds the third-layer candidate pool and the second-layer
core selection described by ``ranking-electrolyte-materials-v2.1.md`` ("数据规模
重新定义") and ``ranking-electrolyte-materials-v2.md`` section 5.

Products (all under ``outputs/physics_completion/candidates/`` so the frozen
``data/metadata/{core_set,broad_pool}.csv`` are never touched -- see
``chemical_space_metadata.md`` section 9 rule 4):

    wp2_cheap_pool.csv      300+ rows, the extended cheap pool
    wp2_core_selection.csv  60-100 rows, the second-layer paired-computation set
    wp2_coverage_report.md  chemical-space coverage analysis
    wp2_pool_manifest.json  script/input/output hashes + tool versions

Design rules
------------
1. **Curated, not fabricated.** Every candidate is either an authored explicit
   entry (name + SMILES + a one-line Chinese rationale) or a member of a
   declared homologous series. Each row carries ``source_layer`` (which layer it
   came from) and ``source_rule`` (the exact rule that produced it), so no
   SMILES enters the pool without a recorded provenance.
2. **Fluorination is a functionalization tag, never a family.** The family
   vocabulary is the closed set already frozen in
   ``config/scientific_definitions.yaml``; nothing is added to it.
3. **No duplicate skeletons padding the count.** The pool is deduplicated by
   InChIKey against the 58 already-registered molecules (18 core + 40 broad) and
   against itself; the report prints per-family derivative counts so the spread
   can be audited.
4. **RDKit owns the derived fields** (canonical SMILES, InChIKey, formal charge,
   donor atoms, rotatable bonds, TPSA, flexibility class, functionalization
   tags, structural distance). Descriptors reuse the frozen conventions of
   ``scripts/build_metadata.py`` instead of re-deriving them.
5. ``--check`` never writes: it rebuilds in memory and compares with the files
   on disk, exiting non-zero on any difference. The build is idempotent.

Structural distance
-------------------
Tanimoto distance ``1 - similarity`` on *counting* Morgan fingerprints
(radius 2). Counts rather than bits, because a bit vector cannot see how often
an environment occurs: every alkyl homologue would collapse to distance 0.
``structural_distance_to_core`` is the minimum over the 18 frozen core
molecules; ``structural_distance_to_pool`` is the minimum over every other pool
member, i.e. a redundancy measure (a value near 0 means a near-duplicate).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import platform
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORKSPACE = REPO_ROOT.parent
META = REPO_ROOT / "data" / "metadata"
OUTDIR = REPO_ROOT / "outputs" / "physics_completion" / "candidates"

CORE_CSV = META / "core_set.csv"
BROAD_CSV = META / "broad_pool.csv"

POOL_CSV = OUTDIR / "wp2_cheap_pool.csv"
CORE_SEL_CSV = OUTDIR / "wp2_core_selection.csv"
COVERAGE_MD = OUTDIR / "wp2_coverage_report.md"
MANIFEST_JSON = OUTDIR / "wp2_pool_manifest.json"

# The frozen descriptor conventions live next door; import them rather than
# re-deriving them, so a convention change cannot silently diverge here.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_metadata as bm  # noqa: E402

POOL_COLUMNS = [
    "mol_id",
    "name",
    "smiles",
    "canonical_smiles",
    "inchikey",
    "family",
    "role",
    "donor_atoms",
    "donor_count",
    "formal_charge",
    "n_heavy",
    "mw",
    "rotatable_bonds",
    "flexibility_class",
    "tpsa",
    "functionalization_tags",
    "structural_distance_to_core",
    "nearest_core_id",
    "structural_distance_to_pool",
    "nearest_pool_id",
    "source_layer",
    "source_rule",
    "pool_reason",
]

CORE_SEL_COLUMNS = [
    "priority_rank",
    "included_in_core60",
    "mol_id",
    "name",
    "family",
    "role",
    "donor_count",
    "rotatable_bonds",
    "flexibility_class",
    "functionalization_tags",
    "selection_tier",
    "cost_proxy",
    "reason",
]

# ---------------------------------------------------------------------------
# Controlled vocabulary (mirrors config/scientific_definitions.yaml; never add)
# ---------------------------------------------------------------------------
FAMILIES = (
    "linear_carbonate",
    "cyclic_carbonate",
    "ether",
    "ester",
    "sulfone",
    "sulfoxide",
    "nitrile",
    "phosphate",
    "sulfite",
    "sultone",
    "siloxane",
)
ROLES = ("solvent", "co-solvent", "additive")

FLEXIBILITY_CLASSES = ("rigid", "semi_flexible", "flexible", "very_flexible")


# ---------------------------------------------------------------------------
# Authored explicit entries: (name, smiles, family, role, rule, note)
# ---------------------------------------------------------------------------
# "rule" is the provenance tag carried into source_rule; "note" the Chinese
# rationale carried into pool_reason. These are the mechanistically interesting
# members (branching, fluorination, unsaturation, ring variants) that a plain
# homologous series cannot express.
EXPLICIT = [
    # -- linear_carbonate: branched, unsaturated, fluorinated, aromatic ------
    ("MiPC", "CC(C)OC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "支链线性碳酸酯，扩展位阻与羰基可及性。"),
    ("EiPC", "CC(C)OC(=O)OCC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "乙基异丙基碳酸酯，不对称支链对照。"),
    ("DiPC", "CC(C)OC(=O)OC(C)C", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "对称支链碳酸酯，支链密度的上端点。"),
    ("MiBC", "CC(C)COC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "异丁基取代，延长支链并降低介电常数。"),
    ("MiPeC", "CC(C)CCOC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "异戊基取代，支链序列的柔性与尺寸端点。"),
    ("MtBC", "CC(C)(C)OC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_branched", "叔丁基碳酸酯，最大位阻端点。"),
    ("AMC", "C=CCOC(=O)OC", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "烯丙基线性碳酸酯，不饱和成膜对照。"),
    ("AEC", "C=CCOC(=O)OCC", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "乙基烯丙基碳酸酯，不饱和加链长。"),
    ("DAC", "C=CCOC(=O)OCC=C", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "双烯丙基碳酸酯，双键密度上端点。"),
    ("VMC", "C=COC(=O)OC", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "乙烯基线性碳酸酯，共轭双键对照。"),
    ("DVC", "C=COC(=O)OC=C", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "双乙烯基碳酸酯，共轭程度上端点。"),
    ("PMC", "C#CCOC(=O)OC", "linear_carbonate", "additive",
     "explicit:carbonate_unsaturated", "炔丙基线性碳酸酯，炔键机理对照。"),
    ("ETFEC", "FC(F)(F)COC(=O)OCC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "乙基三氟乙基碳酸酯，氟化线性碳酸酯。"),
    ("BTFEC", "FC(F)(F)COC(=O)OCC(F)(F)F", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "双(三氟乙基)碳酸酯，氟化上限对照。"),
    ("FEtMC", "FCCOC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "单氟乙基碳酸酯，最小氟取代梯度。"),
    ("DFEMC", "FC(F)COC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "二氟乙基碳酸酯，氟取代中间点。"),
    ("PFPMC", "FC(F)(F)C(F)(F)COC(=O)OC", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "五氟丙基碳酸酯，长氟链端点。"),
    ("MPHC", "COC(=O)Oc1ccccc1", "linear_carbonate", "additive",
     "explicit:carbonate_aromatic", "甲基苯基碳酸酯，芳香取代弱给体对照。"),
    ("EPhC", "CCOC(=O)Oc1ccccc1", "linear_carbonate", "additive",
     "explicit:carbonate_aromatic", "乙基苯基碳酸酯，芳香取代链长对照。"),
    # -- cyclic_carbonate: ring substitution / fluorination / unsaturation --
    ("DFEC45", "O=C1OC(F)C(F)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_fluorinated", "4,5-二氟环状碳酸酯，双氟邻位取代。"),
    ("DFEC44", "O=C1OCC(F)(F)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_fluorinated", "4,4-二氟环状碳酸酯，孪位双氟对照。"),
    ("BrEC", "O=C1OCC(Br)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_halogenated", "溴代环状碳酸酯，非氟卤素机理对照。"),
    ("BC", "O=C1OCC(CC)O1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "丁二醇碳酸酯，环上乙基取代。"),
    ("DMEC44", "O=C1OCC(C)(C)O1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "4,4-二甲基环状碳酸酯，孪位双甲基。"),
    ("GLC", "O=C1OCC(CO)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_functional", "甘油碳酸酯，羟基官能化对照。"),
    ("CATC", "O=C1Oc2ccccc2O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_aromatic", "邻苯二酚碳酸酯，芳香环张力极端点。"),
    ("TMC55", "O=C1OCC(C)(C)CO1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "六元环碳酸酯双甲基取代。"),
    ("DMEC45", "O=C1OC(C)C(C)O1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "4,5-二甲基环状碳酸酯，手性邻位取代。"),
    ("EthynylEC", "O=C1OCC(C#C)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_unsaturated", "乙炔基环状碳酸酯，炔键成膜对照。"),
    ("TFEEC", "O=C1OCC(CC(F)(F)F)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_fluorinated", "三氟乙基取代环状碳酸酯。"),
    ("CyanoEC", "O=C1OCC(C#N)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_functional", "氰基环状碳酸酯，吸电子取代对照。"),
    ("MeOEC", "O=C1OCC(OC)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_functional", "甲氧基环状碳酸酯，给电子取代对照。"),
    ("MeOEtEC", "O=C1OCC(COC)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_functional", "甲氧甲基环状碳酸酯，间隔给体对照。"),
    ("MeTMC", "O=C1OCC(C)CO1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "甲基六元环碳酸酯，环大小与取代。"),
    ("VinylTMC", "O=C1OCC(C=C)CO1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_unsaturated", "乙烯基六元环碳酸酯，不饱和环加长。"),
    ("FTMC", "O=C1OCC(F)CO1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_fluorinated", "氟代六元环碳酸酯，环大小与氟化。"),
    ("BuEC", "O=C1OCC(CCCC)O1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "丁基环状碳酸酯，长链取代端点。"),
    # -- ether: cyclic / acetal / fluorinated / unsaturated -----------------
    ("3MeTHF", "CC1CCOC1", "ether", "co-solvent",
     "explicit:ether_cyclic", "3-甲基四氢呋喃，环醚取代位点对照。"),
    ("25diMeTHF", "CC1CCC(C)O1", "ether", "co-solvent",
     "explicit:ether_cyclic", "2,5-二甲基四氢呋喃，双取代位阻。"),
    ("2MeDOL", "C1COC(C)O1", "ether", "co-solvent",
     "explicit:ether_cyclic", "2-甲基二氧戊环，缩醛碳取代。"),
    ("4MeDOL", "CC1COCO1", "ether", "co-solvent",
     "explicit:ether_cyclic", "4-甲基二氧戊环，邻位取代对照。"),
    ("13Dioxane", "C1COCOC1", "ether", "co-solvent",
     "explicit:ether_cyclic", "1,3-二氧六环，环状缩醛醚。"),
    ("13Dioxepane", "C1COCOCC1", "ether", "co-solvent",
     "explicit:ether_cyclic", "1,3-二氧七环，环大小扩展点。"),
    ("12Crown4", "C1COCCOCCOCCO1", "ether", "additive",
     "explicit:ether_crown", "12-冠-4，预组织四齿配位极端点。"),
    ("15Crown5", "C1COCCOCCOCCOCCO1", "ether", "additive",
     "explicit:ether_crown", "15-冠-5，预组织五齿配位。"),
    ("18Crown6", "C1COCCOCCOCCOCCOCCO1", "ether", "additive",
     "explicit:ether_crown", "18-冠-6，六齿配位上限。"),
    ("2EtTHF", "CCC1CCCO1", "ether", "co-solvent",
     "explicit:ether_cyclic", "2-乙基四氢呋喃，环醚链长对照。"),
    ("THP", "C1CCOCC1", "ether", "co-solvent",
     "explicit:ether_cyclic", "四氢吡喃，六元环单醚基线。"),
    ("2MeTHP", "CC1CCCCO1", "ether", "co-solvent",
     "explicit:ether_cyclic", "2-甲基四氢吡喃，六元环取代。"),
    ("22diMeTHF", "CC1(C)CCCO1", "ether", "co-solvent",
     "explicit:ether_cyclic", "2,2-二甲基四氢呋喃，孪位双甲基位阻。"),
    ("DEM", "CCOCOCC", "ether", "co-solvent",
     "explicit:ether_acetal", "二乙氧基甲烷，缩醛氧间距对照。"),
    ("DPrM", "CCCOCOCCC", "ether", "co-solvent",
     "explicit:ether_acetal", "二丙氧基甲烷，缩醛链长扩展。"),
    ("DMP", "COCC(C)OC", "ether", "co-solvent",
     "explicit:ether_chelating", "1,2-二甲氧基丙烷，甲基支化螯合醚。"),
    ("DEEP", "CCOC(C)OCC", "ether", "co-solvent",
     "explicit:ether_acetal", "1,1-二乙氧基乙烷，缩醛碳取代。"),
    ("22DMP", "COC(C)(C)OC", "ether", "co-solvent",
     "explicit:ether_acetal", "2,2-二甲氧基丙烷，孪位二甲基缩醛。"),
    ("MFE", "COC(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "三氟甲基甲醚，最小氟化醚。"),
    ("EFE", "CCOC(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "三氟甲基乙醚，氟化醚链长对照。"),
    ("FETFE", "COCC(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "2,2,2-三氟乙基甲醚，间隔氟化醚。"),
    ("TFEME", "COC(F)(F)C(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "四氟乙基甲醚，氟化醚中间梯度点。"),
    ("HFE7200", "CCOC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "乙基九氟丁基醚，强氟化弱给体。"),
    ("HFE7000", "COC(F)(F)C(F)(F)C(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "甲基七氟丙基醚，氟化程度梯度点。"),
    ("HFPM", "COC(F)(F)C(F)C(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "六氟丙基甲醚，支化氟链对照。"),
    ("BTFEE", "FC(F)(F)COCCOCC(F)(F)F", "ether", "co-solvent",
     "explicit:ether_fluorinated", "双三氟乙氧基乙烷，氟化螯合醚。"),
    ("DVE", "C=COC=C", "ether", "additive",
     "explicit:ether_unsaturated", "二乙烯醚，不饱和醚成膜对照。"),
    ("EVE", "CCOC=C", "ether", "additive",
     "explicit:ether_unsaturated", "乙基乙烯醚，单乙烯基醚。"),
    ("DAlE", "C=CCOCC=C", "ether", "additive",
     "explicit:ether_unsaturated", "二烯丙醚，烯丙位不饱和醚。"),
    ("23DHF", "C1CC=CO1", "ether", "additive",
     "explicit:ether_unsaturated", "2,3-二氢呋喃，环内不饱和醚。"),
    ("DHP", "C1CC=CCO1", "ether", "additive",
     "explicit:ether_unsaturated", "3,4-二氢吡喃，六元环不饱和醚。"),
    # -- ester: branched / lactone / diester / glycol-ether / fluorinated --
    ("IPA", "CC(C)OC(C)=O", "ester", "co-solvent",
     "explicit:ester_branched", "乙酸异丙酯，支链酯对照。"),
    ("IBA", "CC(C)COC(C)=O", "ester", "co-solvent",
     "explicit:ester_branched", "乙酸异丁酯，支链延长。"),
    ("SBA", "CCC(C)OC(C)=O", "ester", "co-solvent",
     "explicit:ester_branched", "乙酸仲丁酯，仲位取代端点。"),
    ("iPF", "CC(C)OC=O", "ester", "co-solvent",
     "explicit:ester_branched", "甲酸异丙酯，最小支链甲酸酯。"),
    ("iPP", "CC(C)OC(=O)CC", "ester", "co-solvent",
     "explicit:ester_branched", "丙酸异丙酯，支链丙酸酯。"),
    ("iBP", "CC(C)OC(=O)CCC", "ester", "co-solvent",
     "explicit:ester_branched", "丁酸异丙酯，支链丁酸酯。"),
    ("BPL", "O=C1CCO1", "ester", "additive",
     "explicit:ester_lactone", "β-丙内酯，四元环内酯张力极端点。"),
    ("CapL", "O=C1CCCCCO1", "ester", "co-solvent",
     "explicit:ester_lactone", "ε-己内酯，七元环内酯柔性端点。"),
    ("AAL", "CC1=CCC(=O)O1", "ester", "additive",
     "explicit:ester_lactone_unsaturated", "α-当归内酯，不饱和内酯。"),
    ("DMO", "COC(=O)C(=O)OC", "ester", "co-solvent",
     "explicit:ester_diester", "草酸二甲酯，双羰基邻位对照。"),
    ("DEO", "CCOC(=O)C(=O)OCC", "ester", "co-solvent",
     "explicit:ester_diester", "草酸二乙酯，双羰基链长对照。"),
    ("DMMal", "COC(=O)CC(=O)OC", "ester", "co-solvent",
     "explicit:ester_diester", "丙二酸二甲酯，间隔双羰基。"),
    ("DEMal", "CCOC(=O)CC(=O)OCC", "ester", "co-solvent",
     "explicit:ester_diester", "丙二酸二乙酯，间隔双羰基加链。"),
    ("DMSuc", "COC(=O)CCC(=O)OC", "ester", "co-solvent",
     "explicit:ester_diester", "丁二酸二甲酯，柔性二酯。"),
    ("DESuc", "CCOC(=O)CCC(=O)OCC", "ester", "co-solvent",
     "explicit:ester_diester", "丁二酸二乙酯，柔性二酯对照。"),
    ("DAdip", "COC(=O)CCCCC(=O)OC", "ester", "co-solvent",
     "explicit:ester_diester", "己二酸二甲酯，长链二酯柔性端点。"),
    ("DEAdip", "CCOC(=O)CCCCC(=O)OCC", "ester", "co-solvent",
     "explicit:ester_diester", "己二酸二乙酯，长链二酯对照。"),
    ("EGDA", "CC(=O)OCCOC(C)=O", "ester", "co-solvent",
     "explicit:ester_glycol", "乙二醇二乙酸酯，双酯桥连。"),
    ("PGDA", "CC(=O)OC(C)COC(C)=O", "ester", "co-solvent",
     "explicit:ester_glycol", "丙二醇二乙酸酯，支化双酯桥连。"),
    ("MOEA", "COCCOC(C)=O", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "2-甲氧基乙基乙酸酯，醚酯混合给体。"),
    ("EOEA", "CCOCCOC(C)=O", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "2-乙氧基乙基乙酸酯，醚酯加链。"),
    ("MEEA", "COCCOCCOC(C)=O", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "二甘醇单甲醚乙酸酯，长醚酯桥。"),
    ("MMOA", "COCC(=O)OC", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "甲氧基乙酸甲酯，α-醚酯。"),
    ("EMOA", "COCC(=O)OCC", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "甲氧基乙酸乙酯，α-醚酯链长。"),
    ("ML", "COC(=O)C(C)O", "ester", "co-solvent",
     "explicit:ester_hydroxy", "乳酸甲酯，羟基官能化对照。"),
    ("EL", "CCOC(=O)C(C)O", "ester", "co-solvent",
     "explicit:ester_hydroxy", "乳酸乙酯，羟基官能化链长。"),
    ("MMP", "COCCC(=O)OC", "ester", "co-solvent",
     "explicit:ester_glycol_ether", "3-甲氧基丙酸甲酯，β-醚酯。"),
    ("MTFA", "COC(=O)C(F)(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "三氟乙酸甲酯，强吸电子酯。"),
    ("ETFA", "CCOC(=O)C(F)(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "三氟乙酸乙酯，强吸电子加链。"),
    ("MDFA", "COC(=O)C(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "二氟乙酸甲酯，氟化梯度中间点。"),
    ("EDFA", "CCOC(=O)C(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "二氟乙酸乙酯，氟化梯度加链。"),
    ("TFEA", "FC(F)(F)COC(C)=O", "ester", "co-solvent",
     "explicit:ester_fluorinated", "2,2,2-三氟乙基乙酸酯，醇端氟化。"),
    ("PFPA", "COC(=O)C(F)(F)C(F)(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "五氟丙酸甲酯，长氟链酯。"),
    ("EFP", "CCOC(=O)CC(F)(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "3,3,3-三氟丙酸乙酯，β-氟化酯。"),
    ("VA", "CC(=O)OC=C", "ester", "additive",
     "explicit:ester_unsaturated", "乙酸乙烯酯，不饱和酯聚合对照。"),
    ("MAc", "COC(=O)C=C", "ester", "additive",
     "explicit:ester_unsaturated", "丙烯酸甲酯，共轭酯。"),
    ("EAc", "CCOC(=O)C=C", "ester", "additive",
     "explicit:ester_unsaturated", "丙烯酸乙酯，共轭酯加链。"),
    ("MMA", "COC(=O)C(C)=C", "ester", "additive",
     "explicit:ester_unsaturated", "甲基丙烯酸甲酯，α-甲基共轭酯。"),
    ("AllylAc", "CC(=O)OCC=C", "ester", "additive",
     "explicit:ester_unsaturated", "乙酸烯丙酯，烯丙位不饱和酯。"),
    ("MeCRO", "COC(=O)C=CC", "ester", "additive",
     "explicit:ester_unsaturated", "巴豆酸甲酯，内部双键酯。"),
    ("DAlOx", "C=CCOC(=O)C(=O)OCC=C", "ester", "additive",
     "explicit:ester_unsaturated", "草酸二烯丙酯，双键密度极端点。"),
    # -- nitrile: branched / ether / aromatic / fluorinated / unsaturated ---
    ("IVN", "CC(C)CC#N", "nitrile", "co-solvent",
     "explicit:nitrile_branched", "异戊腈，支链单腈。"),
    ("PvN", "CC(C)(C)C#N", "nitrile", "co-solvent",
     "explicit:nitrile_branched", "特戊腈，最大位阻单腈。"),
    ("2MeGN", "N#CC(C)CCC#N", "nitrile", "additive",
     "explicit:nitrile_branched", "2-甲基戊二腈，支化双腈。"),
    ("3MeGN", "N#CCC(C)CC#N", "nitrile", "additive",
     "explicit:nitrile_branched", "3-甲基戊二腈，支化位点对照。"),
    ("23DMeSN", "N#CC(C)C(C)C#N", "nitrile", "additive",
     "explicit:nitrile_branched", "2,3-二甲基丁二腈，双支化双腈。"),
    ("EPN", "CCOCCC#N", "nitrile", "co-solvent",
     "explicit:nitrile_ether", "3-乙氧基丙腈，醚腈混合给体。"),
    ("2EPrN", "CCOC(C)C#N", "nitrile", "co-solvent",
     "explicit:nitrile_ether", "2-乙氧基丙腈，α-醚腈。"),
    ("2MeOAN", "COCC#N", "nitrile", "co-solvent",
     "explicit:nitrile_ether", "甲氧基乙腈，最小醚腈。"),
    ("MEMN", "COCCOCC#N", "nitrile", "additive",
     "explicit:nitrile_ether", "二甘醇单甲醚腈，长醚腈桥。"),
    ("PhN", "N#Cc1ccccc1", "nitrile", "co-solvent",
     "explicit:nitrile_aromatic", "苯甲腈，芳香腈给体。"),
    ("2MePhN", "Cc1ccccc1C#N", "nitrile", "co-solvent",
     "explicit:nitrile_aromatic", "邻甲基苯甲腈，位阻取代。"),
    ("4MePhN", "Cc1ccc(cc1)C#N", "nitrile", "co-solvent",
     "explicit:nitrile_aromatic", "对甲基苯甲腈，给电子取代。"),
    ("PhCH2CN", "N#CCc1ccccc1", "nitrile", "co-solvent",
     "explicit:nitrile_aromatic", "苯乙腈，苄位间隔腈。"),
    ("TFAN", "N#CC(F)(F)F", "nitrile", "co-solvent",
     "explicit:nitrile_fluorinated", "三氟乙腈，强吸电子腈。"),
    ("TFPN", "N#CCC(F)(F)F", "nitrile", "co-solvent",
     "explicit:nitrile_fluorinated", "3,3,3-三氟丙腈，氟化腈间隔对照。"),
    ("CyPN", "N#CC1CCCC1", "nitrile", "co-solvent",
     "explicit:nitrile_cyclic", "环戊基甲腈，环状取代腈。"),
    ("CyHN", "N#CC1CCCCC1", "nitrile", "co-solvent",
     "explicit:nitrile_cyclic", "环己基甲腈，环大小对照。"),
    ("ACN", "N#CC=C", "nitrile", "additive",
     "explicit:nitrile_unsaturated", "丙烯腈，共轭不饱和腈。"),
    ("AllylCN", "N#CCC=C", "nitrile", "additive",
     "explicit:nitrile_unsaturated", "3-丁烯腈，烯丙位不饱和腈。"),
    # -- sulfone / sulfoxide ------------------------------------------------
    ("MPS", "CCCS(=O)(=O)C", "sulfone", "co-solvent",
     "explicit:sulfone_asymmetric", "甲基丙基砜，不对称砜链长。"),
    ("EPS", "CCS(=O)(=O)CCC", "sulfone", "co-solvent",
     "explicit:sulfone_asymmetric", "乙基丙基砜，不对称砜对照。"),
    ("2MeSL", "CC1CCCS1(=O)=O", "sulfone", "co-solvent",
     "explicit:sulfone_cyclic", "2-甲基环丁砜，环上取代位点。"),
    ("3MeSL", "O=S1(=O)CC(C)CC1", "sulfone", "co-solvent",
     "explicit:sulfone_cyclic", "3-甲基环丁砜，取代位点对照。"),
    ("EVS", "CCS(=O)(=O)C=C", "sulfone", "additive",
     "explicit:sulfone_unsaturated", "乙基乙烯基砜，不饱和砜。"),
    ("DVS", "C=CS(=O)(=O)C=C", "sulfone", "additive",
     "explicit:sulfone_unsaturated", "二乙烯基砜，双键砜端点。"),
    ("DPhSO2", "O=S(=O)(c1ccccc1)c1ccccc1", "sulfone", "additive",
     "explicit:sulfone_aromatic", "二苯砜，芳香砜位阻端点。"),
    ("MPhSO2", "CS(=O)(=O)c1ccccc1", "sulfone", "co-solvent",
     "explicit:sulfone_aromatic", "甲基苯基砜，芳香砜不对称。"),
    ("MESO", "CCS(C)=O", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_asymmetric", "甲基乙基亚砜，不对称亚砜。"),
    ("MPSO", "CCCS(C)=O", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_asymmetric", "甲基丙基亚砜，链长对照。"),
    ("2MeTHTO", "CC1CCCS1=O", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_cyclic", "2-甲基四氢噻吩氧化物，环上取代。"),
    ("3MeTHTO", "O=S1CC(C)CC1", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_cyclic", "3-甲基四氢噻吩氧化物，取代位点。"),
    ("DPhSO", "O=S(c1ccccc1)c1ccccc1", "sulfoxide", "additive",
     "explicit:sulfoxide_aromatic", "二苯亚砜，芳香亚砜端点。"),
    ("MPhSO", "CS(=O)c1ccccc1", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_aromatic", "甲基苯基亚砜，芳香亚砜不对称。"),
    ("EVSO", "CCS(=O)C=C", "sulfoxide", "additive",
     "explicit:sulfoxide_unsaturated", "乙基乙烯基亚砜，不饱和亚砜。"),
    # -- phosphate ---------------------------------------------------------
    ("TiPP", "CC(C)OP(=O)(OC(C)C)OC(C)C", "phosphate", "additive",
     "explicit:phosphate_branched", "磷酸三异丙酯，支链磷氧给体。"),
    ("TiBP", "CC(C)COP(=O)(OCC(C)C)OCC(C)C", "phosphate", "additive",
     "explicit:phosphate_branched", "磷酸三异丁酯，长支链磷氧给体。"),
    ("TCEP", "ClCCOP(=O)(OCCCl)OCCCl", "phosphate", "additive",
     "explicit:phosphate_halogenated", "磷酸三(2-氯乙基)酯，卤代阻燃对照。"),
    ("TPhP", "O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1", "phosphate", "additive",
     "explicit:phosphate_aromatic", "磷酸三苯酯，芳香磷氧端点。"),
    ("DEPM", "CCOP(=O)(OCC)OC", "phosphate", "additive",
     "explicit:phosphate_asymmetric", "甲基二乙基磷酸酯，不对称磷酸酯。"),
    ("DMPE", "COP(=O)(OC)OCC", "phosphate", "additive",
     "explicit:phosphate_asymmetric", "乙基二甲基磷酸酯，不对称对照。"),
    # -- sulfite / sultone --------------------------------------------------
    ("PSite", "CC1OS(=O)O1", "sulfite", "additive",
     "explicit:sulfite_cyclic", "亚硫酸丙烯酯，环状亚硫酸酯成膜。"),
    ("DMSite45", "CC1OS(=O)OC1C", "sulfite", "additive",
     "explicit:sulfite_cyclic", "4,5-二甲基亚硫酸乙烯酯，双取代。"),
    ("EtS", "O=S1(=O)CCO1", "sultone", "additive",
     "explicit:sultone_ring", "1,2-乙磺酸内酯，四元环磺酸内酯。"),
    ("BS", "O=S1(=O)CCCCO1", "sultone", "additive",
     "explicit:sultone_ring", "1,4-丁磺酸内酯，六元环磺酸内酯。"),
    ("PES", "O=S1(=O)CC=CO1", "sultone", "additive",
     "explicit:sultone_unsaturated", "丙烯磺酸内酯，不饱和磺酸内酯。"),
    ("MePS", "O=S1(=O)CC(C)CO1", "sultone", "additive",
     "explicit:sultone_substituted", "甲基丙磺酸内酯，环上取代。"),
    # -- siloxane ----------------------------------------------------------
    ("TMSOMe", "CO[Si](C)(C)C", "siloxane", "co-solvent",
     "explicit:siloxane_mono", "甲氧基三甲基硅烷，最小硅氧烷。"),
    ("TEOS", "CCO[Si](OCC)(OCC)OCC", "siloxane", "co-solvent",
     "explicit:siloxane_alkoxy", "正硅酸四乙酯，四烷氧基硅烷端点。"),
    ("TMOS", "CO[Si](OC)(OC)OC", "siloxane", "co-solvent",
     "explicit:siloxane_alkoxy", "正硅酸四甲酯，四烷氧基对照。"),
    ("DVTMDS", "C=C[Si](C)(C)O[Si](C)(C)C=C", "siloxane", "co-solvent",
     "explicit:siloxane_unsaturated", "1,3-二乙烯基四甲基二硅氧烷。"),
    ("PhTMDS", "c1ccc(cc1)[Si](C)(C)O[Si](C)(C)c1ccccc1", "siloxane", "co-solvent",
     "explicit:siloxane_aromatic", "1,3-二苯基四甲基二硅氧烷。"),
    # -- second wave: fill under-represented families and the fluorinated axis --
    ("MBS", "CCCCS(=O)(=O)C", "sulfone", "co-solvent",
     "explicit:sulfone_asymmetric", "甲基丁基砜，不对称砜链长端点。"),
    ("EBS", "CCCCS(=O)(=O)CC", "sulfone", "co-solvent",
     "explicit:sulfone_asymmetric", "乙基丁基砜，砜链长对照。"),
    ("DiPS", "CC(C)S(=O)(=O)C(C)C", "sulfone", "co-solvent",
     "explicit:sulfone_branched", "二异丙基砜，支链砜位阻。"),
    ("2Sulfolene", "O=S1(=O)C=CCC1", "sulfone", "additive",
     "explicit:sulfone_cyclic_unsaturated", "2-环丁烯砜，环内不饱和砜。"),
    ("3MeSulfolene", "CC1=CCCS1(=O)=O", "sulfone", "additive",
     "explicit:sulfone_cyclic_unsaturated", "3-甲基环丁烯砜，不饱和砜取代。"),
    ("DIPSO", "CC(C)S(=O)C(C)C", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_branched", "二异丙基亚砜，支链亚砜位阻。"),
    ("MBSO", "CCCCS(=O)C", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_asymmetric", "甲基丁基亚砜，亚砜链长端点。"),
    ("EBSO", "CCCCS(=O)CC", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_asymmetric", "乙基丁基亚砜，链长对照。"),
    ("THPO", "O=S1CCCCC1", "sulfoxide", "co-solvent",
     "explicit:sulfoxide_cyclic", "四氢噻喃氧化物，六元环亚砜。"),
    ("DHxP", "CCCCCCOP(=O)(OCCCCCC)OCCCCCC", "phosphate", "additive",
     "explicit:phosphate_chain", "磷酸三己酯，长链磷酸酯柔性端点。"),
    ("DEPhP", "CCOP(=O)(OCC)Oc1ccccc1", "phosphate", "additive",
     "explicit:phosphate_aromatic", "乙基二苯基磷酸酯，芳香磷氧混合。"),
    ("TBEP", "CCCCOCCOCCOP(=O)(OCCOCCOCCCC)OCCOCCOCCCC", "phosphate", "additive",
     "explicit:phosphate_ether", "磷酸三(2-丁氧乙基)酯，醚链磷酸酯。"),
    ("DMDMOS", "CO[Si](C)(C)OC", "siloxane", "co-solvent",
     "explicit:siloxane_alkoxy", "二甲基二甲氧基硅烷，双烷氧基硅烷。"),
    ("TBOS", "CCCCO[Si](OCCCC)(OCCCC)OCCCC", "siloxane", "co-solvent",
     "explicit:siloxane_alkoxy", "正硅酸四丁酯，长链四烷氧基端点。"),
    ("TEtDDS", "CCO[Si](C)(C)O[Si](C)(C)OCC", "siloxane", "co-solvent",
     "explicit:siloxane_alkoxy", "1,3-二乙氧基四甲基二硅氧烷。"),
    ("PeS", "O=S1(=O)CCCCCO1", "sultone", "additive",
     "explicit:sultone_ring", "1,5-戊磺酸内酯，七元环磺酸内酯。"),
    ("3MeBS", "CC1CCS(=O)(=O)O1", "sultone", "additive",
     "explicit:sultone_substituted", "3-甲基丁磺酸内酯，环上取代对照。"),
    ("EtSite", "CCC1OS(=O)O1", "sulfite", "additive",
     "explicit:sulfite_cyclic", "4-乙基亚硫酸乙烯酯，环上取代。"),
    ("DMESite44", "CC1(C)OS(=O)O1", "sulfite", "additive",
     "explicit:sulfite_cyclic", "4,4-二甲基亚硫酸乙烯酯，孪位双甲基。"),
    ("13Dioxathiane", "O=S1OCCCO1", "sulfite", "additive",
     "explicit:sulfite_cyclic", "1,3,2-二氧硫杂六环，六元环亚硫酸酯。"),
    ("PhEC", "O=C1OCC(c2ccccc2)O1", "cyclic_carbonate", "additive",
     "explicit:cyclic_carbonate_aromatic", "4-苯基环状碳酸酯，芳香取代。"),
    ("EtTMC", "O=C1OCC(CC)CO1", "cyclic_carbonate", "co-solvent",
     "explicit:cyclic_carbonate_substituted", "5-乙基六元环碳酸酯，环上乙基。"),
    ("TFEPC", "CCCOC(=O)OCC(F)(F)F", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "丙基三氟乙基碳酸酯，氟化线性加链。"),
    ("HFIPC", "COC(=O)OC(C(F)(F)F)C(F)(F)F", "linear_carbonate", "co-solvent",
     "explicit:carbonate_fluorinated", "六氟异丙基碳酸酯，高氟密度端点。"),
    ("EOMe", "CCOCCOC", "ether", "co-solvent",
     "explicit:ether_chelating", "1-乙氧基-2-甲氧基乙烷，不对称双齿醚。"),
    ("MPN2", "COCCOCCC#N", "nitrile", "additive",
     "explicit:nitrile_ether", "3-(2-甲氧乙氧基)丙腈，长醚腈桥。"),
    ("ETFBA", "CCOC(=O)CCC(F)(F)F", "ester", "co-solvent",
     "explicit:ester_fluorinated", "4,4,4-三氟丁酸乙酯，γ-氟化酯。"),
    ("iBIB", "CC(C)COC(=O)C(C)C", "ester", "co-solvent",
     "explicit:ester_branched", "异丁酸异丁酯，双支链酯。"),
]


# ---------------------------------------------------------------------------
# Declared homologous series (the "同家族内部系统取代" axis of v2 section 5.3)
# ---------------------------------------------------------------------------
# Each builder yields (name, smiles, family, role, rule, note) and is bounded so
# that no single scaffold floods the pool. The series are the systematic
# substitution axes the dataset design explicitly asks for, not filler.
def _series_linear_carbonates():
    names = {
        (1, 1): "DMC", (1, 2): "EMC", (1, 3): "MPC", (1, 4): "MBC", (1, 5): "MPeC",
        (2, 2): "DEC", (2, 3): "EPC", (2, 4): "EBC", (2, 5): "EPeC",
        (3, 3): "DPrC", (3, 4): "PBC", (3, 5): "PPeC",
        (4, 4): "DBC", (4, 5): "BPeC",
        (5, 5): "DPeC",
    }
    for (n1, n2) in sorted(names):
        yield (names[(n1, n2)], "C" * n1 + "OC(=O)O" + "C" * n2,
               "linear_carbonate", "co-solvent",
               "series:linear_carbonate_alkyl",
               "线性碳酸酯同系物（烷基链长 %d/%d），系统取代轴。" % (n1, n2))


def _series_mononitriles():
    names = {2: "AN", 3: "PN", 4: "BN", 5: "VLN", 6: "HxN",
             7: "HpN", 8: "OcN"}
    for n in sorted(names):
        yield (names[n], "C" * (n - 1) + "C#N", "nitrile", "co-solvent",
               "series:mononitrile_chain",
               "单腈同系物（碳数 %d），链长系统取代轴。" % n)


def _series_dinitriles():
    names = {1: "MN", 2: "SN", 3: "GN", 4: "ADN",
             5: "PmN", 6: "SuN", 7: "AzN"}
    for k in sorted(names):
        yield (names[k], "N#C" + "C" * k + "C#N", "nitrile", "additive",
               "series:dinitrile_chain",
               "双腈同系物（亚甲基数 %d），螯合间距系统取代轴。" % k)


def _series_alkyl_esters(series_id, names, template):
    """Yield one alkyl-ester homologous series ("C"*n + template)."""
    for n in sorted(names):
        yield (names[n], "C" * n + template, "ester", "co-solvent",
               "series:alkyl_ester_%s" % series_id,
               "%s 同系物（烷基碳数 %d），酯类链长系统取代轴。" % (series_id, n))


def _series_glymes():
    names = {1: "DME", 2: "G2", 3: "G3", 4: "G4", 5: "G5", 6: "G6", 7: "G7"}
    for n in sorted(names):
        # CH3-O-(CH2CH2O)_n-CH3 : n=1 -> DME, n=4 -> TEGDME
        yield (names[n], "CO" + "CCO" * n + "C", "ether", "co-solvent",
               "series:glyme_chain",
               "甘醇醚同系物（配位氧数 %d），配位数系统取代轴。" % (n + 1))


def _series_dialkyl_ethers():
    labels = {2: "DEE", 3: "DPE", 4: "DBE", 5: "DPeE", 6: "DHE", 7: "DHpE"}
    for n in sorted(labels):
        yield (labels[n], "C" * n + "O" + "C" * n, "ether", "co-solvent",
               "series:dialkyl_ether_symmetric",
               "对称二烷基醚同系物（烷基碳数 %d）。" % n)


def _series_methyl_alkyl_ethers():
    labels = {2: "EME", 3: "MPE", 4: "MBE", 5: "MPeE", 6: "MHE", 7: "MHpE"}
    for n in sorted(labels):
        yield (labels[n], "CO" + "C" * n, "ether", "co-solvent",
               "series:methyl_alkyl_ether",
               "甲基烷基醚同系物（另一烷基碳数 %d）。" % n)


def _series_phosphates():
    labels = {1: "TMP", 2: "TEP", 3: "TPrP", 4: "TBP", 5: "TPeP"}
    for n in sorted(labels):
        r = "C" * n
        yield (labels[n], r + "OP(=O)(O" + r + ")O" + r, "phosphate", "additive",
               "series:trialkyl_phosphate",
               "磷酸三烷基酯同系物（烷基碳数 %d）。" % n)


def _series_sulfones():
    labels = {1: "DMS", 2: "DES", 3: "DPS", 4: "DBS", 5: "DPeS"}
    for n in sorted(labels):
        yield (labels[n], "C" * n + "S(=O)(=O)" + "C" * n, "sulfone", "co-solvent",
               "series:dialkyl_sulfone",
               "对称二烷基砜同系物（烷基碳数 %d）。" % n)


def _series_sulfoxides():
    labels = {2: "DESO", 3: "DPSO", 4: "DBSO", 5: "DPeSO"}
    for n in sorted(labels):
        yield (labels[n], "C" * n + "S(=O)" + "C" * n, "sulfoxide", "co-solvent",
               "series:dialkyl_sulfoxide",
               "对称二烷基亚砜同系物（烷基碳数 %d）。" % n)


def _series_sulfites():
    labels = {1: "DMSite", 2: "DESite", 3: "DPSite", 4: "DBSite"}
    for n in sorted(labels):
        yield (labels[n], "C" * n + "OS(=O)O" + "C" * n, "sulfite", "additive",
               "series:dialkyl_sulfite",
               "二烷基亚硫酸酯同系物（烷基碳数 %d）。" % n)


def series_entries():
    out = []
    out.extend(_series_linear_carbonates())
    out.extend(_series_mononitriles())
    out.extend(_series_dinitriles())
    out.extend(_series_alkyl_esters(
        "acetate",
        {1: "MA", 2: "EA", 3: "PA", 4: "BA", 5: "PeA", 6: "HxA"},
        "OC(C)=O"))
    out.extend(_series_alkyl_esters(
        "formate",
        {1: "MF", 2: "EF", 3: "PF", 4: "BF", 5: "PeF", 6: "HxF"},
        "OC=O"))
    out.extend(_series_alkyl_esters(
        "propionate",
        {1: "MP", 2: "EP", 3: "PP", 4: "BP", 5: "PeP", 6: "HxP"},
        "OC(=O)CC"))
    out.extend(_series_alkyl_esters(
        "butyrate",
        {1: "MB", 2: "EB", 3: "PB", 4: "BB", 5: "PeB"},
        "OC(=O)CCC"))
    out.extend(_series_glymes())
    out.extend(_series_dialkyl_ethers())
    out.extend(_series_methyl_alkyl_ethers())
    out.extend(_series_phosphates())
    out.extend(_series_sulfones())
    out.extend(_series_sulfoxides())
    out.extend(_series_sulfites())
    return out


# ---------------------------------------------------------------------------
# RDKit helpers
# ---------------------------------------------------------------------------
def _rdkit():
    rd = bm._import_rdkit()
    if rd is None:
        raise SystemExit(
            "ERROR: RDKit is required to build the WP2 pool (canonical SMILES, "
            "InChIKey, fingerprints). Install rdkit in this interpreter."
        )
    from rdkit.Chem import AllChem, DataStructs, inchi  # noqa: F401
    rd = dict(rd)
    rd["AllChem"] = AllChem
    rd["DataStructs"] = DataStructs
    rd["inchi"] = inchi
    return rd


def canonical_smiles(rd, mol):
    return rd["Chem"].MolToSmiles(mol)


def inchikey(rd, mol):
    return rd["inchi"].MolToInchiKey(mol)


def formal_charge(rd, mol):
    return int(rd["Chem"].GetFormalCharge(mol))


def flexibility_class(rotatable):
    if rotatable <= 0:
        return "rigid"
    if rotatable <= 2:
        return "semi_flexible"
    if rotatable <= 4:
        return "flexible"
    return "very_flexible"


def _ring_classes(rd, mol):
    """Return (has_aliphatic_ring, carboaromatic_atom_indices).

    A ring counts as ``cyclic`` only when at least one of its bonds is
    non-aromatic: the frozen convention labels diphenyl carbonate ``linear``
    even though it carries two phenyl rings, so aromatic rings alone do not make
    a molecule cyclic. ``carboaromatic_atom_indices`` collects the atoms of
    all-carbon aromatic rings, which are excluded from the ``unsaturated`` tag
    (a phenyl ring is ``aromatic``, not ``unsaturated``).
    """
    ri = mol.GetRingInfo()
    has_aliphatic_ring = False
    carboaromatic = set()
    for atom_ring in ri.AtomRings():
        bonds = []
        for k in range(len(atom_ring)):
            a = atom_ring[k]
            b = atom_ring[(k + 1) % len(atom_ring)]
            bond = mol.GetBondBetweenAtoms(a, b)
            if bond is not None:
                bonds.append(bond)
        if not bonds:
            continue
        all_aromatic = all(bond.GetIsAromatic() for bond in bonds)
        all_carbon = all(mol.GetAtomWithIdx(i).GetSymbol() == "C" for i in atom_ring)
        if all_aromatic and all_carbon:
            carboaromatic.update(atom_ring)
        else:
            # Any ring that is not an all-carbon aromatic ring counts as a
            # structural ring: an aliphatic ring, or a heteroaromatic one
            # (vinylene carbonate is cyclic, diphenyl carbonate is "linear").
            has_aliphatic_ring = True
    return has_aliphatic_ring, carboaromatic


def _has_cc_multiple_bond(rd, mol, carboaromatic):
    """True for a C=C / C#C outside an all-carbon aromatic ring.

    The probe is Kekulized so that an aromatic-perceived heterocycle (e.g.
    vinylene carbonate) still exposes its C=C as a double bond.
    """
    Chem = rd["Chem"]
    probe = Chem.Mol(mol)
    try:
        Chem.Kekulize(probe, clearAromaticFlags=True)
    except Exception:  # pragma: no cover - kekulization failure falls back
        probe = mol
    for bond in probe.GetBonds():
        if bond.GetBondType() not in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
            continue
        begin = bond.GetBeginAtom()
        end = bond.GetEndAtom()
        if begin.GetSymbol() != "C" or end.GetSymbol() != "C":
            continue
        if begin.GetIdx() in carboaromatic and end.GetIdx() in carboaromatic:
            continue
        return True
    return False


def _has_acetal(rd, mol):
    """Acyclic O-C-O centre: two single-bonded O, no carbonyl at that carbon.

    The no-double-bond guard is what separates a real acetal (DMM) from the
    carbonate / ester carbonyl carbon, whose two or three oxygens also sit on
    one carbon but are sp2.
    """
    Chem = rd["Chem"]
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C" or atom.IsInRing():
            continue
        bonds = list(atom.GetBonds())
        if any(bond.GetBondType() != Chem.BondType.SINGLE for bond in bonds):
            continue
        oxygen_neighbours = [n for n in atom.GetNeighbors() if n.GetSymbol() == "O"]
        if len(oxygen_neighbours) >= 2 and len(oxygen_neighbours) == len(bonds):
            return True
    return False


def derive_tags(rd, mol, descriptor):
    """Derive functionalization tags from the molecular graph.

    The rule set reproduces the frozen tags of the 58 registered molecules
    except where those files contradict their own documented convention
    (``flexible`` is documented as ``rotatable_bonds >= 4`` in
    ``config/scientific_definitions.yaml``); the build records every deviation
    in the manifest instead of silently re-defining the convention.
    """
    Chem = rd["Chem"]
    tags = []
    atoms = list(mol.GetAtoms())
    symbols = [a.GetSymbol() for a in atoms]

    has_aliphatic_ring, carboaromatic = _ring_classes(rd, mol)
    tags.append("cyclic" if has_aliphatic_ring else "linear")

    if any(s == "F" for s in symbols):
        tags.append("fluorinated")
    if any(s in ("Cl", "Br", "I") for s in symbols):
        tags.append("halogenated")

    if carboaromatic:
        tags.append("aromatic")
    if _has_cc_multiple_bond(rd, mol, carboaromatic):
        tags.append("unsaturated")

    if any(s == "S" for s in symbols):
        tags.append("sulfur_containing")
    if any(s == "P" for s in symbols):
        tags.append("phosphorus_containing")
    if any(s == "Si" for s in symbols):
        tags.append("silicon_containing")

    if _has_acetal(rd, mol):
        tags.append("acetal")

    if descriptor["n_single_o"] and descriptor["n_n"]:
        tags.append("mixed_donor")

    if descriptor["rotatable_bonds"] >= 4:
        tags.append("flexible")

    if _has_chelating_pair(rd, mol):
        tags.append("chelating")

    # Stable, documented order.
    order = ["linear", "cyclic", "chelating", "flexible", "fluorinated",
             "halogenated", "unsaturated", "aromatic", "acetal",
             "sulfur_containing", "phosphorus_containing",
             "silicon_containing", "mixed_donor"]
    unique = [t for t in order if t in set(tags)]
    return "|".join(unique)


def _has_chelating_pair(rd, mol):
    """True when two O/N donors can plausibly chelate one Li+.

    Rule (validated against the frozen 58): consider every pair of O/N donor
    atoms. A pair sharing one common neighbour is geminal -- the shared atom
    pins their mutual angle -- and is rejected, *except* when that shared atom
    is an acyclic sp3 carbon, which is exactly the acetal O-C-O motif (DMM is
    chelating, DOL is not). Otherwise accept when the graph distance lies in
    [3, 8] bonds.
    """
    Chem = rd["Chem"]
    donors = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in ("O", "N")]
    if len(donors) < 2:
        return False
    for i in range(len(donors)):
        for j in range(i + 1, len(donors)):
            a, b = donors[i], donors[j]
            neighbours_a = {n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors()}
            neighbours_b = {n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors()}
            common = neighbours_a & neighbours_b
            if common:
                for shared in common:
                    atom = mol.GetAtomWithIdx(shared)
                    if atom.GetSymbol() != "C" or atom.IsInRing():
                        continue
                    if all(bond.GetBondType() == Chem.BondType.SINGLE
                           for bond in atom.GetBonds()):
                        return True  # acyclic sp3 acetal centre
                continue  # geminal through a carbonyl / ring / hetero centre
            path = Chem.GetShortestPath(mol, a, b)
            if path and 3 <= len(path) - 1 <= 8:
                return True
    return False


def morgan_fp(rd, mol, radius=2):
    """Counting Morgan fingerprint.

    Count-based (not bit-based) on purpose: a bit vector is blind to how many
    times an environment occurs, so every member of an alkyl homologous series
    collapses onto the same bits and two genuinely different molecules would be
    reported at distance 0. The count fingerprint keeps the multiplicity and
    therefore stays sensitive to chain length, which is exactly the axis the
    pool varies.
    """
    return rd["AllChem"].GetMorganFingerprint(mol, radius)


def tanimoto_distance(rd, fp_a, fp_b):
    return 1.0 - float(rd["DataStructs"].TanimotoSimilarity(fp_a, fp_b))


# ---------------------------------------------------------------------------
# Loading the frozen layers
# ---------------------------------------------------------------------------
def _read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_frozen_layers():
    """Return the 58 registered rows as build inputs, tagged by layer."""
    rows = []
    for raw in _read_csv(CORE_CSV):
        rows.append({
            "mol_id": raw["mol_id"],
            "name": raw["name"],
            "smiles": raw["smiles"],
            "family": raw["family"],
            "role": raw["role"],
            "tags": raw["functionalization_tags"],
            "reason": raw["reason_included"],
            "source_layer": "existing_core",
            "source_rule": "frozen:core_set.csv",
        })
    for raw in _read_csv(BROAD_CSV):
        rows.append({
            "mol_id": raw["mol_id"],
            "name": raw["name"],
            "smiles": raw["smiles"],
            "family": raw["family"],
            "role": raw["role"],
            "tags": raw["functionalization_tags"],
            "reason": raw["pool_reason"],
            "source_layer": "existing_broad",
            "source_rule": "frozen:broad_pool.csv",
        })
    return rows


def new_candidates():
    """Return every declared new candidate, explicit first then series."""
    out = []
    for name, smiles, family, role, rule, note in EXPLICIT:
        out.append(dict(name=name, smiles=smiles, family=family, role=role,
                        rule=rule, reason=note, source_layer="wp2_explicit"))
    for name, smiles, family, role, rule, note in series_entries():
        out.append(dict(name=name, smiles=smiles, family=family, role=role,
                        rule=rule, reason=note, source_layer="wp2_series"))
    return out


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
def build_pool(rd, *, verbose=False):
    """Build the full pool rows plus diagnostics. Deterministic."""
    frozen = load_frozen_layers()
    candidates = new_candidates()

    # ---- validate + derive for the frozen layers -------------------------
    frozen_out = []
    by_inchikey = {}
    for entry in frozen:
        mol = rd["Chem"].MolFromSmiles(entry["smiles"])
        if mol is None:
            raise SystemExit("frozen SMILES does not parse: %r" % entry["smiles"])
        key = inchikey(rd, mol)
        if key in by_inchikey:
            raise SystemExit("duplicate frozen InChIKey %s (%s)" % (key, entry["name"]))
        descriptor = bm.descriptors_from_rdkit(rd, entry["smiles"])
        fp = morgan_fp(rd, mol)
        row = {
            "mol_id": entry["mol_id"],
            "name": entry["name"],
            "smiles": entry["smiles"],
            "canonical_smiles": canonical_smiles(rd, mol),
            "inchikey": key,
            "family": entry["family"],
            "role": entry["role"],
            "donor_atoms": descriptor["donor_atoms"],
            "donor_count": descriptor["donor_count"],
            "formal_charge": formal_charge(rd, mol),
            "n_heavy": descriptor["n_heavy"],
            "mw": descriptor["mw"],
            "rotatable_bonds": descriptor["rotatable_bonds"],
            "flexibility_class": flexibility_class(descriptor["rotatable_bonds"]),
            "tpsa": descriptor["tpsa"],
            "functionalization_tags": entry["tags"],   # frozen, verbatim
            "source_layer": entry["source_layer"],
            "source_rule": entry["source_rule"],
            "pool_reason": entry["reason"],
            "_fp": fp,
        }
        frozen_out.append(row)
        by_inchikey[key] = row["mol_id"]

    core_rows = [r for r in frozen_out if r["source_layer"] == "existing_core"]

    # ---- validate + derive for the new candidates -----------------------
    accepted = []
    rejected = []
    duplicates = []
    seen_names = {r["name"] for r in frozen_out}
    for entry in candidates:
        mol = rd["Chem"].MolFromSmiles(entry["smiles"])
        if mol is None:
            rejected.append((entry["name"], entry["smiles"], "SMILES does not parse"))
            continue
        if "." in rd["Chem"].MolToSmiles(mol):
            rejected.append((entry["name"], entry["smiles"], "multi-fragment SMILES"))
            continue
        descriptor = bm.descriptors_from_rdkit(rd, entry["smiles"])
        key = inchikey(rd, mol)
        if key in by_inchikey:
            duplicates.append((entry["name"], by_inchikey[key], key))
            continue
        if entry["name"] in seen_names:
            rejected.append((entry["name"], entry["smiles"], "name collision"))
            continue
        if entry["family"] not in FAMILIES:
            rejected.append((entry["name"], entry["smiles"],
                             "family outside controlled vocabulary"))
            continue
        if entry["role"] not in ROLES:
            rejected.append((entry["name"], entry["smiles"],
                             "role outside controlled vocabulary"))
            continue
        fp = morgan_fp(rd, mol)
        row = {
            "mol_id": None,  # assigned below
            "name": entry["name"],
            "smiles": entry["smiles"],
            "canonical_smiles": canonical_smiles(rd, mol),
            "inchikey": key,
            "family": entry["family"],
            "role": entry["role"],
            "donor_atoms": descriptor["donor_atoms"],
            "donor_count": descriptor["donor_count"],
            "formal_charge": formal_charge(rd, mol),
            "n_heavy": descriptor["n_heavy"],
            "mw": descriptor["mw"],
            "rotatable_bonds": descriptor["rotatable_bonds"],
            "flexibility_class": flexibility_class(descriptor["rotatable_bonds"]),
            "tpsa": descriptor["tpsa"],
            "functionalization_tags": derive_tags(rd, mol, descriptor),
            "source_layer": entry["source_layer"],
            "source_rule": entry["rule"],
            "pool_reason": entry["reason"],
            "_fp": fp,
        }
        seen_names.add(entry["name"])
        by_inchikey[key] = "<new>"
        accepted.append(row)

    # Deterministic IDs: family, then source layer, then name.
    accepted.sort(key=lambda r: (r["family"], r["source_layer"], r["name"]))
    for index, row in enumerate(accepted, start=1):
        row["mol_id"] = "P%03d" % index

    pool = frozen_out + accepted

    # ---- structural distances -------------------------------------------
    core_fps = [(r["mol_id"], r["_fp"]) for r in core_rows]
    pool_fps = [(r["mol_id"], r["_fp"]) for r in pool]
    for row in pool:
        fp = row["_fp"]
        best_core = min((tanimoto_distance(rd, fp, cfp), cid) for cid, cfp in core_fps)
        row["structural_distance_to_core"] = round(best_core[0], 4)
        row["nearest_core_id"] = best_core[1]
        best_pool = None
        for cid, cfp in pool_fps:
            if cid == row["mol_id"]:
                continue
            dist = tanimoto_distance(rd, fp, cfp)
            if best_pool is None or dist < best_pool[0]:
                best_pool = (dist, cid)
        row["structural_distance_to_pool"] = round(best_pool[0], 4)
        row["nearest_pool_id"] = best_pool[1]

    diagnostics = {
        "n_frozen": len(frozen_out),
        "n_candidates_declared": len(candidates),
        "n_accepted": len(accepted),
        "n_pool": len(pool),
        "rejected": rejected,
        "duplicates": duplicates,
    }
    if verbose:
        for name, smiles, why in rejected:
            print("  [REJECT] %-10s %-14s %s" % (name, smiles, why))
        for name, existing, key in duplicates:
            print("  [DEDUP ] %-10s == %s (%s)" % (name, existing, key))
    return pool, diagnostics


def render_csv(rows, columns):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in columns})
    return buf.getvalue()


# ---------------------------------------------------------------------------
# Coverage analysis
# ---------------------------------------------------------------------------
DONOR_BINS = ("1", "2", "3", "4+")


def donor_bin(donor_count):
    if donor_count is None:
        return None
    if donor_count >= 4:
        return "4+"
    return str(donor_count)


def coverage_cells(rows):
    cells = defaultdict(int)
    for row in rows:
        cells[(row["family"], donor_bin(row["donor_count"]),
               row["flexibility_class"])] += 1
    return cells


def distance_stats(rows, key):
    """min / median / max plus threshold counts for one distance column.

    The median is ``statistics.median`` (the mean of the two central values for
    an even count). An earlier revision used the upper middle element, which
    reported 0.410 where the standard definition gives 0.409 on the same data --
    two different numbers for one quantity is exactly the ambiguity this helper
    exists to remove.
    """
    values = sorted(float(row[key]) for row in rows)
    if not values:
        return {"n": 0, "min": None, "median": None, "max": None,
                "lt_0_05": 0, "lt_0_10": 0, "gt_0_70": 0}
    return {
        "n": len(values),
        "min": round(values[0], 4),
        "median": round(float(statistics.median(values)), 4),
        "max": round(values[-1], 4),
        "lt_0_05": sum(1 for value in values if value < 0.05),
        "lt_0_10": sum(1 for value in values if value < 0.10),
        "gt_0_70": sum(1 for value in values if value > 0.70),
    }


def new_layer_rows(rows):
    return [row for row in rows if row["source_layer"].startswith("wp2_")]


def cmd_stats(rd):
    """Print every ledger-derivable number the report cites.

    This exists so a reviewer can recompute any quoted figure in one command
    instead of trusting the prose: report numbers must come from the products,
    and a number that cannot be reproduced should not be cited at all.
    """
    pool, diagnostics = build_pool(rd)
    core18 = [row for row in pool if row["source_layer"] == "existing_core"]
    core_sel = select_core(pool)
    new = new_layer_rows(pool)

    by_layer = Counter(row["source_layer"] for row in pool)
    print("WP2 cheap pool statistics -- every value is computed from the products")
    print("")
    print("fingerprint            : counting Morgan (rdkit GetMorganFingerprint), radius 2")
    print("distance               : 1 - Tanimoto")
    print("nearest-neighbour rule : minimum over every OTHER pool member (self excluded)")
    print("")
    print("[scale]")
    print("  pool rows            : %d" % len(pool))
    for layer in ("existing_core", "existing_broad", "wp2_explicit", "wp2_series"):
        print("    %-18s : %d" % (layer, by_layer.get(layer, 0)))
    print("  new layer (wp2_*)    : %d" % len(new))
    print("  core selection       : %d" % len(core_sel))
    print("  deduplicated         : %d" % len(diagnostics["duplicates"]))
    print("")
    for label, key in (("[structural_distance_to_pool]", "structural_distance_to_pool"),
                       ("[structural_distance_to_core]", "structural_distance_to_core")):
        print(label)
        for name, subset in (("all %d" % len(pool), pool),
                             ("new %d" % len(new), new)):
            stats = distance_stats(subset, key)
            print("  %-9s min %.4f  median %.4f  max %.4f  <0.05 %d  <0.10 %d  >0.70 %d"
                  % (name, stats["min"], stats["median"], stats["max"],
                     stats["lt_0_05"], stats["lt_0_10"], stats["gt_0_70"]))
        print("")
    print("[coverage]")
    pool_cells = coverage_cells(pool)
    core_cells = coverage_cells(core18)
    print("  joint cells pool/core18 : %d / %d" % (len(pool_cells), len(core_cells)))
    print("  cells core18 lacks      : %d" % len(set(pool_cells) - set(core_cells)))
    print("  core18 cells uncovered  : %d" % len(set(core_cells) - set(pool_cells)))
    for label, subset in (("pool", pool), ("core18", core18)):
        bins = Counter(donor_bin(row["donor_count"]) for row in subset)
        flex = Counter(row["flexibility_class"] for row in subset)
        print("  %-7s donor 1/2/3/4+ : %d/%d/%d/%d"
              % (label, bins["1"], bins["2"], bins["3"], bins["4+"]))
        print("  %-7s flexibility    : rigid %d / semi %d / flexible %d / very %d"
              % (label, flex["rigid"], flex["semi_flexible"],
                 flex["flexible"], flex["very_flexible"]))
    print("  families pool/core18    : %d / %d"
          % (len({row["family"] for row in pool}),
             len({row["family"] for row in core18})))
    print("  fluorinated rows        : %d across %d families"
          % (sum(1 for row in pool if "fluorinated" in row["functionalization_tags"]),
             len({row["family"] for row in pool
                  if "fluorinated" in row["functionalization_tags"]})))
    print("")
    print("[core cost, cost_proxy = n_heavy + 2*rotatable_bonds]")
    core18_cost = sum(cost_proxy(row) for row in core18)
    core_cost = sum(row["cost_proxy"] for row in core_sel)
    pool_cost = sum(cost_proxy(row) for row in pool)
    print("  core18 %d | core %d | pool %d | core/pool %.1f%%"
          % (core18_cost, core_cost, pool_cost, 100.0 * core_cost / pool_cost))
    return 0


def build_coverage_report(pool, core18, diagnostics, core_sel):
    families = sorted({row["family"] for row in pool})
    lines = []
    add = lines.append

    add("# WP2 cheap-pool 化学空间覆盖分析")
    add("")
    add("> 本文件由 `scripts/build_wp2_pool.py` 确定性生成，请勿手改。")
    add("")
    add("## 1. 规模与分层")
    add("")
    add("| 层级 | 分子数 | 来源 |")
    add("|---|---|---|")
    add("| 第一层：已冻结 seed core | %d | `data/metadata/core_set.csv` |" % len(core18))
    n_frozen_broad = diagnostics["n_frozen"] - len(core18)
    add("| 已冻结 broad pool | %d | `data/metadata/broad_pool.csv` |" % n_frozen_broad)
    add("| **第三层：WP2 cheap pool 合计** | **%d** | 本脚本 |" % diagnostics["n_pool"])
    add("| 其中新增候选 | %d | 显式 %d + 同系物 %d |"
        % (diagnostics["n_accepted"],
           sum(1 for r in pool if r["source_layer"] == "wp2_explicit"),
           sum(1 for r in pool if r["source_layer"] == "wp2_series")))
    add("")
    add("去重与拒收：声明候选 %d 条，按 InChIKey 与已注册 58 个分子及彼此去重，"
        "剔除重复 %d 条、拒收 %d 条，接受 %d 条。"
        % (diagnostics["n_candidates_declared"],
           len(diagnostics["duplicates"]),
           len(diagnostics["rejected"]),
           diagnostics["n_accepted"]))
    add("")
    add("## 2. family 覆盖")
    add("")
    add("| family | pool n | 占比 | core18 n | 新增 n | fluorinated | unsaturated | cyclic |")
    add("|---|---|---|---|---|---|---|---|")
    for family in families:
        members = [r for r in pool if r["family"] == family]
        n = len(members)
        n_core = sum(1 for r in core18 if r["family"] == family)
        n_new = sum(1 for r in members if r["mol_id"].startswith("P"))
        n_flu = sum(1 for r in members if "fluorinated" in r["functionalization_tags"])
        n_uns = sum(1 for r in members if "unsaturated" in r["functionalization_tags"])
        n_cyc = sum(1 for r in members if "cyclic" in r["functionalization_tags"])
        add("| %s | %d | %.1f%% | %d | %d | %d | %d | %d |"
            % (family, n, 100.0 * n / len(pool), n_core, n_new, n_flu, n_uns, n_cyc))
    add("")
    add("## 3. 配位能力轴（donor_count）")
    add("")
    add("| donor_count bin | pool n | core18 n |")
    add("|---|---|---|")
    for b in DONOR_BINS:
        add("| %s | %d | %d |" % (b,
                                  sum(1 for r in pool if donor_bin(r["donor_count"]) == b),
                                  sum(1 for r in core18 if donor_bin(r["donor_count"]) == b)))
    add("")
    add("## 4. 柔性轴（flexibility_class）")
    add("")
    add("| class | rotatable_bonds | pool n | core18 n |")
    add("|---|---|---|---|")
    bounds = {"rigid": "0", "semi_flexible": "1-2",
              "flexible": "3-4", "very_flexible": "5+"}
    for cls in FLEXIBILITY_CLASSES:
        add("| %s | %s | %d | %d |" % (cls, bounds[cls],
                                       sum(1 for r in pool if r["flexibility_class"] == cls),
                                       sum(1 for r in core18 if r["flexibility_class"] == cls)))
    add("")
    add("## 5. 三轴联合覆盖（family × donor_count × flexibility）")
    add("")
    pool_cells = coverage_cells(pool)
    core_cells = coverage_cells(core18)
    only_core = sorted(set(core_cells) - set(pool_cells))
    filled = sorted(set(pool_cells) - set(core_cells))
    add("联合单元（cell）总数：pool %d 个，core18 %d 个。" % (len(pool_cells), len(core_cells)))
    add("")
    add("- pool 相对 core18 **新增覆盖**的 cell 数：**%d**" % len(filled))
    add("- pool **未覆盖**而 core18 已有的 cell 数：%d" % len(only_core))
    add("")
    add("新增覆盖的 cell（family / donor_bin / flexibility）：")
    add("")
    add("| family | donor_bin | flexibility | pool 中有几个 |")
    add("|---|---|---|---|")
    for cell in filled:
        add("| %s | %s | %s | %d |" % (cell[0], cell[1], cell[2], pool_cells[cell]))
    add("")
    add("## 6. 结构冗余度量（到最近 pool 成员的 Tanimoto 距离）")
    add("")
    distances = [r["structural_distance_to_pool"] for r in new_layer_rows(pool)]
    distances_sorted = sorted(distances)
    if distances_sorted:
        add("新增候选 %d 个；到最近 pool 成员距离：min=%.3f，median=%.3f，max=%.3f。"
            % (len(distances),
               distances_sorted[0],
               statistics.median(distances_sorted),
               distances_sorted[-1]))
        near = [r for r in pool if r["mol_id"].startswith("P")
                and r["structural_distance_to_pool"] < 0.10]
        add("")
        add("距离 < 0.10（近重复预警）的新增候选：%d 个。" % len(near))
        if near:
            add("")
            add("| mol_id | name | nearest_pool_id | distance |")
            add("|---|---|---|---|")
            for row in sorted(near, key=lambda r: r["structural_distance_to_pool"]):
                add("| %s | %s | %s | %.4f |"
                    % (row["mol_id"], row["name"], row["nearest_pool_id"],
                       row["structural_distance_to_pool"]))
    add("")
    add("## 7. 与已冻结 18 分子集的关系（结构距离）")
    add("")
    core_dists = [r["structural_distance_to_core"] for r in new_layer_rows(pool)]
    if core_dists:
        core_sorted = sorted(core_dists)
        add("新增候选到 core18 的最小距离：min=%.3f，median=%.3f，max=%.3f。"
            % (core_sorted[0], statistics.median(core_sorted), core_sorted[-1]))
        add("")
        beyond = [r for r in pool if r["mol_id"].startswith("P")
                  and r["structural_distance_to_core"] > 0.70]
        add("到 core18 距离 > 0.70（化学空间显著外推）的新增候选：%d 个，"
            "它们是最能检验 cheap proxy 外推能力的点。" % len(beyond))
        if beyond:
            add("")
            add("| mol_id | name | family | nearest_core_id | distance |")
            add("|---|---|---|---|---|")
            for row in sorted(beyond, key=lambda r: -r["structural_distance_to_core"])[:25]:
                add("| %s | %s | %s | %s | %.3f |"
                    % (row["mol_id"], row["name"], row["family"],
                       row["nearest_core_id"], row["structural_distance_to_core"]))
    add("")
    add("## 8. 第二层 core 集（%d 个）选择依据" % len(core_sel))
    add("")
    tiers = Counter(row["selection_tier"] for row in core_sel)
    add("### 8.1 分层构成")
    add("")
    add("| tier | n | 入选依据 |")
    add("|---|---|---|")
    add("| Tier1 | %d | 第一层 18 个 seed core 全部保留，保证与已发布 P0 结果及历史审计链逐分子可比 |"
        % tiers.get("Tier1", 0))
    add("| Tier2 | %d | `physics_completion_v1_extension` 已冻结待算分子（B09/B24/B37/B38/B39），"
        "不进 core 会使已冻结的扩展定义失效 |" % tiers.get("Tier2", 0))
    add("| Tier3 | %d | 贪心填补 (family × donor_bin × flexibility) 联合单元，"
        "优先覆盖 core18 尚缺的 cell，同增益时取成本低且离 core18 远的点 |"
        % tiers.get("Tier3", 0))
    add("| Tier4 | %d | 家族均衡与结构多样性补足（优先当前家族计数少、到 core18 距离大的点） |"
        % tiers.get("Tier4", 0))
    add("")

    # 与已有 12/18 分子集的关系
    main_ids = []
    phys = REPO_ROOT / "data" / "metadata" / "physics_completion_set.csv"
    if phys.exists():
        for raw in _read_csv(phys):
            # The CSV carries three cohorts; only the `main` cohort is "the 12".
            if raw.get("cohort") == "main" and raw.get("in_main") == "true":
                main_ids.append(raw["mol_id"])
    core18_ids = [row["mol_id"] for row in core18]
    core_ids = [row["mol_id"] for row in core_sel]
    seed_not_main = [mid for mid in core18_ids if mid not in main_ids]

    add("### 8.2 与已有 18 / 12 分子集的关系")
    add("")
    add("| 集合 | n | 与 core 的关系 |")
    add("|---|---|---|")
    add("| physics_completion_v1 主集 | %d | 全部包含在 core 中（Tier1），P0 数字直接复用账本 |"
        % len(main_ids))
    add("| 第一层 seed core | %d | 全部包含在 core 中（Tier1） |" % len(core18_ids))
    add("| physics_completion extension | %d | 其中 5 个新增（B09/B24/B37/B38/B39）以 Tier2 进入 core；"
        "另 6 个本就在 18 seed 内 |" % len(EXTENSION_MOL_IDS))
    add("| 本 core 集 | %d | 18 seed + 5 冻结扩展 + %d 新增 |"
        % (len(core_sel), len(core_sel) - len(core18_ids) - len(EXTENSION_MOL_IDS)))
    add("")
    add("主集 12 个之外的 6 个 seed（%s）本就在 18 个之内，因此 core 与已发布结果的交集是"
        "完整的前 18 个分子，不存在口径漂移。" % "、".join(seed_not_main))
    add("")

    # 覆盖度
    pool_cells = coverage_cells(pool)
    core_cells = coverage_cells(core_sel)
    add("### 8.3 覆盖度")
    add("")
    add("- 联合单元（family × donor_bin × flexibility）cell 数：pool **%d**，"
        "core 集覆盖 **%d**（core18 仅 %d）。"
        % (len(pool_cells), len(core_cells), len(coverage_cells(core18))))
    add("- core 覆盖的家族数：**%d / %d**。" % (len({r["family"] for r in core_sel}),
                                               len({r["family"] for r in pool})))
    covered_families = sorted({row["family"] for row in core_sel})
    add("- core 家族分布：%s。"
        % "，".join("%s %d" % (fam, sum(1 for r in core_sel if r["family"] == fam))
                    for fam in covered_families))
    add("")

    # 成本
    add("### 8.4 成本约束")
    add("")
    add("成本代理 `cost_proxy = n_heavy + 2 × rotatable_bonds`（重原子数主导 SCF/几何成本，"
        "可旋转键放大构象搜索）。")
    add("")
    core_costs = sorted(row["cost_proxy"] for row in core_sel)
    pool_costs = sorted(cost_proxy(row) for row in pool)
    tier1_costs = [cost_proxy(row) for row in pool if row["source_layer"] == "existing_core"]
    add("| 集合 | n | 成本代理中位数 | 总量 |")
    add("|---|---|---|---|")
    add("| 第一层 18 seed | %d | %.0f | %d |"
        % (len(tier1_costs), statistics.median(tier1_costs), sum(tier1_costs)))
    add("| **本 core 集** | %d | %.0f | **%d** |"
        % (len(core_costs), statistics.median(core_costs), sum(core_costs)))
    add("| 全 cheap pool | %d | %.0f | %d |"
        % (len(pool_costs), statistics.median(pool_costs), sum(pool_costs)))
    add("")
    add("core 集把配对计算量控制在 pool 的 %.0f%%（成本代理口径），同时拿到 %d/%d 的联合单元覆盖。"
        % (100.0 * sum(core_costs) / sum(pool_costs), len(core_cells), len(pool_cells)))
    add("")

    # 预算降级
    add("### 8.5 预算紧张时的确定性降级")
    add("")
    first60 = [row for row in core_sel if row["priority_rank"] <= 60]
    sixty_families = {row["family"] for row in first60}
    sixty_cells = coverage_cells(first60)
    tier12 = [row for row in core_sel if row["selection_tier"] in ("Tier1", "Tier2")]
    add("`wp2_core_selection.csv` 的 `priority_rank` 就是优先级顺序，"
        "直接截断即可得到一个仍然合法的 core 集：")
    add("")
    add("| 预算档 | 取法 | n | 家族覆盖 | 联合单元 cell |")
    add("|---|---|---|---|---|")
    add("| 满额 | priority_rank ≤ 72 | %d | %d/11 | %d |"
        % (len(core_sel), len({r["family"] for r in core_sel}), len(core_cells)))
    add("| 紧张 | priority_rank ≤ 60 | %d | %d/11 | %d |"
        % (len(first60), len(sixty_families), len(sixty_cells)))
    add("| 最低（仍保全家族） | Tier1 + Tier2 | %d | %d/11 | %d |"
        % (len(tier12), len({r["family"] for r in tier12}), len(coverage_cells(tier12))))
    add("")
    add("`included_in_core60` 列直接标出了 60 档成员，共 %d 个。"
        "不能只保留 Tier1（18 个）：那样会丢掉 sulfite / sultone / siloxane 三个家族，"
        "家族覆盖降到 8/11——这也是把 5 个已冻结扩展分子放进 Tier2 的原因。"
        "该分层与 v2.1 突发预案“新分子计算成本超预算时先保证 60 个 core”一致。"
        % len(first60))
    add("")

    add("## 9. 已知局限")
    add("")
    add("- 不含阴离子/盐（LiPF6、LiFSI 等）；对象是候选小分子/共溶剂/添加剂（v2 §2.1）。")
    add("- `structural_distance` 是 2D 指纹量，不含构象依赖的极性/极化率；后者由 xTB P0 层产出。")
    add("- `chelating` 由几何图规则（非孪位、3-8 键）导出；与冻结 58 个分子的一致性见 manifest。")
    add("- `structural_distance_to_core` 对 18 个 core 分子本身恒为 0（到自身），"
        "它衡量的是**新增候选**离已有 benchmark 多远，不要跨这两类混用。")
    add("- `smiles` 列保留作者手写串（与冻结 CSV 的字节约定一致），"
        "`canonical_smiles` 是 RDKit 规范化结果；两者只差书写形式，InChIKey 相同。")
    add("- `formal_charge` 全为 0：候选池只含中性母分子，阴离子/盐按 v2 §2.1 不在范围内。")
    add("- ether 家族占比偏高是刻意的（甘醇醚配位数序列 + 氟化醚弱给体轴），"
        "做 family 级统计时必须显式加权说明，不得按分子数直接加权。")
    add("")

    # ---- errata -----------------------------------------------------------
    new = new_layer_rows(pool)
    pool_stats = distance_stats(new, "structural_distance_to_pool")
    core_stats = distance_stats(new, "structural_distance_to_core")
    bins = Counter(donor_bin(row["donor_count"]) for row in pool)
    flex = Counter(row["flexibility_class"] for row in pool)

    add("## 10. 勘误：数值口径修正")
    add("")
    add("t7 报告早期引用的下列数值取自**历史中间态构建**，**已作废**，不应再被引用。"
        "右列由当前产物直接计算，可用一条命令复算：")
    add("")
    add("```bash")
    add("python scripts/build_wp2_pool.py --stats")
    add("```")
    add("")
    add("| 项目 | 曾引用（作废，附来源） | 现行（可复算） |")
    add("|---|---|---|")
    add("| `structural_distance_to_pool` min（新增层） | 0.083 — 320 分子版本（裁 C7–C10 链之前，计数指纹） "
        "| **%.4f** |" % pool_stats["min"])
    add("| `structural_distance_to_pool` median（新增层） | 0.398 — 同上 320 分子版本 "
        "| **%.4f** |" % pool_stats["median"])
    add("| pool 的 donor_count 分布 1/2/3/4+ | 77/111/90/42 — 320 分子版本（四项合计 320） "
        "| **%d/%d/%d/%d**（合计 %d） |"
        % (bins["1"], bins["2"], bins["3"], bins["4+"], len(pool)))
    add("| pool 的柔性分布 rigid/半/柔/极柔 | 84/106/62/68 — 320 分子版本（四项合计 320） "
        "| **%d/%d/%d/%d**（合计 %d） |"
        % (flex["rigid"], flex["semi_flexible"], flex["flexible"],
           flex["very_flexible"], len(pool)))
    add("| 到 core18 距离 >0.70 的新增候选 | 95 — 320 分子版本**且用位向量指纹**"
        "（该版本 min=0.000，是位向量对链长不敏感造成的假重复） "
        "| **%d** |" % core_stats["gt_0_70"])
    add("")
    add("作废原因：① 320 分子版本包含后被裁掉的 C7–C10 长链同系物，池规模与所有分布随之变化；"
        "② 早期用 Morgan **位向量** 指纹，对链长不敏感、会把不同的同系物算成距离 0，"
        "已改为**计数型**指纹。现行口径见第 6、7 节。")
    add("")
    add("纪律：本文件与任何汇报中引用的数值，必须能由 `--stats` 或本文件的生成过程复算；"
        "无法复现的数字不得引用。")
    add("")
    add("**口径分工**（免得后人拿 4 位去对 3 位报「不一致」）：`--stats` 是**唯一复算入口**，"
        "打印未取整的合值（如 0.0968 / 0.4088）；本文件是**渲染值**，按 3 位小数呈现"
        "（0.097 / 0.409）。两者是同一口径的两种精度，不是两个数——要判定一致性，"
        "以 `--stats` 的输出为准，或把本文件的渲染值四舍五入后比对。")
    add("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Core selection (second layer)
# ---------------------------------------------------------------------------
# Molecules already frozen for computation by physics_completion_v1_extension.
EXTENSION_MOL_IDS = ("B37", "B38", "B39", "B24", "B09")

CORE_TARGET = 72


def cost_proxy(row):
    """Cheap ordering proxy for paired-computation cost.

    n_heavy dominates the SCF/geometry cost; rotatable bonds multiply the
    conformer search. The proxy is only used to break ties, never to exclude a
    coverage-critical molecule.
    """
    return row["n_heavy"] + 2 * row["rotatable_bonds"]


def select_core(pool):
    """Deterministic stratified core selection.

    Tier 1: the 18 frozen seed molecules (benchmark continuity).
    Tier 2: the extension molecules already frozen for computation.
    Tier 3: greedy coverage fill over (family, donor_bin, flexibility) cells.
    Tier 4: family-balanced diversity fill to reach CORE_TARGET.
    """
    by_id = {row["mol_id"]: row for row in pool}
    selected = {}
    reasons = {}

    for row in pool:
        if row["source_layer"] == "existing_core":
            selected[row["mol_id"]] = row
            reasons[row["mol_id"]] = "Tier1：第一层 seed core，保留基准连续性与历史审计链。"

    for mol_id in EXTENSION_MOL_IDS:
        row = by_id.get(mol_id)
        if row is None:
            continue
        selected[mol_id] = row
        reasons[mol_id] = ("Tier2：physics_completion_v1_extension 已冻结待算分子，"
                           "必须进入 core 以免冻结定义失效。")

    def cells_of(rows):
        return coverage_cells(rows)

    covered = cells_of(list(selected.values()))
    candidates = [row for row in pool if row["mol_id"] not in selected]

    # Tier 3: greedy coverage of (family, donor_bin, flexibility) cells.
    while len(selected) < CORE_TARGET and candidates:
        best = None
        for row in candidates:
            cell = (row["family"], donor_bin(row["donor_count"]),
                    row["flexibility_class"])
            gain = 1 if cell not in covered else 0
            key = (gain, -cost_proxy(row), -row["structural_distance_to_core"],
                   row["mol_id"])
            if best is None or key > best[0]:
                best = (key, row)
        if best is None or best[0][0] == 0:
            break
        row = best[1]
        selected[row["mol_id"]] = row
        cell = (row["family"], donor_bin(row["donor_count"]),
                row["flexibility_class"])
        covered[cell] += 1
        candidates.remove(row)
        reasons[row["mol_id"]] = ("Tier3：填补 core 尚未覆盖的联合单元 "
                                  "(family=%s, donor=%s, flexibility=%s)。"
                                  % cell)

    # Tier 4: family-balanced diversity fill.
    families = sorted({row["family"] for row in pool})
    while len(selected) < CORE_TARGET and candidates:
        counts = Counter(row["family"] for row in selected.values())
        best = None
        for row in candidates:
            family_count = counts[row["family"]]
            key = (-family_count, -row["structural_distance_to_core"],
                   cost_proxy(row), row["mol_id"])
            if best is None or key > best[0]:
                best = (key, row)
        if best is None:
            break
        row = best[1]
        selected[row["mol_id"]] = row
        candidates.remove(row)
        reasons[row["mol_id"]] = ("Tier4：family 均衡与结构多样性补足（%s 家族在 core 中"
                                  "仍偏少，且该点到 core18 距离 %.3f）。"
                                  % (row["family"], row["structural_distance_to_core"]))

    # Order: seed core first, then extension, then new by family/name.
    order = {row["mol_id"]: i for i, row in enumerate(pool)}
    tier = {}
    for mol_id in selected:
        if reasons[mol_id].startswith("Tier1"):
            tier[mol_id] = 1
        elif reasons[mol_id].startswith("Tier2"):
            tier[mol_id] = 2
        elif reasons[mol_id].startswith("Tier3"):
            tier[mol_id] = 3
        else:
            tier[mol_id] = 4
    ordered_ids = sorted(selected, key=lambda m: (tier[m], order[m]))

    out = []
    for mol_id in ordered_ids:
        row = selected[mol_id]
        out.append({
            "priority_rank": len(out) + 1,
            "included_in_core60": "true",
            "mol_id": row["mol_id"],
            "name": row["name"],
            "family": row["family"],
            "role": row["role"],
            "donor_count": row["donor_count"],
            "rotatable_bonds": row["rotatable_bonds"],
            "flexibility_class": row["flexibility_class"],
            "functionalization_tags": row["functionalization_tags"],
            "selection_tier": "Tier%d" % tier[mol_id],
            "cost_proxy": cost_proxy(row),
            "reason": reasons[mol_id],
        })
    # The ordered list IS the priority order, so a budget squeeze means
    # truncating it: priority_rank <= 60 is already a valid 60-molecule core.
    for row in out:
        row["included_in_core60"] = "true" if row["priority_rank"] <= 60 else "false"
    return out


# ---------------------------------------------------------------------------
# Manifest / check / CLI
# ---------------------------------------------------------------------------
def _sha256_bytes(payload):
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path):
    return _sha256_bytes(Path(path).read_bytes())


# ---------------------------------------------------------------------------
# Pinned interpreter guard (task t19)
# ---------------------------------------------------------------------------
#: The one interpreter this layer supports. This is not a preference: a
#: different rdkit build changes the ETKDG embedding, which changes P0 geometry
#: and therefore breaks byte identity with the committed table.
PINNED_PYTHON = (3, 10)
PINNED_VERSIONS = {"rdkit": "2026.09.1", "scipy": "1.15.3", "numpy": "2.2.6"}

BOOTSTRAP_HINT = (
    "WP2 cheap layer supports Python 3.10.11 + rdkit 2026.09.1 + scipy 1.15.3 + "
    "numpy 2.2.6 only.\n"
    "Fix:\n"
    "  1) pwsh ./scripts/bootstrap_wp2_env.ps1   "
    "(verifies the 4 wheel sha256 and rebuilds .deps-wp2)\n"
    "  2) $env:PYTHONPATH = '<workspace>/.deps-wp2'\n"
    "  3) run again with the Python 3.10 interpreter\n"
    ".venv (Python 3.12) is NOT supported for WP2 products -- do not regenerate "
    "there: a different rdkit changes ETKDG embedding and breaks byte identity."
)


def environment_report(*, need_scipy=True, python_version=None, module_versions=None):
    """Compare this interpreter with the pin, without raising.

    ``python_version`` and ``module_versions`` can be injected so the decision
    logic is testable: the guard is exactly the thing that must fail closed, so
    its verdict has to be checkable without actually launching a wrong
    interpreter.
    """
    if python_version is None:
        python_version = tuple(sys.version_info[:2])
    elif isinstance(python_version, str):
        parts = python_version.split(".")
        python_version = (int(parts[0]), int(parts[1]))
    python_version = tuple(python_version[:2])

    required = ["rdkit", "numpy"] + (["scipy"] if need_scipy else [])
    if module_versions is None:
        resolved = {}
        for name in required:
            try:
                module = __import__(name)
                resolved[name] = getattr(module, "__version__", None)
            except Exception:  # pragma: no cover - the absent case is a result
                resolved[name] = None
    else:
        resolved = {name: module_versions.get(name) for name in required}

    problems = []
    if python_version != PINNED_PYTHON:
        problems.append("python is %d.%d, pinned %d.%d"
                        % (python_version[0], python_version[1],
                           PINNED_PYTHON[0], PINNED_PYTHON[1]))
    for name in required:
        expected = PINNED_VERSIONS[name]
        actual = resolved.get(name)
        if actual is None:
            problems.append("%s is not importable (pinned %s)" % (name, expected))
        elif actual != expected:
            problems.append("%s is %s, pinned %s" % (name, actual, expected))

    return {
        "python": "%d.%d" % python_version,
        "expected_python": "%d.%d" % PINNED_PYTHON,
        "checked_modules": required,
        "versions": resolved,
        "expected_versions": {name: PINNED_VERSIONS[name] for name in required},
        "matches": not problems,
        "problems": problems,
    }


def require_pinned_environment(entry, *, need_scipy=True, **overrides):
    """Exit with the bootstrap instructions when the interpreter is not pinned.

    There is no fallback and no silent downgrade: an unpinned interpreter is
    refused, because producing a table that merely *looks* the same is the exact
    failure this guard exists to prevent.
    """
    report = environment_report(need_scipy=need_scipy, **overrides)
    if report["matches"]:
        return report
    detail = "\n".join("  - " + problem for problem in report["problems"])
    raise SystemExit(
        "%s: refusing to run outside the pinned WP2 environment.\n%s\n%s"
        % (entry, detail, BOOTSTRAP_HINT)
    )


def environment_pin():
    """The interpreter / package set the products are pinned to.

    This block IS compared by ``--check``: building under another rdkit version
    changes the ETKDG embedding and therefore the geometry, so a mismatch must
    fail closed instead of silently producing a table that looks the same but
    is not byte-identical. Machine-specific paths live in
    ``runtime_environment`` instead, which is excluded from the comparison.
    """
    pinned = {"python": platform.python_version()}
    for name in ("rdkit", "scipy", "numpy"):
        try:
            module = __import__(name)
            pinned[name] = getattr(module, "__version__", None)
        except Exception:  # pragma: no cover
            pinned[name] = None
    pinned["pinned_by"] = (
        "Lead ruling (t7): the WP2 cheap layer is pinned to Python 3.10.11 + "
        "rdkit 2026.09.1 + scipy 1.15.3, reached through the .deps-wp2 --target "
        "tree. Products must not be regenerated under a different interpreter: "
        "an rdkit version change alters the ETKDG embedding and breaks byte "
        "identity with the committed table."
    )
    return pinned


def _tool_versions():
    versions = {}
    # Resolve the source tree explicitly: whether ``electrolyte_ranking`` is
    # importable must not depend on how the caller happened to set sys.path,
    # otherwise the manifest would differ between an interactive run and pytest.
    src = REPO_ROOT / "src"
    if src.is_dir() and str(src) not in sys.path:
        sys.path.insert(0, str(src))
    try:
        from electrolyte_ranking import xtb as xtb_mod
        versions["xtb_module_frozen_gfn"] = getattr(xtb_mod, "FROZEN_GFN", None)
    except Exception:  # pragma: no cover
        versions["xtb_module_frozen_gfn"] = None
    return versions


def _wheel_hashes():
    """sha256 of the offline wheels this environment was installed from.

    Recorded so the dependency set is auditable even though the install target
    lives outside the repository. Missing stores are simply skipped -- the block
    reports what was actually found rather than assuming a machine layout.
    """
    candidates = [
        WORKSPACE / ".venv-review-20261103" / "wheels",
        REPO_ROOT / ".venv" / "wheels",
    ]
    wanted = {"rdkit", "scipy", "numpy", "pillow"}
    hashes = {}
    for directory in candidates:
        if not directory.is_dir():
            continue
        for path in sorted(directory.glob("*.whl")):
            project = path.name.split("-")[0].lower()
            if project in wanted:
                hashes.setdefault(path.name, _sha256_file(path))
    return hashes


def runtime_environment():
    """Record the interpreter and the out-of-repository dependency tree.

    The task runs against a ``pip --target`` dependency directory that sits
    beside the repository rather than inside it. That makes it durable for this
    machine but invisible to a clean clone, so it is recorded explicitly here
    instead of being allowed to become a hidden dependency: anyone rebuilding
    must recreate the same interpreter + wheel set or the products may shift.
    """
    installed = {}
    for name in ("rdkit", "scipy", "numpy"):
        try:
            module = __import__(name)
            installed[name] = getattr(module, "__version__", None)
        except Exception:  # pragma: no cover - absent package is a fact to record
            installed[name] = None

    dependency_root = ""
    for entry in os.environ.get("PYTHONPATH", "").split(os.pathsep):
        if entry and Path(entry).is_dir():
            dependency_root = entry
            break

    outside_repo = False
    outside_workspace = False
    if dependency_root:
        try:
            resolved = Path(dependency_root).resolve()
            outside_repo = not resolved.is_relative_to(REPO_ROOT.resolve())
            outside_workspace = not resolved.is_relative_to(WORKSPACE.resolve())
        except Exception:  # pragma: no cover
            outside_repo = True
            outside_workspace = True

    return {
        "python": platform.python_version(),
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "installed_versions": installed,
        "dependency_root": dependency_root,
        # "outside the repo" is the property that matters: the git repository is
        # REPO_ROOT (电解液溶剂HB-Code/), so a dependency tree beside it is
        # invisible to a clean clone even though it sits inside the workspace.
        "dependency_root_outside_repo": outside_repo,
        "dependency_root_outside_workspace": outside_workspace,
        "offline_wheels_sha256": _wheel_hashes(),
        "hidden_dependency_warning": (
            "The dependency_root above is a pip --target directory OUTSIDE the git "
            "repository (电解液溶剂HB-Code/). It is recorded for auditability, NOT as "
            "an install contract: a clean clone cannot reproduce these products "
            "without recreating this interpreter and wheel set. Never rely on it "
            "silently -- add the packages to the project environment instead."
        ),
    }


def build_all(rd):
    pool, diagnostics = build_pool(rd)
    core18 = [row for row in pool if row["source_layer"] == "existing_core"]
    core_sel = select_core(pool)

    pool_csv = render_csv(pool, POOL_COLUMNS)
    core_csv = render_csv(core_sel, CORE_SEL_COLUMNS)
    coverage = build_coverage_report(pool, core18, diagnostics, core_sel)

    # Tag-agreement audit against the frozen 58 (append-only evidence).
    agreement = _tag_agreement(rd, pool)

    manifest = {
        "schema": "wp2-cheap-pool-manifest/v1",
        "task": "t7",
        "built_by": "scripts/build_wp2_pool.py",
        "script_sha256": _sha256_file(Path(__file__)),
        "inputs": {
            "data/metadata/core_set.csv": _sha256_file(CORE_CSV),
            "data/metadata/broad_pool.csv": _sha256_file(BROAD_CSV),
            "data/metadata/physics_completion_set.csv":
                _sha256_file(REPO_ROOT / "data" / "metadata" / "physics_completion_set.csv"),
            "scripts/build_metadata.py": _sha256_file(Path(bm.__file__)),
        },
        "outputs": {
            "wp2_cheap_pool.csv": {
                "sha256": _sha256_bytes(pool_csv.encode("utf-8")),
                "n_rows": len(pool),
            },
            "wp2_core_selection.csv": {
                "sha256": _sha256_bytes(core_csv.encode("utf-8")),
                "n_rows": len(core_sel),
            },
            "wp2_coverage_report.md": {
                "sha256": _sha256_bytes(coverage.encode("utf-8")),
            },
        },
        "counts": {
            "pool_total": diagnostics["n_pool"],
            "frozen_total": diagnostics["n_frozen"],
            "frozen_core": len(core18),
            "frozen_broad": diagnostics["n_frozen"] - len(core18),
            "new_accepted": diagnostics["n_accepted"],
            "new_explicit": sum(1 for r in pool if r["source_layer"] == "wp2_explicit"),
            "new_series": sum(1 for r in pool if r["source_layer"] == "wp2_series"),
            "deduplicated": len(diagnostics["duplicates"]),
            "rejected": len(diagnostics["rejected"]),
            "core_selection": len(core_sel),
        },
        "families": sorted({row["family"] for row in pool}),
        "duplicates": diagnostics["duplicates"],
        "rejected": diagnostics["rejected"],
        "tag_agreement_with_frozen": agreement,
        "tag_agreement_disposition": {
            "ledger": "outputs/physics_completion_v2/wp0e_label_discrepancy/"
                      "LABEL_DISCREPANCY_LEDGER.md",
            "task": "t15 (WP0-E)",
            "ruling": (
                "B16/B30/B32: rotatable_bonds >= 4 but 'flexible' omitted -> assignment "
                "error -> revised in a versioned file (frozen CSVs untouched). "
                "B28: graph distance would imply 'chelating' but conformer geometry "
                "(O...N min 3.88 A -> ~152 deg bite) refutes it -> label retained, no flip."
            ),
        },
        "tools": _tool_versions(),
        "environment_pin": environment_pin(),
        "runtime_environment": runtime_environment(),
        "descriptor_conventions": "scripts/build_metadata.py (frozen)",
        "structural_distance": "1 - Tanimoto(counting Morgan r=2)",
        "note": "outputs are products; re-run the script instead of hand-editing",
    }
    manifest_text = json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
    return {
        POOL_CSV: pool_csv,
        CORE_SEL_CSV: core_csv,
        COVERAGE_MD: coverage,
        MANIFEST_JSON: manifest_text,
    }


def _tag_agreement(rd, pool):
    """Compare derived tags with the frozen authored tags on the 58 seeds."""
    frozen = [row for row in pool
              if row["source_layer"] in ("existing_core", "existing_broad")]
    disagreements = []
    for row in frozen:
        mol = rd["Chem"].MolFromSmiles(row["smiles"])
        descriptor = bm.descriptors_from_rdkit(rd, row["smiles"])
        derived = set(derive_tags(rd, mol, descriptor).split("|"))
        authored = set(row["functionalization_tags"].split("|"))
        # The frozen files use the legacy tag names verbatim.
        if "linear" in authored or "cyclic" in authored:
            pass
        missing = sorted(derived - authored)
        extra = sorted(authored - derived)
        if missing or extra:
            disagreements.append({
                "mol_id": row["mol_id"],
                "name": row["name"],
                "derived_only": missing,
                "authored_only": extra,
            })
    return {
        "n_checked": len(frozen),
        "n_agree": len(frozen) - len(disagreements),
        "n_disagree": len(disagreements),
        "disagreements": disagreements,
    }


def cmd_write(rd):
    payloads = build_all(rd)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for path, text in payloads.items():
        path.write_bytes(text.encode("utf-8"))
        print("wrote %s (%d lines)" % (path, text.count("\n")))
    return 0


def _for_check(path, text):
    """The part of a product that must be byte-identical on any machine.

    The manifest carries a ``runtime_environment`` block (interpreter, the
    out-of-repository dependency tree, offline wheel hashes). That block records
    *where* the build ran, not *what* was built, so it is excluded from the
    reproducibility comparison -- otherwise ``--check`` could only ever pass on
    one machine. Everything else, including every product hash, is compared.
    """
    if Path(path) != MANIFEST_JSON:
        return text
    payload = json.loads(text)
    payload.pop("runtime_environment", None)
    return json.dumps(payload, indent=2, ensure_ascii=False) + "\n"


def cmd_check(rd):
    payloads = build_all(rd)
    ok = True
    for path, text in payloads.items():
        if not path.exists():
            print("[FAIL] %s is missing" % path)
            ok = False
            continue
        on_disk = path.read_bytes().decode("utf-8")
        expected = _for_check(path, text)
        actual = _for_check(path, on_disk)
        suffix = " (runtime_environment block excluded)" if Path(path) == MANIFEST_JSON else ""
        if actual == expected:
            print("[ OK ] %s matches the rebuild%s" % (path.name, suffix))
        else:
            print("[FAIL] %s differs from the rebuild%s" % (path.name, suffix))
            expected_lines = expected.splitlines()
            actual_lines = actual.splitlines()
            shown = 0
            for index in range(max(len(expected_lines), len(actual_lines))):
                want = expected_lines[index] if index < len(expected_lines) else "<missing>"
                got = actual_lines[index] if index < len(actual_lines) else "<missing>"
                if want != got and shown < 5:
                    print("   line %d\n     expected: %s\n     found   : %s"
                          % (index + 1, want, got))
                    shown += 1
            ok = False
    return 0 if ok else 1


def cmd_summary(rd):
    pool, diagnostics = build_pool(rd)
    core_sel = select_core(pool)
    print("pool total: %d (frozen %d, new %d)"
          % (len(pool), diagnostics["n_frozen"], diagnostics["n_accepted"]))
    print("deduplicated: %d, rejected: %d"
          % (len(diagnostics["duplicates"]), len(diagnostics["rejected"])))
    print("")
    print("per family:")
    counts = Counter(row["family"] for row in pool)
    for family in FAMILIES:
        if counts[family]:
            print("  %-18s %3d" % (family, counts[family]))
    print("")
    print("core selection: %d" % len(core_sel))
    tiers = Counter(row["selection_tier"] for row in core_sel)
    for tier in sorted(tiers):
        print("  %-6s %3d" % (tier, tiers[tier]))
    print("")
    print("core selection per family:")
    core_counts = Counter(row["family"] for row in core_sel)
    for family in FAMILIES:
        if core_counts[family]:
            print("  %-18s %3d" % (family, core_counts[family]))
    return 0


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):  # pragma: no cover
            pass
    # Fail closed before doing anything else: an unpinned interpreter must not
    # even get as far as producing a table that looks like the committed one.
    require_pinned_environment("build_wp2_pool.py", need_scipy=False)
    parser = argparse.ArgumentParser(
        description="Build the WP2 cheap pool and core selection (task t7).")
    parser.add_argument("--check", action="store_true",
                        help="do not write; compare generated files with disk")
    parser.add_argument("--summary", action="store_true",
                        help="print counts and exit (no write)")
    parser.add_argument("--stats", action="store_true",
                        help="print every ledger-derivable number the report cites "
                             "(distances, coverage cells, cost) and exit; no write")
    parser.add_argument("--verbose", action="store_true",
                        help="print deduplicated / rejected candidates")
    args = parser.parse_args(argv)

    rd = _rdkit()
    if args.stats:
        return cmd_stats(rd)
    if args.summary:
        return cmd_summary(rd)
    if args.check:
        return cmd_check(rd)
    if args.verbose:
        build_pool(rd, verbose=True)
    return cmd_write(rd)


if __name__ == "__main__":
    raise SystemExit(main())
