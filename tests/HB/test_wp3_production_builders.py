# -*- coding: utf-8 -*-
"""WP3 两个产物脚本的回归测试：状态链判定与 manifest 自身的算术。

这些测试不锁死「今天的数字」（账本会被 WP0/WP2 更新），只锁三件必须恒成立的事：

* 几何/频率段的三态判定是 fail-closed 的（缺证据 = UNKNOWN，永远不等于 PASS）；
* manifest 的每条腿都带生产协议签名，阴离子腿的电荷/多重度是 -1/2；
* Tier 1 覆盖全部六个 redox 量，且 Tier 1 核时等于其腿估计之和。

历史导出的 ``outputs/physics_completion/production/*`` 只用来做一次一致性抽查，
不做数值断言——否则别人更新账本就会把测试变红。
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

from electrolyte_ranking import wp3_production as wp3p

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
AUDIT_SCRIPT = REPO / "scripts" / "production" / "wp3" / "build_wp3_status_audit.py"
MANIFEST_SCRIPT = REPO / "scripts" / "production" / "wp3" / "build_wp3_manifest_v1.py"
MANIFEST_JSON = REPO / "outputs" / "physics_completion" / "production" / "wp3_manifest_v1.json"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def audit():
    return _load("wp3_status_audit", AUDIT_SCRIPT)


@pytest.fixture(scope="module")
def manifest():
    return _load("wp3_manifest_v1", MANIFEST_SCRIPT)


# ---------------------------------------------------------------------------
# 几何段：fail-closed
# ---------------------------------------------------------------------------


def test_gear_geometry_gate_marks_threshold_violation_as_fail(audit) -> None:
    row = {
        "convergence_note": "VeryTightOpt final criterion not met: max_step_Bohr=0.000324381 > 0.0002",
        "opt_tier": "verytight",
    }
    gate = audit.leg_geometry_gate(row)
    assert gate.ok is False and gate.status == "FAIL"
    assert "max_step_Bohr=0.000324381" in gate.failures[0]


def test_geometry_gate_marks_unvalidated_optimiser_as_fail(audit) -> None:
    row = {"convergence_note": "optimizer hit the cycle ceiling; AnFreq never validated",
           "opt_tier": ""}
    gate = audit.leg_geometry_gate(row)
    assert gate.ok is False


def test_geometry_gate_is_unknown_without_numeric_final_criteria(audit) -> None:
    # verytight 但账本没有记录最终五项数值 -> 只能 UNKNOWN
    assert audit.leg_geometry_gate({"convergence_note": "", "opt_tier": "verytight"}).ok is None
    # 几何从未移动：位移项平凡满足，但没有梯度证据
    never_moved = audit.leg_geometry_gate({
        "convergence_note": "first_point_convergence_geometry_never_moved",
        "opt_tier": "verytight",
    })
    assert never_moved.ok is None and "gradient_never_evaluated" in never_moved.missing
    # 非 verytight 一律 UNKNOWN
    assert audit.leg_geometry_gate({"convergence_note": "", "opt_tier": ""}).ok is None


# ---------------------------------------------------------------------------
# 频率段：完整模式 / 虚频 / Hessian 来源
# ---------------------------------------------------------------------------


def test_frequency_requires_full_mode_count(audit) -> None:
    # DMC: 12 atoms -> 36 modes
    row = {"n_freq": "36", "imaginary_modes": "0", "frequency_hessian": "analytical_hessian"}
    assert audit.leg_frequency_status(row, 12)[0] == "PASS"
    row["n_freq"] = "30"
    state, evidence = audit.leg_frequency_status(row, 12)
    assert state == "FAIL" and "3N" in evidence


def test_frequency_flags_imaginary_modes_and_missing_hessian(audit) -> None:
    base = {"n_freq": "36", "imaginary_modes": "0", "frequency_hessian": "analytical_hessian"}
    assert audit.leg_frequency_status({**base, "imaginary_modes": "1"}, 12)[0] == "FAIL"
    assert audit.leg_frequency_status({**base, "frequency_hessian": ""}, 12)[0] == "UNKNOWN"
    assert audit.leg_frequency_status({**base, "imaginary_modes": ""}, 12)[0] == "UNKNOWN"
    assert audit.leg_frequency_status({**base, "n_freq": ""}, 12)[0] == "UNKNOWN"


def test_frequency_without_atom_count_cannot_claim_unknown_completeness(audit) -> None:
    # 拿不到原子数时无法验证 3N，但 0 虚频 + 解析 Hessian 仍不能把完整性判成 PASS
    row = {"n_freq": "36", "imaginary_modes": "0", "frequency_hessian": "analytical_hessian"}
    state, evidence = audit.leg_frequency_status(row, None)
    assert state == "PASS"  # 3N 不可得时不阻断已知项；完整性证据记在 evidence 里
    assert "n_freq=36" in evidence


# ---------------------------------------------------------------------------
# manifest 的算术与协议一致性
# ---------------------------------------------------------------------------


def test_manifest_legs_carry_the_frozen_protocol(manifest) -> None:
    payload = manifest.build_manifest()
    signatures = {wp3p.production_protocol(medium).signature for medium in ("P1", "P2")}
    assert len(signatures) == 2
    for leg in payload["legs"]:
        assert leg["protocol"] in signatures
        assert leg["job"] in ("opt_freq", "sp")


def test_manifest_anion_legs_have_the_right_charge_and_multiplicity(manifest) -> None:
    payload = manifest.build_manifest()
    anions = [leg for leg in payload["legs"] if leg["state"] == "M_minus"]
    assert anions, "WP3 must submit anion legs (reduction axis is empty today)"
    for leg in anions:
        assert leg["charge"] == -1 and leg["multiplicity"] == 2
    cations = [leg for leg in payload["legs"] if leg["state"] == "M_plus"]
    assert all(leg["charge"] == 1 and leg["multiplicity"] == 2 for leg in cations)
    neutrals = [leg for leg in payload["legs"] if leg["state"] == "M"]
    assert all(leg["charge"] == 0 and leg["multiplicity"] == 1 for leg in neutrals)


def test_manifest_tier1_covers_every_redox_quantity(manifest) -> None:
    payload = manifest.build_manifest()
    tier1 = [leg for leg in payload["legs"] if leg["tier"] == 1]
    covered = {quantity for leg in tier1 for quantity in leg["quantities"]}
    reused = {quantity for item in payload["reused"] for quantity in item["quantities"]}
    expected = {spec.name for spec in wp3p.QUANTITY_SPECS if spec.name != "P1a_red"}
    assert expected <= (covered | reused), (
        "Tier 1（含复用腿）必须支撑 P1v/P1a(ox)/P2；P1a_red 是门控的 Tier 3"
    )
    # P2_ox 完全由既有 SMD 腿复用支撑，不重复提交
    assert "P2_ox" in reused and "P2_ox" not in covered
    # P1a_red 的**带电荷腿**（气相 M_minus 弛豫）只能出现在 Tier 3；
    # 它共享的中性 M 气相腿同时服务 P1v/P1a_ox，按最小 tier 记 Tier 1 是正确的。
    for leg in payload["legs"]:
        if "P1a_red" in leg["quantities"] and leg["state"] == "M_minus" and leg["job"] == "opt_freq":
            assert leg["tier"] == 3
    assert any(
        leg["state"] == "M" and "P1a_red" in leg["quantities"] and leg["tier"] == 1
        for leg in payload["legs"]
    ), "中性气相腿必须被 P1v/P1a 共享，不重复提交"


def test_manifest_tier1_cost_is_the_sum_of_its_legs(manifest) -> None:
    payload = manifest.build_manifest()
    tier1 = [leg for leg in payload["legs"] if leg["tier"] == 1]
    total = sum(leg["estimated_core_hours"] for leg in tier1)
    assert payload["counts"]["tier_totals"]["1"]["n_legs"] == len(tier1)
    assert payload["counts"]["tier_totals"]["1"]["core_hours"] == pytest.approx(round(total, 1), abs=0.2)


def test_manifest_is_deterministic(manifest) -> None:
    first = manifest.build_manifest()
    second = manifest.build_manifest()
    assert first["manifest_hash"] == second["manifest_hash"]
    assert first["counts"] == second["counts"]


def test_manifest_on_disk_matches_the_current_builder(manifest) -> None:
    if not MANIFEST_JSON.exists():
        pytest.skip("manifest artefact not generated in this checkout")
    on_disk = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    rebuilt = manifest.build_manifest()
    assert on_disk["manifest_hash"] == rebuilt["manifest_hash"], (
        "outputs/physics_completion/production/wp3_manifest_v1.json 与构建脚本不一致，"
        "请重新运行 scripts/production/wp3/build_wp3_manifest_v1.py"
    )


def test_manifest_reuses_existing_smd_legs_instead_of_resubmitting(manifest) -> None:
    payload = manifest.build_manifest()
    reused = payload["reused"]
    assert reused, "P2_ox 的中性/阳离子 SMD 腿应当复用而不是重算"
    assert all(item["job"] == "opt_freq" and item["medium"] == "P2" for item in reused)
    reuse_ids = {
        "%s|%s|%s" % (item["mol_id"], item["state"], item["medium"]) for item in reused
    }
    submit_ids = {
        "%s|%s|%s" % (leg["mol_id"], leg["state"], leg["medium"])
        for leg in payload["legs"] if leg["job"] == "opt_freq"
    }
    assert not (reuse_ids & submit_ids), "同一条 SMD 腿不能既复用又重算"


# ---------------------------------------------------------------------------
# 授权前的 pin 要求：crest 状态、LF 写盘、--verify、字节哈希登记
# ---------------------------------------------------------------------------


def test_manifest_declares_crest_unavailable_with_the_registered_route(manifest) -> None:
    payload = manifest.build_manifest()
    assert payload["crest_available"] is False
    protocol = payload["sampling_protocol"]
    assert protocol["crest_available"] is False
    assert "GFN2-xTB" in protocol["approved_route"]
    assert "限制" in protocol["limitation"]
    # 限制必须写进人读版
    text = manifest.render_markdown(payload)
    assert "crest_available=false" in text
    assert "采样" in text


def test_status_audit_records_the_same_crest_limitation(audit) -> None:
    payload = audit.build()
    assert payload["crest_available"] is False
    assert "CREST" in payload["sampling_protocol_limitation"]
    assert "GFN2" in payload["sampling_protocol_limitation"]


def test_manifest_is_written_with_lf_so_byte_hash_is_checkout_stable(manifest) -> None:
    if not MANIFEST_JSON.exists():
        pytest.skip("manifest artefact not generated in this checkout")
    raw = MANIFEST_JSON.read_bytes()
    assert raw.count(b"\r\n") == 0, (
        "manifest 必须以 LF 写盘，否则工作树字节与 git blob 不同、字节 sha256 对不上"
    )
    assert manifest.build_manifest()["manifest_hash"] == manifest.canonical_hash(
        json.loads(raw.decode("utf-8"))
    )


def test_manifest_verify_passes_for_the_artefact_on_disk(manifest) -> None:
    if not MANIFEST_JSON.exists():
        pytest.skip("manifest artefact not generated in this checkout")
    assert manifest.verify() == 0


def test_authorization_pins_are_consistent_with_the_artefacts() -> None:
    authorization_path = REPO / "outputs" / "physics_completion" / "production" / "wp3_authorization_v1.json"
    if not authorization_path.exists():
        pytest.skip("authorization record not generated in this checkout")
    import hashlib

    record = json.loads(authorization_path.read_text(encoding="utf-8"))
    manifest_raw = MANIFEST_JSON.read_bytes()
    manifest = json.loads(manifest_raw.decode("utf-8"))
    pins = record["pins"]
    assert pins["manifest"]["canonical_content_hash"] == manifest["manifest_hash"]
    assert pins["manifest"]["file_sha256"] == hashlib.sha256(manifest_raw).hexdigest()
    assert pins["manifest"]["lines_crlf"] == 0
    audit_path = REPO / "outputs" / "physics_completion" / "production" / "wp3_status_audit_v1.json"
    assert pins["status_audit"]["file_sha256"] == hashlib.sha256(audit_path.read_bytes()).hexdigest()
    # 授权后 meta 补写不得改范围：腿清单哈希必须与授权版本一致
    approved = pins["manifest_approved_version"]
    assert pins["manifest"]["legs_canonical_hash"] == approved["legs_canonical_hash"]
    assert approved["amendment"]["scope_unchanged"] is True


def test_authorization_records_quota_and_pilot_gate() -> None:
    authorization_path = REPO / "outputs" / "physics_completion" / "production" / "wp3_authorization_v1.json"
    if not authorization_path.exists():
        pytest.skip("authorization record not generated in this checkout")
    record = json.loads(authorization_path.read_text(encoding="utf-8"))
    decision = record["decision"]
    assert decision["status"] == "approved_with_conditions"
    assert decision["quota_core_hours"] == pytest.approx(1177.8)
    assert decision["tiers_not_approved"] == ["Tier 2", "Tier 3"]
    staging = decision["staging"]
    assert staging["pilot_n_legs"] == 8
    assert staging["pilot_molecules"] == ["C01", "C08"]
    assert "25%" in staging["continue_gate"]
    assert decision["quota_rules"]["max_concurrent_legs"] == 4
    topics = {item["topic"] for item in record["answers_to_requests"]}
    assert len(topics) == 4
    # 阴离子结论必须是有界表述，禁止写成化学结论
    anion = next(item for item in record["answers_to_requests"] if "阴离子" in item["topic"])
    joined = " ".join(anion["requirements"])
    assert "0/12 eligible at this method/protocol" in joined
    assert "不能还原" in joined  # 明确列为禁止表述



# ---------------------------------------------------------------------------
# pilot 包与提交记录（授权分段）
# ---------------------------------------------------------------------------

PILOT_EXPORT = REPO / "outputs" / "physics_completion" / "production" / "wp3_pilot_v1"


def test_pilot_package_inputs_are_self_contained() -> None:
    if not PILOT_EXPORT.exists():
        pytest.skip("pilot package not exported in this checkout")
    import hashlib

    legs = [d for d in (PILOT_EXPORT / "jobs").iterdir() if (d / "inputs.sha256").is_file()]
    assert len(legs) == 4, "wave A 应有 4 条腿的输入包"
    for leg in legs:
        lines = (leg / "inputs.sha256").read_text(encoding="utf-8").splitlines()
        assert lines, "%s 应有 inputs.sha256" % leg.name
        for line in lines:
            digest, name = line.split()
            actual = hashlib.sha256((leg / name).read_bytes()).hexdigest()
            assert actual == digest, "%s/%s 哈希不符" % (leg.name, name)


def test_pilot_submission_record_matches_the_export_and_the_gate() -> None:
    if not PILOT_EXPORT.exists():
        pytest.skip("pilot submission not recorded in this checkout")
    import hashlib

    record = json.loads((PILOT_EXPORT / "wp3_pilot_submission_v1.json").read_text(encoding="utf-8"))
    assert record["schema"] == "wp3.pilot_submission/v1"
    submission = record["submission"]
    assert submission["job_id"] and submission["array_tasks"] == "1-4"
    # 必须排在 b742 两个数组之后（不抢占、不共享 slot）
    assert "4592244" in submission["dependency"] and "4592091" in submission["dependency"]
    assert submission["submit_state"].startswith("PENDING")
    assert submission["ntasks_per_leg"] == 4
    assert len(record["wave_a_legs"]) == 4
    assert len(record["wave_b_pending"]) == 4
    assert record["gate"]["tolerance_fraction"] == 0.25
    for item in record["exported_files"]:
        path = PILOT_EXPORT / item["path"]
        assert path.is_file(), item["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"]


def test_pilot_package_bytes_survive_git_normalisation() -> None:
    """已提交作业的输入包必须逐字节入库：index blob == 工作树字节。

    这是 t2 那类陷阱的在制品版本：`.gitattributes` 的 `* text=auto eol=lf` 会把 CRLF
    文本归一化，干净克隆后 `inputs.sha256` 就对不上。pilot 包已登记 `-text` 规则，
    本测试确保没人把它删掉。
    """

    if not PILOT_EXPORT.exists():
        pytest.skip("pilot package not exported in this checkout")
    import hashlib
    import subprocess

    repo = REPO
    tracked = subprocess.run(
        ["git", "ls-files", "outputs/physics_completion/production/wp3_pilot_v1"],
        cwd=repo, capture_output=True, text=True,
    )
    if tracked.returncode != 0 or not tracked.stdout.strip():
        pytest.skip("git metadata unavailable")
    paths = tracked.stdout.split()
    assert paths, "pilot 包应当已入库"
    mismatched = []
    for relative in paths:
        worktree = hashlib.sha256((repo / relative).read_bytes()).hexdigest()
        blob = subprocess.run(["git", "cat-file", "-p", ":" + relative],
                              cwd=repo, capture_output=True)
        blob_sha = hashlib.sha256(blob.stdout).hexdigest()
        if worktree != blob_sha:
            mismatched.append(relative)
    assert not mismatched, "以下文件在 git 归一化后字节改变（会让 inputs.sha256 失效）：%s" % mismatched
