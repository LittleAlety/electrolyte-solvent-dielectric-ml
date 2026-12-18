# `scripts/production/SCRIPT_INDEX.md` —— 逐脚本索引（生成物）

> 本文件由 `scripts/production/build_script_index.py` 生成，**不要手改**；
> `python scripts/production/build_script_index.py --check` 复核它与磁盘一致。
> 手写说明（导数政策 / 一键收口 / 队列纪律）在 `scripts/production/README.md`；
> 逐脚本的详细职责与输入→输出见 `docs/65_repo_layout.md` §3.1。

六类职责（一个文件只属于一类）：

| 目录 | 职责 |
| --- | --- |
| `jobs/` | 任务准备、提交、监守、队列（会起算或驱动作业） |
| `ingest/` | HPC 结果回收与导入（只读校验 + 非覆盖写入账本） |
| `validation/` | QC、身份、来源与证据门（判定，不产出科学数值） |
| `ensembles/` | 候选、覆盖、去重、恢复、采样（系综与恢复链） |
| `analysis/` | 排序、学习、成本、合规（派生分析层） |
| `release/` | 产物生成、镜像、归档、收口（交付面） |

公共入口：

| 入口 | 用途 |
| --- | --- |
| `jobs/run_wp2_queue.py` | 生产队列：查状态、断点续跑、并发上限 |
| `ingest/import_hpc_opt_numfreq.py` | 超算 Opt+NumFreq 结果回收与导入 |
| `validation/strict_readiness_wiring.py` | 逐项严格总闸门的证据推导 |
| `ensembles/build_production_ensemble_aggregator.py` | 生产系综聚合（权重 / 去重 / 三态标签） |
| `analysis/build_plan_compliance.py` | 方案逐条合规台账 |
| `release/finalize_wp2.ps1` | 一键收口链 |

历史路径 `scripts/wp_production/<name>.py` 仍然存在，但只是转发到这里的兼容入口，
见 `scripts/wp_production/README.md`。


## `jobs/`（30 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `build_p2_saddle_fix.py` | — |
| `build_p2_p3_package.py` | — |
| `build_p1_li_package.py` | — |
| `build_p0_extension_package.py` | — |
| `apply_settlement_batch.py` | — |
| `build_dol_ec_recovery_package.py` | Build the executable dol_ec_recovery_v1 production package (schema-2 batch). |
| `build_ec_recovery_package.py` | EC v2 recovery HOLD package builder (L03, 2026-10-29). |
| `close_remote_recovery_evidence.py` | Close the fixed remote log/input checks; parse only newly returned bytes. |
| `ec_recovery_contract.py` | EC next-round machine contract (L02, 2026-10-29). |
| `ensemble_hpc_io.py` | Verified immutable ensemble snapshots through the WHU command bridge only. |
| `make_commit_msg.py` | 按当前已落地的 WP2 生产子集生成提交信息（供 finalize_wp2.ps1 使用）。 |
| `prepare_hpc_main_remaining.py` | Prepare missing WP2 legs without running or submitting any computation. |
| `prepare_remote_final_checks.py` | Prepare the final bounded scheduler/output checks and AN source retrieval. |
| `prepare_remote_recovery_followup.py` | Prepare bounded bridge-only retrieval from the frozen remote listing. |
| `reopt_saddle.py` | Re-optimise a converged-but-saddle WP2 leg off its imaginary mode. |
| `run_batch.py` | Pilot expansion (plan 15.5/15.6) - 12 main-set molecules x 4 master states. |
| `run_coverage_generator_strict_sandbox.py` | — |
| `run_eight_terminal_admission.py` | Isolated eight-state coverage with the full terminal obligation view retained. |
| `run_method_audit.py` | WP1 method audit - 8 method-set molecules x 4 states x 4 settings (128 single points) |
| `run_pair_recheck.py` | 方案 5.3 / 11 的关键 pair 第二泛函靶向复核 —— 执行器。 |
| `run_to_closure.py` | — |
| `run_wp2_extra.py` | WP2 生产扩展驱动：中性腿的 def2-TZVPD 版本（与阳离子/Li 腿基组一致）。 |
| `run_wp2_production.py` | WP2 生产驱动：主集分子 × 4 主状态的 SMD Opt+NumFreq+SP 与 G 账本行。 |
| `run_wp2_queue.py` | WP2 主集生产队列：可断点续跑、并发上限 3 个 ORCA 作业。 |
| `settle_ec_campaign.py` | — |
| `submit_hpc_batch.py` | Capacity-gated, idempotent submission through the protected WHU HPC bridge. |
| `supervise_pending.ps1` | — |
| `supervisor_policy.py` | — |
| `watch_smpd.ps1` | — |
| `watch_supervisor.ps1` | — |

## `ingest/`（8 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `emit_pair_recheck.py` | 把靶向复核的**原始单点结果**折成可提交的登记表（手工折步，仓库外 work/ -> 交付层）。 |
| `emit_wp1.py` | 收口七：把本机独立方法审计折进主生成器（一次性补丁）。 |
| `emit_wp2.py` | — |
| `fold_anfreq_into_ledger.py` | — |
| `import_ensemble_structures.py` | — |
| `import_hpc_numfreq.py` | Validate HPC frequency results before opt-in, non-overwriting ledger import. |
| `import_hpc_opt_numfreq.py` | Validate and import a SELF-CONTAINED HPC Opt+NumFreq leg. |
| `wp1_audit_src.txt` | — |

## `validation/`（44 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `audit_strict_recovery.py` | — |
| `build_a00_v2_historical_ledger.py` | — |
| `build_a00_v2_recheck.py` | Append-only A00 recheck. No production table, raw file or old pin is rewritten. |
| `build_a00_v2_registries.py` | — |
| `build_a00_v2_snapshot.py` | — |
| `build_a03_cost_audit.py` | — |
| `build_frontier_identity_evidence.py` | Identity evidence-chain assembly (plan v3.1 item 2): pending -> verified. |
| `build_frontier_legs.py` | Frontier-localization legs: fixed-geometry single points with Molden output. |
| `build_frontier_localization.py` | Frontier-orbital composition analysis (the step AFTER the single points). |
| `build_geometry_provenance_reconciliation.py` | — |
| `build_geometry_source_attribution.py` | — |
| `build_legacy_replay_repro_disposition.py` | — |
| `build_probe_routes.py` | Derive the five limited states' probe_route inputs and emit the real routes. |
| `build_state_identity_qc.py` | — |
| `build_strict_evidence_matrix.py` | — |
| `build_torsion_registry.py` | Torsion-freedom registry for the five limited states (v3.1 item 4 preflight). |
| `build_wp0b_opt_qc_audit.py` | — |
| `build_wp0c_thermo_definition_audit.py` | — |
| `build_wp0d2_change_control.py` | — |
| `build_wp0d_hold_adjudication.py` | — |
| `build_wp3f_geometry_backfill.py` | — |
| `build_wp6_microsolvation_package.py` | — |
| `build_wp6_step0_motif_screen.py` | — |
| `build_wp6_tier1_package.py` | — |
| `check_commit_scope.py` | — |
| `check_wp2_anchors.py` | — |
| `evidence_gate.py` | — |
| `finalize_a00_v2_recheck.py` | Bind final A00 artifacts after separate review; do not modify previous pins. |
| `frontier_fmopop.py` | Parse ORCA 6.1 ``! FMOPop`` output into per-atom frontier populations. |
| `frontier_lowdin.py` | Löwdin orthogonalised atomic weights for the frontier analysis. |
| `frontier_spin_qc.py` | Per-spin frontier populations + the three QC statuses (plan v3.1 items 1-2). |
| `member_next_action.py` | Next-action dispositions for ensemble members: the frozen decision contract. |
| `opt_converged_qc.py` | — |
| `orca_derivative_policy.py` | Machine-enforced ORCA derivative policy for WP2 production inputs. |
| `probe_route.py` | Per-state probe routing for the five limited states (plan v3.1 item 4). |
| `provenance_hash.py` | Explicit provenance-hash contract: text artifacts are LF-normalised. |
| `rebuild_strict_isolated.py` | — |
| `regen_batch_to_staging.py` | — |
| `source_metadata_corrections.py` | Append-only source metadata corrections, bound to original evidence bytes. |
| `strict_readiness.py` | Strict readiness: the final gate must inspect ALL evidence, not count labels. |
| `strict_readiness_wiring.py` | Derive the strict_readiness evidence flags from real artifacts on disk. |
| `verify_a00_v2_snapshot.py` | — |
| `verify_recovery_candidate_sources.py` | Bind existing submission bytes to candidate result attestations, read-only. |
| `wp2_progress.py` | — |

## `ensembles/`（36 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `analyze_strict48_p4_endpoints.py` | — |
| `build_48_recovery_decisions.py` | — |
| `build_bgroup_pilot_preregistration.py` | B-group pilot preregistration: production-level coverage diagnosis for AN/DMC M_plus. |
| `build_coverage_reviews.py` | Coverage reviews: the honest way a `limited` state may become `accepted`. |
| `build_li_motif_plan_round2.py` | — |
| `build_li_motif_sampling_plan.py` | — |
| `build_p4_screening_adjudication.py` | P4 xTB screening adjudicator: element-level facts -> frozen-window verdict. |
| `build_production_ensemble_aggregator.py` | — |
| `build_production_ensemble_manifest.py` | — |
| `build_sampling_3to6_diff.py` | — |
| `build_sampling_audit_3to6.py` | — |
| `build_sampling_ceiling_classification.py` | Sampling-audit ceiling classification (plan item ⑤, evidence side only). |
| `build_second_search_preregistration.py` | Second-round search preregistration for the states this batch cannot recover. |
| `build_strict48_acceptance.py` | — |
| `build_strict48_baseline.py` | — |
| `build_strict48_v2_dmc_reopt.py` | — |
| `build_strict48_v2_dmc_repro.py` | — |
| `build_strict48_v2_ec_reopt.py` | — |
| `build_strict_recovery_manifest.py` | strict_recovery_v1: the frozen recovery-batch manifest (registration only). |
| `build_strict_recovery_report.py` | Per-batch outcome report for strict_recovery_v1. |
| `build_tolerance_preregistration.py` | Sampling-stability tolerance: the PRE-REGISTRATION DRAFT (no number chosen). |
| `build_torsion_probe_package.py` | Torsion-probe preregistration + package build for the 4 authorised states. |
| `build_wp2_ensemble_free_energies.py` | — |
| `build_wp2_sampling.py` | — |
| `finalize_bounded_recovery_findings.py` | Classify fixed local source findings without promoting any candidate. |
| `finalize_strict48.py` | — |
| `finish_bounded_recovery_inventory.py` | Finish the fixed inventory's unlabeled local logs and archive members once. |
| `recovery_roles.py` | Single source of truth for recovery member roles and start source kinds. |
| `run_li_motif_round2.py` | — |
| `run_second_search_emc.py` | Second-round search for EMC\|M_plus under a REGISTERED method change. |
| `run_strict_recovery_search.py` | strict_recovery_v1 independent basin search (local GFN2 screen). |
| `scan_bounded_recovery_sources.py` | One bounded local pass over the 37 states' already-listed source families. |
| `scan_unindexed_recovery_logs.py` | — |
| `screen_li_motifs.py` | — |
| `simulate_strict48_wiring.py` | — |
| `write_recovery_closeout.py` | Write the concrete closeout and one bounded, unsubmitted evidence proposal. |

## `analysis/`（90 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `analyze_wp5_replay.py` | WP5 v3 -- post-analysis of the A/B active-learning replay (both acquisition versions). |
| `batch_cost_settlement.py` | — |
| `build_anchor_condition_audit.py` | — |
| `build_compute_provenance.py` | — |
| `build_cost_release.py` | — |
| `build_d6_preregistration_draft.py` | D6 deliverable: the preregistration DRAFT for the four ranking-sensitive |
| `build_descriptor_analysis.py` | — |
| `build_ensemble_cost_by_family.py` | One cost ledger, unique job identity, basis vs full-label acquisition. |
| `build_gap_decision_support.py` | Decision support for the ensemble states not accepted yet (at most 14). |
| `build_pair_recheck_plan.py` | — |
| `build_plan_compliance.py` | — |
| `build_recovery_budget_accounting.py` | Recovery-budget accounting and terminal-state report (plan: 资源安排条款). |
| `build_wp2_closure.py` | — |
| `build_wp2_cost_scenarios.py` | — |
| `build_wp5_delta_learning.py` | WP5 v3 -- Delta-learning: direct S_Li prediction vs shift learning. |
| `build_wp5_target_pool.py` | WP5 tasks A/B: the 12-molecule QC-labelled target pools (v2 input contract). |
| `build_wp5_uncertainty.py` | WP5 v3 -- independent-source uncertainty, robust inversion, decision metrics. |
| `build_wpb5_cost_identifiability.py` | — |
| `build_wpb5_final_acceptance.py` | — |
| `build_wpb5_information_value.py` | — |
| `build_wpb5_paired_comparison.py` | — |
| `run_wp5_price_aware_replay.py` | — |
| `build_p2_p3_extension_analysis.py` | — |
| `build_p1_li_analysis.py` | — |
| `build_p0_sf_analysis.py` | — |
| `build_anfreq_cost_basis.py` | — |
| `build_wpb5_cost_reassessment.py` | — |
| `build_wpb5_stop_budget.py` | — |
| `build_wpb5_task_difficulty.py` | — |
| `run_wp5_AB_replay.py` | WP5 tasks A/B: the blind replay on the 12-molecule QC-labelled pools. |
| `run_wp5_blind_replay.py` | WP5 candidate-level blind replay: the honest O_3 / R_3 data chain. |
| `wp5_formal_models.py` | Frozen formal predictors for the WP5 A/B replay (plan v3.1 item 5). |
| `wp5_replay_contract.py` | Paired-seed and stop-budget helpers for the WP5 blind replay v2. |
| `build_wpb7_feature_extraction.py` | — |
| `build_wpb7_coordination_decomposition.py` | — |
| `build_wpb7_decision_model.py` | — |
| `build_wpb7_replay_validation.py` | — |
| `build_wpb7_h701_lofo.py` | — |
| `build_wpb7_h703_policy.py` | — |
| `build_wpb7_h702_pairs.py` | — |
| `build_open_research_wp_a1.py` | — |
| `build_open_research_cross_repo_export.py` | — |
| `build_open_research_wp_a3.py` | — |
| `build_open_research_orp5_orbital_vs_free.py` | — |
| `build_open_research_orp6_decomposition_ratios.py` | — |
| `build_open_research_2_0_wp1_resource_audit.py` | — |
| `build_open_research_2_0_wp2a_electronic_levels.py` | — |
| `build_open_research_2_0_wp2b_ranking_boundary.py` | — |
| `build_open_research_2_0_wp2c_reduction_axis.py` | — |
| `build_open_research_2_0_wp3a_dielectric_response.py` | — |
| `build_open_research_2_0_wp3c_orp6_pairs.py` | — |
| `build_open_research_2_0_wp3b_li_shift.py` | — |
| `build_open_research_2_0_wp3d_explicit_local.py` | — |
| `build_open_research_2_0_wp4_independent_validation.py` | — |
| `build_open_research_2_0_wp5_layered_framework.py` | — |
| `build_open_research_2_0_wp6_handoff.py` | — |
| `build_open_research_2_0_wp7_pareto_interface.py` | — |
| `build_open_research_2_1_wp1_identity.py` | — |
| `build_open_research_2_1_wp5_power.py` | — |
| `build_open_research_2_1_wp4_ensemble.py` | — |
| `build_open_research_2_1_wp2_transfer.py` | — |
| `build_open_research_2_1_wp3_origin.py` | — |
| `build_open_research_2_1_wp6_state_validity.py` | — |
| `build_open_research_2_1_wp7_explicit.py` | — |
| `build_open_research_2_1_wp8_wp9.py` | — |
| `build_open_research_2_1_manifest.py` | — |
| `build_open_research_repo_b_handoff.py` | — |
| `build_open_research_2_2_wp0_audit.py` | — |
| `build_open_research_2_2_wp2_controls.py` | — |
| `build_open_research_2_2_wp1_wp2_analysis.py` | — |
| `build_open_research_2_2_wp3_predictions.py` | — |
| `build_open_research_2_2_wp7_candidate_audit.py` | — |
| `build_open_research_2_2_ledger.py` | — |
| `build_open_research_2_2_summaries.py` | — |
| `build_open_research_2_2_wp5_diag.py` | — |
| `build_open_research_2_3_wp2301_2304_audit.py` | — |
| `build_open_research_2_3_ghost_matched.py` | — |
| `build_open_research_2_3_wp2309_highlevel.py` | — |
| `build_open_research_2_3_distance_scan.py` | — |
| `build_open_research_2_4_wp2401_2402_audit.py` | — |
| `build_open_research_2_4_wp2403_2409.py` | — |
| `build_open_research_2_4_wp2412_k.py` | — |
| `build_open_research_2_4_wp2421_2425_tensor.py` | — |
| `build_open_research_2_4_wp2422_3d_field.py` | — |
| `build_open_research_2_4_wp2433_explicit.py` | — |
| `build_open_research_2_4_wp2446_dec.py` | — |
| `build_open_research_2_4_wp2450_retry.py` | — |
| `build_open_research_2_4_hpc_ledger.py` | — |
| `build_open_research_2_4_manifest.py` | — |
| `build_open_research_2_5.py` | — |

## `release/`（8 个文件）

| 文件 | 一句话职责 |
| --- | --- |
| `archive_raw_outputs.py` | 把 provenance 里登记的原始作业文件打成**独立可复核的 zip 归档**。 |
| `build_catalog.py` | — |
| `build_physics_completion_deliverables.py` | — |
| `finalize_wp2.ps1` | — |
| `make_physics_completion_figures.py` | physics_completion_v1 main figures F59-F64 (plan section 14). |
| `migrate_layout.py` | — |
| `refreeze_manifest.py` | Re-freeze a frozen provenance manifest under the explicit hash contract. |
| `verify_archive.py` | — |
