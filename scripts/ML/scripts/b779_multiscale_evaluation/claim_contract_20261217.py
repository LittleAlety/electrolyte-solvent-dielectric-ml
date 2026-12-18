"""Structured scientific restrictions for the dated current claim consumer.

Inputs must first be obtained through an independently anchored artifact reader.
This semantic check does not establish provenance, source integrity or completion.
"""
import math


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(claims, models):
    rows = claims["claims"]
    q = {row["id"]: row for row in rows}
    require(len(q) == len(rows), "Duplicate claim identities")
    require(set(q) == {"B770", "B771", "B772", "H1", "H2", "H3", "H4", "H5", "B779", "B774"},
            "Claim scope differs")
    gas = q["B772"]
    require([gas[k] for k in ("accepted_starts", "independent_minima", "salts")] == [45, 39, 16],
            "Gas admission scope drift")
    require([gas[k] for k in ("historical_unique_starts", "historical_attempts", "historical_observations", "awaiting_terminal_starts")]
            == [42, 53, 87, 0], "Terminal denominator or stale pending-outcome drift")
    require(gas["terminal_statuses"] == {"LOCAL_GATES_PASS": 30, "EXCLUDED": 7, "WITHHELD_THRESHOLD_SENSITIVE": 5},
            "Withheld/excluded starts drift")
    h1 = q["H1"]
    require((h1["coverage"]["measurements"], h1["coverage"]["salts"]) == (19, 14),
            "Gas versus formal cohort drift")
    delta = h1["A6_minus_A0"]
    require(math.isclose(delta["delta"], -0.997954829102437, rel_tol=0, abs_tol=1e-14)
            and not delta["delta"] < -1 and delta["salt_ci95"][0] < 0 < delta["salt_ci95"][1]
            and delta["source_ci95"][1] < 0, "H1 threshold or estimand interpretation drift")
    require(h1["verdict"] == "EXPLORATORY_PARTIAL_COHORT_NO_ROBUST_GAIN_ESTABLISHED", "H1 verdict drift")
    require(h1["arms_completed"] == [f"A{i}" for i in range(7)]
            and len(h1["equal_dimension_noise_controls"]) == 5, "Geometry-correction arms missing")
    require(all(value["delta"] > 0 for value in h1["frozen_CORE239_replacement"].values()),
            "Frozen CORE239 unfavorable result erased")
    for key, count in q["H2"]["sampled_minima_per_salt"].items():
        if count == 1:
            require(q["H2"]["S_mu_population_sigma_over_mean"][key] is None,
                    "Singleton sensitivity manufactured")
    require(q["H3"]["verdict"] == "NOT_TESTABLE_MATCHED_MONOMER_TERMS_ABSENT_FROM_ACCEPTED_LEDGER",
            "Missing matched monomer terms presented as evaluated")
    h4 = q["H4"]
    require((h4["source_defined_system_curves"], h4["finite_frequency_records"]) == (64, 1152),
            "Frequency/static scope drift")
    require(h4["standard_family_supplement"]["descriptive_only"] is True
            and h4["standard_family_supplement"]["no_generalization_or_physical_identification_claim"] is True,
            "Spectral fit interpretation drift")
    require(q["H5"]["cluster_snapshot"]["status"] == "CONDITIONAL_NOT_STARTED", "Unperformed cluster work promoted")
    esp = q["B774"]["esp_pilot"]
    require(esp["convergence"] == "NOT_CONVERGED_FIXED_GRIDS" and esp["formal_feature_admission"] is False,
            "Unconverged ESP admitted")
    l1 = models["current_l1"]
    require(l1["review"]["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and q["B779"]["current_l1_results"] == l1["results"], "L1 review or claim/model mismatch")
    panels = l1["results"]["contrasts"]
    require(len(panels) == 7 and all(len(panel) == 12 for panel in panels.values()), "Prespecified L1 contrasts missing")
    require(panels["LEAVE_TEAM_OUT"]["L0_L1_SECONDARY_VS_L0"]["salt_equal"]["delta"] > 0,
            "Secondary unfavorable diagnostic erased")
    for split in ("LEAVE_SOURCE_OUT_NOVEL_SALT", "LEAVE_TEAM_OUT_NOVEL_SALT"):
        value = panels[split]["L0_L1_PRIMARY_VS_L0"]
        require((value["evaluated_rows"], value["salts"]) == (5, 3)
                and value["row_weighted"]["salt_ci95"][1] > 0, "Novel-salt uncertainty erased")
    require(panels["LEAVE_CATION_FAMILY_OUT"]["L0_L1_PRIMARY_VS_L0"]["evaluated_rows"] == 1,
            "Cation extrapolation support inflated")
    return {"status": "STRUCTURED_CURRENT_CLAIM_RESTRICTIONS_VERIFIED", "gas_starts": 45,
            "gas_minima": 39, "gas_salts": 16, "formal_salts": 14, "formal_rows": 19,
            "historical_observations": 87, "source_pins_rehashed": 0,
            "scientific_completion_established_by_this_check": False}
