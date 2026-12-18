"""Reconcile frozen B751 labels against ThermoML and Huang Table 1 evidence."""

import csv
import hashlib
import json
import math
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
XML = ROOT / "data/raw/thermoml/10.1021__je101184s-5cc1e0c9d599.xml"
PREDICTIONS = ROOT / "outputs/b751_transfer/paired_predictions.csv"
OUT = ROOT / "outputs/b760_ionic_data"
DOI = "10.1021/je101184s"
NS = {"t": "http://www.iupac.org/namespaces/ThermoML"}
# Mapping and published uncertainties from Huang et al., Table 1, p. 1495.
# The ThermoML document preserves the 27 newly measured rows, renumbered 1–27.
TABLE_ORDER = (
    1,
    2,
    3,
    5,
    6,
    7,
    8,
    9,
    11,
    12,
    13,
    14,
    17,
    18,
    19,
    20,
    21,
    22,
    25,
    26,
    28,
    35,
    36,
    38,
    39,
    40,
    41,
)
PUBLISHED = (
    (13.8, 1.0),
    (16.6, 1.2),
    (29.6, 1.5),
    (16.5, 0.5),
    (16.9, 0.8),
    (18.4, 0.8),
    (30.0, 1.5),
    (35.0, 1.5),
    (12.9, 0.5),
    (13.7, 0.8),
    (13.9, 0.4),
    (14.0, 0.7),
    (12.8, 0.4),
    (9.4, 1.0),
    (13.3, 0.6),
    (14.0, 0.8),
    (12.0, 0.6),
    (15.0, 0.8),
    (18.0, 0.8),
    (12.5, 0.6),
    (12.5, 0.7),
    (58.3, 2.5),
    (60.9, 2.0),
    (85.6, 3.0),
    (31.0, 1.5),
    (59.7, 3.0),
    (23.3, 1.0),
)
REUSED_FOOTNOTES = {
    "h": [4, 10, 15, 16],
    "i": [23, 24, 27, 29],
    "j": [30, 32, 33, 34, 37],
    "k": [31],
}


def attr(node, field):
    return node.findtext(field, default="", namespaces=NS).strip()


def by_number(nodes, field):
    result = {int(attr(node, field)): node for node in nodes}
    if len(result) != len(nodes):
        raise ValueError(f"Repeated identifier: {field}")
    return result


def audit(xml, predictions):
    root = ET.parse(xml).getroot()
    if attr(root, "t:Citation/t:sDOI").casefold() != DOI:
        raise ValueError("Unexpected ThermoML DOI")
    compounds = by_number(root.findall("t:Compound", NS), "t:RegNum/t:nOrgNum")
    datasets = by_number(root.findall("t:PureOrMixtureData", NS), "t:nPureOrMixtureDataNumber")
    keys = set(range(1, 28))
    if set(compounds) != keys or set(datasets) != keys or len(predictions) != 27:
        raise ValueError("Expected frozen 27-row denominator")
    rows = []
    for i, (paper_row, published) in enumerate(zip(TABLE_ORDER, PUBLISHED, strict=True), 1):
        compound, data = compounds[i], datasets[i]
        key = attr(compound, "t:sStandardInChIKey")
        values = data.findall("t:NumValues", NS)
        components = data.findall("t:Component", NS)
        if (
            len(components) != 1
            or attr(components[0], "t:RegNum/t:nOrgNum") != str(i)
            or len(values) != 1
        ):
            raise ValueError(f"Unexpected experiment shape: {i}")
        if attr(data, "t:Property/t:PropPhaseID/t:ePropPhase") != "Liquid":
            raise ValueError(f"Expected liquid: {i}")
        if attr(data, ".//t:ePropName") != "Relative permittivity at zero frequency":
            raise ValueError(f"Unexpected endpoint: {i}")
        if [
            attr(v, ".//t:eTemperature") or attr(v, ".//t:ePressure")
            for v in data.findall("t:Variable", NS)
        ] != ["Temperature, K", "Pressure, kPa"]:
            raise ValueError(f"Unexpected conditions: {i}")
        value, uncertainty = published
        if not all(
            math.isclose(value, observed)
            for observed in (
                float(attr(values[0], "t:PropertyValue/t:nPropValue")),
                float(predictions[key]["epsilon"]),
            )
        ):
            raise ValueError(f"Table, XML and frozen values disagree: {i}")
        variables = by_number(values[0].findall("t:VariableValue", NS), "t:nVarNumber")
        temperature = float(attr(variables[1], "t:nVarValue"))
        if (
            temperature != float(predictions[key]["temperature_K"])
            or predictions[key]["doi"] != DOI
        ):
            raise ValueError(f"Frozen provenance drift: {i}")
        reason = ""
        if paper_row == 8:
            reason = "PRIMARY_SULFATE_VS_THERMOML_SULFONATE"
        elif predictions[key]["structural_encoding"] == "neutral_fragment_pair":
            reason = "IONIC_STATE_M1_UNRESOLVED"
        rows.append(
            {
                "measurement_id": f"huang2011-t1-{paper_row}",
                "experiment_id": f"huang2011-series:sample-{paper_row}",
                "doi": DOI,
                "team_id": "bochum_weingaertner",
                "salt_id": key,
                "frozen_inchikey": key,
                "source_name": attr(compound, "t:sCommonName"),
                "endpoint_id": "EPS_RELAX_0",
                "system_type": "pure_ionic_liquid",
                "value": value,
                "T_K": temperature,
                "frequency_hz": "",
                "pressure_kpa": attr(variables[2], "t:nVarValue"),
                "phase": "Liquid",
                "paper_uncertainty_epsilon": uncertainty,
                "mirror_uncertainty_epsilon": attr(values[0], ".//t:nCombExpandUncertValue"),
                "water_ppm": "",
                "method": "Microwave coaxial probe; CC+D dispersion fit; dielectric loss consistency check",
                "dc_treatment": "Ohmic loss separated in Eq. 1",
                "electrode_treatment": "Use unperturbed dispersion interval; lower limit sample dependent",
                "original_locator": f"Table 1, p. 1495, row {paper_row}; ThermoML POMD {i}",
                "source_url": "https://doi.org/10.1021/je101184s",
                "admission": "QUARANTINED" if paper_row == 8 else "ADMITTED",
                "reason": reason,
                "identity_note": (
                    "Paper Table 1 rendered 2,3,4,4; Experimental section identifies "
                    "2,3,4,5 series; ThermoML explicit 2,3,4,5"
                    if paper_row == 22
                    else ""
                ),
            }
        )
    return rows


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    with PREDICTIONS.open(encoding="utf-8", newline="") as handle:
        predictions = {
            row["inchikey"]: row for row in csv.DictReader(handle) if row["stratum"] == "salt"
        }
    rows = audit(XML, predictions)
    write_csv(OUT / "huang_frozen_crosswalk.csv", rows)
    reuses = set(range(1, 43)) - set(TABLE_ORDER)
    annotations = {row: note for note, row_list in REUSED_FOOTNOTES.items() for row in row_list}
    meta = {
        "paper_table_n": 42,
        "new_spectrum_rows": list(TABLE_ORDER),
        "paper_reanalysis_n": 15,
        "reanalysis_table_rows": sorted(reuses),
        "note": "14 rows explicitly map to footnotes h–k; row 42 lies outside the ThermoML subset "
        "and is assigned to the paper's stated reanalysis complement only, with original reference unverified.",
        "reanalysis_confirmed_footnote_rows": annotations,
        "historical_matches": len(rows),
        "chemical_label_conflicts": [
            r["frozen_inchikey"] for r in rows if r["admission"] == "QUARANTINED"
        ],
        "known_shared_lineage": {
            "huang2011-t1-13": {
                "prior_doi": "10.1021/jp053946+",
                "note": "Paper expressly describes revision of the earlier value; avoid treating this pair as independent even where sample reacquisition is uncertain.",
            }
        },
        "source_transport": "NIST ThermoML mirror, not an independent experiment",
        "thermoml_sha256": hashlib.sha256(XML.read_bytes()).hexdigest(),
        "predictions_sha256": hashlib.sha256(PREDICTIONS.read_bytes()).hexdigest(),
        "table_reference": "https://www.academia.edu/861274/Static_Relative_Dielectric_Permittivities_of_Ionic_Liquids_at_25_C",
    }
    (OUT / "huang_lineage.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
