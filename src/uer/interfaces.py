"""UER044-UER048: unified research software interfaces (thin adapters).

These modules define the stable UER-facing API and delegate to the preserved
legacy scientific implementations (never re-implementing physics).  Each
adapter exposes a capability report so absence of a backend is explicit.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping

from uer.backends import load


@dataclass
class Capability:
    name: str
    available: bool
    reason: str = ""
    module: str = ""


def _probe(name: str) -> Capability:
    from importlib import import_module
    target = {
        "quantum.orca": "electrolyte_ranking.orca",
        "quantum.xtb": "electrolyte_ranking.xtb",
        "quantum.qc": "electrolyte_ranking.qc",
        "quantum.provenance": "electrolyte_ranking.provenance",
        "features.xtb": "electrolyte_ml.xtb_features",
        "features.kpi": "electrolyte_ml.kpi_descriptors",
        "ml.applicability": "electrolyte_ml.applicability",
        "ml.numerics": "electrolyte_ml.numerics",
        "uncertainty": "electrolyte_ranking.uncertainty",
        "robustness": "electrolyte_ranking.robustness",
        "thermoml": "electrolyte_ml.thermoml",
    }.get(name)
    if not target:
        return Capability(name, False, "not registered", "")
    try:
        import_module(target)
    except Exception as exc:  # pragma: no cover - import failure is the signal
        return Capability(name, False, f"{type(exc).__name__}: {exc}", target)
    return Capability(name, True, "", target)


def capability_report() -> dict:
    names = ["quantum.orca", "quantum.xtb", "quantum.qc", "quantum.provenance",
             "features.xtb", "features.kpi", "ml.applicability", "ml.numerics",
             "uncertainty", "robustness", "thermoml"]
    caps = [_probe(n) for n in names]
    return {c.name: {"available": c.available, "reason": c.reason,
                     "module": c.module} for c in caps}


# --- UER044: quantum adapters ---------------------------------------------
class QuantumAdapter:
    """Parsing/validation facade over the preserved ORCA/xTB modules."""

    def __init__(self):
        self.orca = load("quantum.orca")
        self.xtb = load("quantum.xtb")
        self.provenance = load("provenance")

    def parse_orca(self, text: str, **kwargs) -> dict:
        res = self.orca.parse_orca_output(text, **kwargs)
        return res.as_dict() if hasattr(res, "as_dict") else vars(res)

    def version(self, text: str) -> str | None:
        return self.orca.read_orca_version(text)


# --- UER045: MD workflow interface ----------------------------------------
class MdWorkflow:
    """No MD backend is installed in the unified environment; the interface
    records the capability gap explicitly instead of pretending."""

    def __init__(self, force_field: str | None = None, ensemble: str | None = None):
        self.force_field = force_field
        self.ensemble = ensemble

    def capability(self) -> dict:
        # Mirrors the tested historical audit b778 (openff-2.2.0 missing
        # BF4- bond params, am1bcc unavailable, no polarizable FF).
        return {"status": "BLOCKED_ENVIRONMENT_INCOMPLETE",
                "force_field": self.force_field, "ensemble": self.ensemble,
                "gaps": ["openff-2.2.0 lacks B-F bond parameters for BF4-",
                         "am1bcc partial charges unavailable",
                         "no polarizable/Drude FF installed"],
                "note": "interface only; no MD claim is made"}


# --- UER046: feature/panel interface --------------------------------------
class FeaturePanel:
    def __init__(self, registry_root=None):
        from uer.registry import AssetRegistry
        self.registry = AssetRegistry(registry_root)

    def panel_assets(self) -> list[dict]:
        return [a for a in self.registry.assets.values()
                if a.get("asset_type") == "panel"]

    def eligible_mask(self, rows: list[Mapping[str, str]]) -> list[bool]:
        """Apply the admission contract (QC-A + eligible + resolved)."""
        from uer.contracts import eligible_for_primary
        return [eligible_for_primary(r.get("qc_grade", ""),
                                     str(r.get("eligible", "false")).lower() == "true",
                                     r.get("identity_status", "resolved"))
                for r in rows]


# --- UER047: unified ML train/evaluate ------------------------------------
class MLInterface:
    def make_model(self, kind: str, alpha: float):
        from electrolyte_ranking.uncertainty import __name__ as _  # noqa: F401
        from sklearn.linear_model import Ridge, ElasticNet
        k = kind.lower()
        if k == "ridge":
            return Ridge(alpha=float(alpha))
        if k == "elasticnet":
            return ElasticNet(alpha=float(alpha), l1_ratio=0.5, max_iter=5000)
        raise ValueError(f"unsupported model: {kind}")


# --- UER048: uncertainty / risk interface ---------------------------------
class UncertaintyInterface:
    def bootstrap_ci(self, values_fn, n_boot=1000, seed=0, alpha=0.05):
        return load("uncertainty").bootstrap_ci(values_fn, n_boot, seed, alpha)

    def abstain(self, risk: float, threshold: float) -> bool:
        """Return True when the risk exceeds the decision threshold."""
        return float(risk) > float(threshold)
