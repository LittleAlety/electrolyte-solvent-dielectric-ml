"""UER v1.0 physical contracts (WP UER014-UER023).

Small, explicit, pure-Python validators shared by the unified tests and the
registry:

* identity: parent identity / microstate separation / salt-ion tagging;
* electronic state legality: electron count from charge, multiplicity parity;
* units: eV <-> kcal/mol <-> a.u., cP -> Pa s, g/cm3 -> kg/m3;
* composition: mole vs volume fraction never mixed;
* experimental conditions: T_K, pressure_Pa, phase, frequency (static vs finite);
* admission: QC grade and eligibility; target contamination guard.

Everything is deterministic; no I/O except the helpers that read CSV rows.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Mapping

# --- numerical constants (single source) -----------------------------------
EV_PER_HARTREE = 27.211386245988
KCAL_PER_HARTREE = 627.5094740631
KCAL_PER_EV = KCAL_PER_HARTREE / EV_PER_HARTREE          # 23.0605478306
# 1 Debye in a.u. (e * bohr) = 0.393430307
DIPOLE_DEBYE_PER_AU = 2.541746473

UNIT_CHOICES = {
    "energy": {"eV", "kcal/mol", "a.u."},     # a.u. here = Hartree
    "dipole": {"D", "a.u."},
    "polarizability": {"a.u."},
    "viscosity": {"Pa s", "cP"},
    "density": {"kg/m3", "g/cm3"},
    "ratio": {"dimensionless", "0/1"},
}

PHASES = {"gas", "liquid", "solid", "unknown"}
FREQUENCY_SEMANTICS = {"static", "finite", "unknown"}
EVIDENCE_GRADES = ("QC-A", "QC-B", "QC-C", "QC-D")
ENTITY_TYPES = {"neutral_single", "salt_or_ion_pair", "neutral_metal_complex",
                "unresolved_structure"}


class ContractError(ValueError):
    """Raised on any physical-contract violation (bad identity/state/unit)."""


# --- UER018: electronic state legality -------------------------------------
def electron_count(atomic_numbers: Iterable[int], formal_charge: int) -> int:
    """Total electron count for a structure with atomic numbers and net charge."""
    total = sum(int(z) for z in atomic_numbers) - int(formal_charge)
    if total < 0:
        raise ContractError("negative electron count")
    return total


def validate_electronic_state(n_electrons: int, multiplicity: int,
                              charge: int | None = None) -> None:
    """Electron count and multiplicity must have compatible parity."""
    if n_electrons < 0:
        raise ContractError("electron count must be >= 0")
    if multiplicity < 1:
        raise ContractError("multiplicity must be >= 1")
    n_unpaired = multiplicity - 1
    if n_unpaired > n_electrons:
        raise ContractError(
            f"multiplicity {multiplicity} impossible for {n_electrons} electrons")
    if (n_electrons - n_unpaired) % 2 != 0:
        raise ContractError(
            f"multiplicity parity {multiplicity} inconsistent with "
            f"{n_electrons} electrons")
    if charge is not None and n_electrons + int(charge) < 0:
        raise ContractError("charge inconsistent with electron count")


# --- UER015/016: identity separation and salt/ion tagging ------------------
def validate_microstate_record(record: Mapping[str, str]) -> list[str]:
    """Microstates are never merged across tautomer/charge/multiplicity."""
    errors = []
    if not record.get("microstate_id"):
        errors.append("microstate_id missing")
    if not record.get("molecule_id"):
        errors.append("molecule_id missing")
    if record.get("identity_status") not in (
            "resolved", "resolved_electronic_state",
            "tautomer_conflict_unresolved", "unresolved_structure"):
        errors.append(f"unknown identity_status: {record.get('identity_status')}")
    if record.get("identity_status") in ("tautomer_conflict_unresolved",
                                         "unresolved_structure"):
        if record.get("identity_status") == "unresolved_structure":
            # unresolved structures legitimately have no charge/multiplicity
            return errors
    try:
        int(record.get("formal_charge", "0"))
    except ValueError:
        errors.append("formal_charge must be an integer")
    try:
        if int(record.get("multiplicity", "1")) < 1:
            errors.append("multiplicity must be >= 1")
    except ValueError:
        errors.append("multiplicity must be an integer")
    return errors


def is_neutral_only_entity(entity_type: str) -> bool:
    return entity_type == "neutral_single"


def assert_no_salt_mixing(records: Iterable[Mapping[str, str]]) -> list[str]:
    """A neutral-single panel must not contain salt/ion or metal complex rows."""
    bad = []
    for r in records:
        et = r.get("entity_type")
        if et and et != "neutral_single":
            bad.append(r.get("molecule_id") or r.get("inchikey") or "?")
    return bad


# --- UER020: units ---------------------------------------------------------
def convert_energy(value: float, src: str, dst: str) -> float:
    if src == dst:
        return float(value)
    if src not in UNIT_CHOICES["energy"] or dst not in UNIT_CHOICES["energy"]:
        raise ContractError(f"unsupported energy unit: {src!r} -> {dst!r}")
    hartree = {"eV": 1.0 / EV_PER_HARTREE,
               "kcal/mol": 1.0 / KCAL_PER_HARTREE,
               "a.u.": 1.0}[src] * float(value)
    return hartree * {"eV": EV_PER_HARTREE, "kcal/mol": KCAL_PER_HARTREE,
                      "a.u.": 1.0}[dst]


def convert_dipole(value: float, src: str, dst: str) -> float:
    if src == dst:
        return float(value)
    if src not in UNIT_CHOICES["dipole"] or dst not in UNIT_CHOICES["dipole"]:
        raise ContractError(f"unsupported dipole unit: {src!r} -> {dst!r}")
    debye = float(value) * (1.0 if src == "D" else DIPOLE_DEBYE_PER_AU)
    return debye / (1.0 if dst == "D" else DIPOLE_DEBYE_PER_AU)


def convert_viscosity(value: float, src: str, dst: str) -> float:
    if src == dst:
        return float(value)
    if (src, dst) == ("cP", "Pa s"):
        return float(value) * 1e-3
    if (src, dst) == ("Pa s", "cP"):
        return float(value) * 1e3
    raise ContractError(f"unsupported viscosity unit: {src!r} -> {dst!r}")


def convert_density(value: float, src: str, dst: str) -> float:
    if src == dst:
        return float(value)
    if (src, dst) == ("g/cm3", "kg/m3"):
        return float(value) * 1000.0
    if (src, dst) == ("kg/m3", "g/cm3"):
        return float(value) / 1000.0
    raise ContractError(f"unsupported density unit: {src!r} -> {dst!r}")


def roundtrip_ok(value: float, src: str, dst: str, conv, tol: float = 1e-9) -> bool:
    back = conv(conv(value, src, dst), dst, src)
    return abs(back - value) <= tol * max(1.0, abs(value))


# --- UER021: experimental conditions and composition -----------------------
@dataclass(frozen=True)
class ExperimentalCondition:
    T_K: float | None = None
    pressure_Pa: float | None = None
    phase: str = "unknown"
    frequency_Hz: float | None = None       # None = not reported
    frequency_semantics: str = "unknown"    # static | finite | unknown

    def __post_init__(self):
        if self.phase not in PHASES:
            raise ContractError(f"unknown phase: {self.phase!r}")
        if self.frequency_semantics not in FREQUENCY_SEMANTICS:
            raise ContractError(
                f"unknown frequency semantics: {self.frequency_semantics!r}")
        if self.T_K is not None and self.T_K <= 0:
            raise ContractError("T_K must be > 0")
        if self.pressure_Pa is not None and self.pressure_Pa <= 0:
            raise ContractError("pressure_Pa must be > 0")
        if self.frequency_Hz is not None and self.frequency_Hz < 0:
            raise ContractError("frequency_Hz must be >= 0")
        if self.frequency_semantics == "static" and self.frequency_Hz not in (None, 0):
            raise ContractError("static semantics but nonzero frequency")
        if self.frequency_semantics == "finite" and self.frequency_Hz in (None, 0):
            raise ContractError("finite semantics needs a positive frequency")

    @property
    def is_static(self) -> bool:
        return self.frequency_semantics == "static"


def composition_fraction(values: Mapping[str, float], basis: str) -> float:
    """Validate a composition vector on the declared basis (mole or volume)."""
    if basis not in ("mole", "volume"):
        raise ContractError(f"composition basis must be mole/volume, got {basis!r}")
    vals = list(values.values())
    if not vals:
        raise ContractError("empty composition")
    if any(v < 0 for v in vals):
        raise ContractError("negative composition fraction")
    return float(sum(vals))


def validate_composition(values: Mapping[str, float], basis: str,
                         tol: float = 1e-6) -> None:
    total = composition_fraction(values, basis)
    if abs(total - 1.0) > tol:
        raise ContractError(f"{basis} fractions sum to {total}, not 1")


def forbidden_mixing(a: Mapping[str, float], a_basis: str,
                     b: Mapping[str, float], b_basis: str) -> bool:
    """Return True if two vectors would be mixed across mole/volume bases."""
    if a_basis == b_basis:
        return False
    return bool(set(a) & set(b))


# --- UER022: admission and evidence grade ----------------------------------
def eligible_for_primary(qc_grade: str, eligible: bool, identity_status: str,
                         context_legal: bool = True) -> bool:
    """Primary analysis only accepts eligible QC-A, resolved and legal context."""
    return (qc_grade == "QC-A" and bool(eligible)
            and identity_status in ("resolved", "resolved_electronic_state")
            and bool(context_legal))


def uses_target_flag(record: Mapping[str, str]) -> bool:
    return str(record.get("uses_target", "false")).lower() == "true"


def reject_target_contamination(records: Iterable[Mapping[str, str]]) -> list[str]:
    return [str(r.get("feature_id", "?")) for r in records
            if uses_target_flag(r)]


# --- UER017: conformer / geometry hash -------------------------------------
def geometry_hash_is_well_formed(value: str) -> bool:
    s = str(value or "")
    return len(s) == 64 and all(c in "0123456789abcdef" for c in s)


def same_conformer(a: Mapping[str, str], b: Mapping[str, str]) -> bool:
    """Two conformers are identical only with the same geometry hash, method
    context and microstate; otherwise they stay separate."""
    return (a.get("microstate_id") == b.get("microstate_id")
            and a.get("geometry_sha256") == b.get("geometry_sha256")
            and a.get("context_id") == b.get("context_id"))
