"""Serialize strict portable checksum manifests for the protected HPC bridge."""

import re

DENSITY_INPUTS = ("job.gbw", "job.densities", "job.densitiesinfo")


def density_input_hashes(directory, hashes):
    """The binary metadata companion is mandatory, even when GBW is readable."""
    required = [directory + "/" + name for name in DENSITY_INPUTS]
    missing = [name for name in required if name not in hashes]
    if missing:
        raise ValueError(f"Missing density companion input: {missing}")
    return {name: hashes[name] for name in required}


def checksum_manifest_bytes(hashes):
    """Return ASCII LF bytes; never let Windows text I/O translate newlines."""
    rows = []
    for path, digest in hashes.items():
        if not re.fullmatch(r"/[A-Za-z0-9_./-]+", path) or ".." in path.split("/"):
            raise ValueError("Unsupported remote path")
        if not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError("Invalid SHA256")
        rows.append(f"{digest}  {path}\n")
    if not rows:
        raise ValueError("Empty checksum manifest")
    return "".join(rows).encode("ascii")
