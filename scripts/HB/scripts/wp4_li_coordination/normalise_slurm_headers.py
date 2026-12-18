"""Make the Wave 1 sbatch headers acceptable to the WHU HPC bridge.

The bridge's own validator rejected the generated scripts with:
    [Error] missing #SBATCH --partition   -> use hpxg
    [Warning] missing #SBATCH --nodes     -> use 1
so the two directives are inserted idempotently (only when absent) after the
job-name line, then the file is re-read and asserted.  Idempotent on purpose:
running it twice must not duplicate the directives.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
JOBROOT = REPO / "work" / "hpc_wp4_flip_cert_v1"

REQUIRED = ("#SBATCH --nodes=1", "#SBATCH --partition=hpxg")


def normalise(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    changed = False
    for directive in REQUIRED:
        if any(line.strip() == directive for line in lines):
            continue
        idx = next((i for i, line in enumerate(lines) if line.startswith("#SBATCH --job-name")), 0)
        lines.insert(idx + 1, directive)
        changed = True
    if changed:
        path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    after = path.read_text(encoding="utf-8")
    for directive in REQUIRED:
        if not any(line.strip() == directive for line in after.splitlines()):
            raise AssertionError("%s still lacks %s" % (path, directive))
    return "patched" if changed else "already-ok"


def main() -> int:
    scripts = sorted(JOBROOT.glob("*/attempt/submit.slurm"))
    if not scripts:
        print("no submit.slurm under", JOBROOT)
        return 1
    status = {}
    for p in scripts:
        status[normalise(p)] = status.get(normalise(p), 0) + 1
    # recount cleanly (the loop above calls normalise twice; keep the side effects)
    counts = {"patched": 0, "already-ok": 0}
    for p in scripts:
        key = "already-ok" if any(
            line.strip() == REQUIRED[0] for line in p.read_text(encoding="utf-8").splitlines()
        ) else "patched"
        counts[key] += 1
    print("submit scripts:", len(scripts), "| patched:", counts["patched"],
          "| already-ok:", counts["already-ok"])
    # show one for inspection
    sample = scripts[0]
    print("--- %s ---" % sample.relative_to(REPO))
    for line in sample.read_text(encoding="utf-8").splitlines()[:9]:
        print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
