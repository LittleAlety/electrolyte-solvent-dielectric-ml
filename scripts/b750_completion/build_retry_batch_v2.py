import argparse

import paramiko

parser = argparse.ArgumentParser()
parser.add_argument("--key", required=True)
parser.add_argument("--known-hosts", required=True)
args = parser.parse_args()
c = paramiko.SSHClient()
c.load_host_keys(args.known_hosts)
c.connect("202.114.96.180", username="pengqihang", key_filename=args.key, timeout=12)
import csv
import hashlib
import json
import math
import pathlib
import re
import shlex

root = pathlib.Path.cwd()
base = root / "outputs/b740_expansion/dft_expansion"
out = root / "outputs/b750_completion/retry_batch_20261128"
remote = "/project/pengqihang/b742/retry_batch_20261128"
orig = "/project/pengqihang/b742/package_opt"
prior = "/project/pengqihang/b742/retry_opt_20261126"
jobs = json.loads((base / "package_opt/manifest.json").read_bytes())["jobs"]
audit = json.loads(
    (root / "outputs/b750_completion/failure_diagnostics/failure_diagnostics.json").read_bytes()
)["rows"]
with (base / "results_opt/validation/validation_ledger.csv").open(encoding="utf8") as f:
    ledger = {r["inchikey"]: r for r in csv.DictReader(f)}
sha = lambda b: hashlib.sha256(b).hexdigest()


def remote_cmd(s):
    _, o, e = c.exec_command(s, timeout=45)
    x = o.read().decode()
    y = e.read().decode()
    if o.channel.recv_exit_status():
        raise RuntimeError(x + y)
    return x


queue = remote_cmd('squeue -h -u pengqihang -o "%i %j %T"')
if re.search(r"b742|b750", queue):
    raise RuntimeError("Active B742/B750 jobs: " + queue)
remote_cmd("test ! -e " + remote)
probe = "import pathlib,json; p=pathlib.Path('/project/pengqihang/b742'); print(json.dumps({d.name:{f.parent.name:['ORCA TERMINATED NORMALLY' in (t:=f.read_text(errors='replace')),'THE OPTIMIZATION HAS CONVERGED' in t] for f in (d/'jobs').glob('*/job.out')} for d in [p/'package_opt',p/'retry_opt_20261126']}))"
state = json.loads(remote_cmd("python3 -c " + shlex.quote(probe)))


def frames(raw, n):
    lines = raw.decode().splitlines()
    parsed = []
    for i in range(0, len(lines), n + 2):
        block = lines[i : i + n + 2]
        if len(block) < n + 2:
            break
        if int(block[0]) != n:
            raise ValueError("XYZ atom count")
        atoms = [s.split() for s in block[2:]]
        if not all(len(a) == 4 and all(math.isfinite(float(x)) for x in a[1:]) for a in atoms):
            raise ValueError("XYZ coordinates")
        parsed.append(([a[0] for a in atoms], ("\n".join(block) + "\n").encode()))
    return parsed


s = c.open_sftp()
records = []
for j, d in zip(jobs, audit, strict=True):
    ik = j["inchikey"]
    assert ik == d["inchikey"]
    old = state["package_opt"].get(ik)
    new = state["retry_opt_20261126"].get(ik)
    if ledger[ik]["status"] == "ACCEPTED":
        assert [True, True] in (old, new)
        continue
    assert [True, True] not in (old, new)
    local = base / "package_opt/jobs" / ik
    inp = (local / "job.inp").read_bytes()
    geo = (local / "geom.xyz").read_bytes()
    assert sha(inp) == j["inp_sha256"] and sha(geo) == j["geom_sha256"]
    kind = d["diagnosis"]
    source = "frozen_geom.xyz"
    if kind == "NOT_STARTED_NO_OUTPUT":
        assert old is None
    else:
        assert old == ([False, False] if kind == "INTERRUPTED_OUTPUT" else [True, False])
        with s.open(f"{orig}/jobs/{ik}/job.xyz", "rb") as f:
            raw = f.read()
        orig_symbols = frames(geo, j["n_atoms"])[0][0]
        symbol, final = frames(raw, j["n_atoms"])[-1]
        assert symbol == orig_symbols
        geo = raw
        source = "job.xyz"
        if kind == "INTERRUPTED_OUTPUT":
            with s.open(f"{orig}/jobs/{ik}/job_trj.xyz", "rb") as f:
                tr = f.read()
            traj = frames(tr, j["n_atoms"])
            assert traj and all(at == orig_symbols for at, _ in traj)
            for nm, raw in [("interrupted_job.xyz", geo), ("interrupted_job_trj.xyz", tr)]:
                p = out / "evidence" / nm
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(raw)
            with s.open(f"{orig}/jobs/{ik}/job.out", "rb") as f:
                raw = f.read()
            (out / "evidence/interrupted_job.out").write_bytes(raw)
            geo = traj[-1][1]
            source = f"job_trj.xyz:last_complete_frame={len(traj)}"
        nl = b"\r\n" if b"\r\n" in inp else b"\n"
        mark = b"* xyzfile"
        assert inp.count(mark) == 1 and b"%geom" not in inp.lower()
        inp = inp.replace(mark, nl.join([b"%geom", b"  MaxIter 300", b"end", b"", mark]))
    dest = out / "jobs" / ik
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "job.inp").write_bytes(inp)
    (dest / "geom.xyz").write_bytes(geo)
    records.append(
        dict(
            j,
            diagnosis=kind,
            restart_source=source,
            input_sha256=sha(inp),
            geometry_sha256=sha(geo),
            original_output_sha256=d.get("sha256"),
            wall_hours=24 if j["n_atoms"] >= 49 else 12,
        )
    )
assert len(records) == 29 and len({x["inchikey"] for x in records}) == 29
records.sort(
    key=lambda r: (r["wall_hours"], r["diagnosis"] != "NOT_STARTED_NO_OUTPUT", r["inchikey"])
)
for i, r in enumerate(records, 1):
    r["array_index"] = i
(out / "joblist.txt").write_bytes("".join(r["inchikey"] + "\n" for r in records).encode())
(out / "manifest.json").write_text(
    json.dumps(
        {
            "baseline": "7c8d71406f3b1c703b7ded843ce50f7818aba6f5",
            "remote_dir": remote,
            "jobs": records,
            "original_manifest_sha256": sha((base / "package_opt/manifest.json").read_bytes()),
            "queue_before": queue,
        },
        indent=2,
    ),
    encoding="utf8",
)
(out / "run.sbatch").write_bytes(
    (
        '#!/bin/bash\n#SBATCH --job-name=b750_retry\n#SBATCH -p hpxg\n#SBATCH -N 1\n#SBATCH --ntasks=4\n#SBATCH --cpus-per-task=1\n#SBATCH --time=12:00:00\n#SBATCH --output=slurm-%A_%a.out\nset -eo pipefail\nmodule load openmpi/5.0\nsource "$HOME/project/soft/orca/env.sh"\nik=$(sed -n "$SLURM_ARRAY_TASK_ID p" "$SLURM_SUBMIT_DIR/joblist.txt")\ntest -n "$ik"\ncd "$SLURM_SUBMIT_DIR/jobs/$ik"\n(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)'
        + "\n"
    ).encode()
)
s.close()
c.close()
print(
    json.dumps(
        {
            "counts": {
                k: sum(r["diagnosis"] == k for r in records)
                for k in {r["diagnosis"] for r in records}
            },
            "long_jobs": [
                (r["array_index"], r["n_atoms"]) for r in records if r["wall_hours"] == 24
            ],
        }
    )
)
