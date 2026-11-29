import argparse

import paramiko

parser = argparse.ArgumentParser()
parser.add_argument("--key", required=True)
parser.add_argument("--known-hosts", required=True)
args = parser.parse_args()
c = paramiko.SSHClient()
c.load_host_keys(args.known_hosts)
c.connect("202.114.96.180", username="pengqihang", key_filename=args.key, timeout=12)
import json
import pathlib
import re
from datetime import UTC, datetime

out = pathlib.Path("outputs/b750_completion/retry_batch_20261128")
manifest = json.loads((out / "manifest.json").read_bytes())
remote = manifest["remote_dir"]


def checked(command):
    _, o, e = c.exec_command(command, timeout=30)
    a = o.read().decode().strip()
    b = e.read().decode().strip()
    if o.channel.recv_exit_status() != 0:
        raise RuntimeError(a + " " + b)
    return (a + " " + b).strip()


queue = checked('squeue -h -u pengqihang -o "%i %j %T"')
if re.search(r"b742|b750", queue):
    raise RuntimeError(queue)
checked("mkdir " + remote + " && mkdir " + remote + "/jobs")
s = c.open_sftp()
try:
    for j in manifest["jobs"]:
        ik = j["inchikey"]
        s.mkdir(f"{remote}/jobs/{ik}")
        for name in ("geom.xyz", "job.inp"):
            s.put(str(out / "jobs" / ik / name), f"{remote}/jobs/{ik}/{name}")
    for name in ("run.sbatch", "joblist.txt", "manifest.json"):
        s.put(str(out / name), f"{remote}/{name}")
finally:
    s.close()
prefix = f"cd {remote} && sbatch "
specs = [("1-27%3", "12:00:00"), ("28-29%1", "24:00:00")]
record = {"submitted_at": datetime.now(UTC).isoformat(), "jobs": [], "preflight": []}
try:
    for array, wall in specs:
        command = f"--time={wall} --array={array} run.sbatch"
        record["preflight"].append(checked(prefix + "--test-only " + command))
    for array, wall in specs:
        command = f"--time={wall} --array={array} run.sbatch"
        result = checked(prefix + "--parsable " + command)
        job_id = result.split(";")[0]
        if not job_id.isdigit():
            raise RuntimeError(result)
        record["jobs"].append({"job_id": job_id, "array": array, "wall": wall})
finally:
    (out / "submission_record.json").write_text(json.dumps(record, indent=2), encoding="utf8")
    print(json.dumps(record))
print(checked('squeue -h -u pengqihang -o "%i %j %T %R"'))
c.close()
