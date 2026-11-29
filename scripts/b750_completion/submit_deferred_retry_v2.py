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
from datetime import UTC, datetime

out = pathlib.Path("outputs/b750_completion/retry_batch_20261128")
receipt = out / "submission_record.json"
record = json.loads(receipt.read_bytes())
remote = json.loads((out / "manifest.json").read_bytes())["remote_dir"]


def checked(command):
    _, o, e = c.exec_command(command, timeout=30)
    a = o.read().decode().strip()
    b = e.read().decode().strip()
    if o.channel.recv_exit_status() != 0:
        raise RuntimeError(a + " " + b)
    return (a + " " + b).strip()


queue = checked('squeue -h -u pengqihang -o "%i %j %T"')
jobs = {j["job_id"] for j in record["jobs"]}
for line in queue.splitlines():
    identity, name, *_ = line.split()
    if name == "b750_retry" and identity.split("_")[0] not in jobs:
        raise RuntimeError("Unrecorded active B750 job: " + identity)
if record["deferred_indices"] != list(range(19, 28)):
    raise RuntimeError("Deferred wave already submitted or unknown receipt")
# Wait for the first array to leave the queue. Its final transition also releases
# the concurrent CPU slots used to set the initial 3+1 concurrency split.
if any(line.split()[0].split("_")[0] == "4661760" for line in queue.splitlines()):
    print("DEFERRED: wait for 4661760 to finish to retain aggregate concurrency <=4")
else:
    prefix = f"cd {remote} && sbatch "
    options = "--time=12:00:00 --array=19-27%3 --job-name=b750_retry_tail run.sbatch"
    command = f"cd {remote} && mkdir .tail-submit-lock && sbatch --parsable {options}"
    record["preflight"].append(checked(prefix + "--test-only " + options))
    result = checked(command)
    job_id = result.split(";")[0]
    if not job_id.isdigit():
        raise RuntimeError("Inspect remote submission lock before retry: " + result)
    record["jobs"].append({"job_id": job_id, "array": "19-27%3", "wall": "12:00:00"})
    record["deferred_indices"] = []
    record["updated_at"] = datetime.now(UTC).isoformat()
    temp = receipt.with_suffix(".tmp")
    temp.write_text(json.dumps(record, indent=2), encoding="utf8")
    temp.replace(receipt)
    print(json.dumps(record))
c.close()
