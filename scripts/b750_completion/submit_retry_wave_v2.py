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
accounting = checked("sacct -X -S 2026-11-28 -u pengqihang -n -o JobID,JobName%30,State")
if record["jobs"] or re.search(r"b750_retry", queue + accounting):
    raise RuntimeError("Possible duplicate submission")
record["deferred_indices"] = list(range(19, 28))
for array, wall in [("1-18%3", "12:00:00"), ("28-29%1", "24:00:00")]:
    try:
        prefix = f"cd {remote} && sbatch "
        command = f"--time={wall} --array={array} run.sbatch"
        record["preflight"].append(checked(prefix + "--test-only " + command))
        result = checked(prefix + "--parsable " + command)
        job_id = result.split(";")[0]
        if not job_id.isdigit():
            raise RuntimeError(result)
        record["jobs"].append({"job_id": job_id, "array": array, "wall": wall})
    except RuntimeError as error:
        record.setdefault("rejected_requests", []).append({"array": array, "error": str(error)})
    finally:
        record["updated_at"] = datetime.now(UTC).isoformat()
        receipt.write_text(json.dumps(record, indent=2), encoding="utf8")
print(json.dumps(record))
print(checked('squeue -h -u pengqihang -o "%i %j %T %R"'))
c.close()
