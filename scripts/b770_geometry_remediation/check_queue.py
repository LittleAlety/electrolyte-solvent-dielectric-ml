"""Inspect WHU-HPC queue and user submission limits."""

from pathlib import Path

import paramiko

p = Path("C:/Users/Little Alety/.ssh")
with paramiko.SSHClient() as c:
    c.load_host_keys(str(p / "known_hosts"))
    c.connect(
        "202.114.96.180",
        username="pengqihang",
        key_filename=str(p / "id_ed25519_whu"),
        timeout=15,
        look_for_keys=False,
        allow_agent=False,
    )
    for cmd in [
        "squeue -h -u pengqihang -o '%i|%j|%T|%R'",
        "sacctmgr -nP show qos format=Name,MaxSubmitJobsPU,MaxJobsPU,MaxTRESPU",
        "sacctmgr -nP show assoc where user=pengqihang format=Account,Partition,QOS,MaxSubmitJobs",
    ]:
        _, o, e = c.exec_command(cmd, timeout=20)
        print(cmd)
        print(o.read().decode(), e.read().decode())
