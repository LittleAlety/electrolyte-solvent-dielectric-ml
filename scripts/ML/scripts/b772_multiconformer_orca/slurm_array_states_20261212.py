"""Versioned complete-denominator Slurm array accounting parser."""
import re

TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "NODE_FAIL", "OUT_OF_MEMORY",
            "BOOT_FAIL", "PREEMPTED", "DEADLINE", "REVOKED", "SPECIAL_EXIT"}
SUPPORTED = TERMINAL | {"PENDING", "RUNNING", "CONFIGURING", "COMPLETING", "SUSPENDED",
                        "REQUEUED", "REQUEUE_FED", "REQUEUE_HOLD", "RESIZING", "SIGNALING", "STAGE_OUT"}


def base_state(state):
    token = state.split()[0].rstrip("+") if state.strip() else ""
    if token not in SUPPORTED:
        raise ValueError(f"Unsupported scheduler state: {state}")
    return token


def array_states(accounting, job_id, count):
    if not re.fullmatch(r"\d+", str(job_id)) or not isinstance(count, int) or not 1 <= count <= 10000:
        raise ValueError("Unsafe array scope")
    grouped, explicit = {}, {}
    for line in accounting.splitlines():
        if not line.strip():
            continue
        fields = line.strip().split("|")
        if fields[-1] == "":
            fields.pop()
        if len(fields) != 3:
            raise ValueError("Malformed accounting record")
        task, state, exit_code = fields
        base_state(state)
        if not re.fullmatch(r"\d+:\d+", exit_code):
            raise ValueError("Malformed exit code")
        if task == str(job_id):
            continue
        if re.fullmatch(re.escape(str(job_id)) + r"(?:_\d+)?\.(?:batch|extern)", task):
            continue
        prefix = str(job_id) + "_"
        if not task.startswith(prefix):
            raise ValueError("Accounting outside requested job")
        suffix = task[len(prefix):]
        if suffix.isdecimal():
            index = int(suffix)
            if not 1 <= index <= count or str(index) in explicit:
                raise ValueError("Out-of-scope or duplicate explicit task")
            explicit[str(index)] = [state, exit_code]
            continue
        match = re.fullmatch(r"\[([0-9,-]+)(?:%[1-9]\d*)?\]", suffix)
        if not match:
            raise ValueError("Malformed array range")
        for item in match[1].split(","):
            bounds = re.fullmatch(r"([1-9]\d*)(?:-([1-9]\d*))?", item)
            if not bounds:
                raise ValueError("Malformed range bounds")
            first, last = int(bounds[1]), int(bounds[2] or bounds[1])
            if not 1 <= first <= last <= count:
                raise ValueError("Array range outside manifest scope")
            for index in range(first, last + 1):
                key = str(index)
                if key in grouped:
                    raise ValueError("Overlapping compressed ranges")
                grouped[key] = [state, exit_code]
    result = grouped | explicit
    if set(result) != {str(i) for i in range(1, count + 1)}:
        raise ValueError("Missing full array denominator")
    return result
