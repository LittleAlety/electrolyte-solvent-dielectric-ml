"""无人值守链的收敛判据（supervisor_policy）+ 监守脚本本身。

本阶段唯一的目标是「把四分子 20 条腿算完」，所以这里钉两件事：
1. 判据不能把「还在推进」误判成「该放弃」——旧版固定跑 N 轮就退出、删锁、不再有人拉起，
   一轮里撞上 smpd 刚死的窗口，整条链就静默停在半路；
2. 监守不能为了赶时间偷偷放宽用户的硬要求（全机最多 2 个 ORCA 作业）。
"""

from __future__ import annotations
from _prod_paths import PROD_DIR, prod_script


import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = prod_script("supervisor_policy.py")
SUPERVISOR = prod_script("supervise_pending.ps1")


def _load():
    spec = importlib.util.spec_from_file_location("supervisor_policy_under_test", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_counting_uses_the_queue_inventory_vocabulary():
    module = _load()
    rows = [{"status": "computed"}, {"status": "failed"}, {"status": "partial"},
            {"status": "missing"}, {"status": "computed"}]
    assert module.computed_count(rows) == 2
    assert module.computed_count([]) == 0


def test_progress_resets_the_stall_counter():
    module = _load()
    # before=10 -> after=12：涨了，就该清零 stalled 并继续，不被之前的 2 次无进展拖累
    assert module.decide(10, 12, 20, 1, 2, 6, 3) == (module.CONTINUE, 0)
    # 连续无进展才累加
    assert module.decide(12, 12, 20, 2, 0, 6, 3) == (module.CONTINUE, 1)
    assert module.decide(12, 12, 20, 3, 1, 6, 3) == (module.CONTINUE, 2)
    assert module.decide(12, 12, 20, 4, 2, 6, 3) == (module.STOP_STALLED, 3)


def test_complete_target_is_always_done():
    module = _load()
    assert module.decide(19, 20, 20, 1, 0, 6, 3) == (module.DONE, 0)
    # 已经全齐时即使 stalled 很多也不能判成停：先判 DONE
    assert module.decide(20, 20, 20, 5, 99, 6, 3) == (module.DONE, 99)


def test_round_cap_only_backstops_and_never_ends_a_productive_run_early():
    module = _load()
    # 有进展但在轮数上限：报 stop_round_cap（而不是停摆），调用方据此提示「重新拉起即可继续」
    assert module.decide(18, 19, 20, 6, 0, 6, 3) == (module.STOP_ROUND_CAP, 0)
    assert module.INCOMPLETE_EXIT == 3


def _parse_errors():
    """用 PowerShell 自己的解析器检查监守脚本语法；没有 powershell 就跳过。"""
    if shutil.which("powershell") is None:
        return None
    command = ("$errs=$null;"
               "[void][System.Management.Automation.Language.Parser]::ParseFile('%s',"
               "[ref]$null,[ref]$errs); Write-Output $errs.Count" % SUPERVISOR)
    done = subprocess.run(["powershell", "-NoProfile", "-NonInteractive", "-Command", command],
                          capture_output=True, text=True, errors="replace")
    assert done.returncode == 0, done.stderr
    return int(done.stdout.strip())


def test_supervisor_script_is_syntactically_valid():
    errors = _parse_errors()
    if errors is None:
        return
    assert errors == 0


def test_supervisor_waits_for_drivers_inside_every_round():
    text = SUPERVISOR.read_text(encoding="utf-8-sig")
    loop = text.index("while ($round -lt $MaxRounds)")
    assert text.index("Wait-ForDrivers", loop) > loop, \
        "每轮开跑前都要重新等驱动退出，否则残留的旧驱动会让队列拒绝启动、被误判成无进展"
    assert "for ($round = 1; $round -le 3" not in text, "旧的固定轮数循环必须已被移除"


def test_supervisor_never_raises_the_orca_concurrency_cap():
    text = SUPERVISOR.read_text(encoding="utf-8-sig")
    assert "run_wp2_queue.py --run" in text
    assert "--max-jobs" not in text, "监守不得放宽并发上限（用户硬要求：不要占满机器）"
    assert "--force" not in text, "监守不得绕过「已有作业在跑」的保护"
    assert "_supervisor.lock" in text, "单实例锁必须在，否则两个监守会把并发叠成 4 个"


def test_supervisor_uses_the_tested_policy_and_reports_incomplete():
    text = SUPERVISOR.read_text(encoding="utf-8-sig")
    assert "supervisor_policy.py" in text, "收敛判据必须走有单测的模块，不能埋回 .ps1 分支"
    assert "--decide" in text and "--computed-count" in text
    assert "run_to_closure.py --commit" in text
    assert "INCOMPLETE" in text and "exit 3" in text, "没算完必须以非零退出并写清楚，好让调用方重新拉起"


def test_supervisor_makes_peer_driver_waiting_observable():
    """旧版 Wait-ForDrivers 是纯静默空转：对等驱动不退时，日志里只剩一条「waiting」，
    看不出在等谁、等了多久（现场曾连续数小时无新日志）。空转本身是对的——它守的是
    全机 2 ORCA 上限——但必须可观测，否则卡点只能靠人去猜。"""
    text = SUPERVISOR.read_text(encoding="utf-8-sig")
    start = text.index("function Wait-ForDrivers")
    body = text[start:text.index("\n}\n", start)]
    assert "blocked_by_peer_drivers" in body, "等待对等驱动时必须有周期性心跳日志"
    assert "Format-DriverSummary" in body, "心跳必须写清在等哪些进程，否则仍看不出卡点"
    assert "% 600" in body, "心跳要有固定节流，不能每 120s 都刷一行"


def test_supervisor_keeps_the_wide_driver_match_to_hold_the_cap():
    """监守的「忙」口径**不得**收窄成「只认自己」：对等驱动可能正在推进同一队列的其它腿，
    收窄归属会让两批 ORCA 叠加，直接突破用户硬要求（全机最多 2 个 ORCA 作业）。"""
    text = SUPERVISOR.read_text(encoding="utf-8-sig")
    assert "-match 'orca'" in text, "orca 口径必须保持宽匹配（含 MPI 子进程）"
    assert "-eq 'orca.exe'" not in text, "监守不得把口径收窄成只认真 orca.exe"
