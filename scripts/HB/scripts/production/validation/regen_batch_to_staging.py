# -*- coding: utf-8 -*-
"""把批生成器的产物「算到可写区」——受限进程下的重生成辅助（docs/68 §2.1）。

## 为什么需要它

`build_physics_completion_batch.py` 需要 scipy，**规范环境是 review venv**
（Python 3.10.11 / numpy 2.2.6 / scipy 1.15.3，见 docs/68）。但在本机受限进程下，
review venv **能算、不能写** `电解液溶剂HB-Code/` 子树（该目录没有 Low 完整性标签），
直接跑生成器会在写盘那一步 `PermissionError`。

本工具只做一件事：调用生成器的 `build_all()`，把**指定的**相对路径写到 `--out` 下
（可写区，例如工作区根的 `_staging/gen_out/`），然后由调用方把变了的文件拷回仓库，
最后用 review venv `--check` 逐字节复核。

它**不**决定哪些文件该更新、**不**改写仓库——那两步留给人和 `--check`。

## 用法

```bash
# 只导出这次可能要变的几个（推荐：diff 面最小）
./.venv-review-20261103/Scripts/python.exe -B scripts/production/validation/regen_batch_to_staging.py \
    --out ../_staging/gen_out \
    outputs/week39/wp2_acceptance.csv docs/60_week39_wp2_free_energy_labels.md

# 不传路径 = 导出全部产物（用于整体比对，别直接全拷回去）
./.venv-review-20261103/Scripts/python.exe -B scripts/production/validation/regen_batch_to_staging.py \
    --out ../_staging/gen_out_all
```

写出的文件一律 LF（与生成器自身口径一致），并逐文件打印相对路径，便于 `cp` 回仓库。
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", required=True,
                        help="可写的输出根目录（如 ../_staging/gen_out）")
    parser.add_argument("paths", nargs="*",
                        help="要导出的仓库相对路径；不传 = 全部产物")
    args = parser.parse_args(argv)

    sys.path.insert(0, str(REPO / "scripts"))
    # 注意：scipy 是**懒加载**的——模块 import 本身不碰 scipy，真正缺 scipy 的时刻在
    # build_all() 内部（它才去 import electrolyte_ranking.ranking）。所以两个步骤要一起护住，
    # 否则在项目 .venv 里跑会抛裸 traceback，而不是给出"用 review venv"的指引。
    try:
        import build_physics_completion_batch as gen
        files = gen.build_all()
    except ModuleNotFoundError as exc:          # 最常见：在项目 .venv 里跑，没有 scipy
        raise SystemExit(
            "需要 scipy —— 请用 review venv 运行本工具，不要往项目 .venv 装 scipy。\n"
            "原始错误：%s\n详见 docs/68_generator_environment_and_known_gaps.md" % exc)
    wanted = args.paths or sorted(files)
    out_root = Path(args.out)
    missing = [rel for rel in wanted if rel not in files]
    if missing:
        raise SystemExit("这些路径不在生成器产物里：%s" % ", ".join(missing))

    written = 0
    for rel in wanted:
        target = out_root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(files[rel], encoding="utf-8", newline="\n")
        print("staged %s (%d bytes)" % (rel, len(files[rel].encode("utf-8"))))
        written += 1
    print("staged %d/%d files -> %s" % (written, len(files), out_root))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
