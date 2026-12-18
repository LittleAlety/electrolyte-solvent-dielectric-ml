"""Read-only, raw-byte repository inventory; never infer scientific admission."""
import argparse
import hashlib
import html
import json
import os
import re
import sqlite3
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

EXCLUDED = {'.git', '.venv', '.venv-chemprop', 'node_modules', '__pycache__',
            '.pytest_cache', '.ruff_cache'}
LOG_EXTENSIONS = {'.out', '.log'}
RAW_EXTENSIONS = {'.xyz', '.hess', '.gbw', '.engrad', '.densities', '.densitiesinfo',
                  '.wbo', '.charges', '.xtbrestart', '.mol', '.sdf', '.traj', '.trr',
                  '.xtc', '.gro', '.cpt'}


def discover(root, output):
    """Include ignored research files, but never follow links or runtime environments."""
    paths, skipped, errors = [], [], []

    def onerror(error):
        name = Path(error.filename).relative_to(root).as_posix() if error.filename else '.'
        errors.append({'path': name, 'error': str(error)})

    for current, dirs, files in os.walk(root, followlinks=False, onerror=onerror):
        keep = []
        for name in sorted(dirs):
            p = Path(current) / name
            if name in EXCLUDED or name.startswith('repository_data_catalog_') or p == output:
                continue
            if p.is_symlink() or p.is_junction():
                skipped.append(p.relative_to(root).as_posix())
            else:
                keep.append(name)
        dirs[:] = keep
        for name in sorted(files):
            p = Path(current) / name
            if p.is_symlink():
                skipped.append(p.relative_to(root).as_posix())
            else:
                paths.append(p)
    return sorted(paths), skipped, errors


def classify(path):
    parts = path.parts
    suffix, name = path.suffix.lower(), path.name.lower()
    if parts[0] in {'scripts', 'src', 'tests', 'tools', '.github', 'notebooks'}:
        role = '代码与测试'
    elif parts[0] in {'docs', 'reports', 'paper'} or suffix == '.md':
        role = '报告与说明'
    elif suffix in {'.inp', '.sbatch', '.sh', '.mdp', '.top', '.itp'} or name == 'joblist':
        role = '计算输入与提交'
    elif suffix in RAW_EXTENSIONS:
        role = '原始计算与结构'
    elif suffix in LOG_EXTENSIONS:
        role = '日志（待辨识）'
    elif any(s in name for s in ('manifest', 'receipt', 'submission', 'acceptance',
                                'admission', 'sha256', 'readiness', 'verdict', 'ledger')):
        role = '溯源与验收记录'
    elif suffix in {'.pkl', '.joblib', '.ubj', '.pt', '.pth', '.ckpt'} or parts[0] == 'models':
        role = '模型资产'
    elif suffix in {'.csv', '.tsv', '.parquet', '.npz', '.npy', '.json', '.jsonl'}:
        role = '表格与派生数据'
    elif suffix in {'.png', '.svg', '.pdf', '.html'}:
        role = '图表或来源文档'
    elif parts[:2] in {('data', 'raw'), ('data', 'external'), ('data', 'external_raw'),
                        ('data', 'restricted')}:
        role = '原始来源与缓存'
    else:
        role = '其他支持文件'
    collection = '/'.join(parts[:2]) if len(parts) > 2 else parts[0] if len(parts) > 1 else '仓库根目录'
    historical = any(s.lower() in {'archive', 'archives', 'as_delivered', 'previous_current',
                                  'evidence_snapshots'} or '.bak_' in s.lower() for s in parts)
    return role, collection, historical


def log_signals(head, tail):
    """Bounded lexical evidence only, not a protocol/geometry/frequency validator."""
    text = head + '\n' + tail
    if 'O   R   C   A' in text or 'ORCA TERMINATED NORMALLY' in text:
        program = 'ORCA'
        if 'INPUT ERROR' in text:
            state, evidence = '输入错误', 'INPUT ERROR'
        elif 'ORCA TERMINATED NORMALLY' in tail:
            state, evidence = '正常结束标记', 'ORCA TERMINATED NORMALLY'
        elif 'ORCA finished by error termination' in text or 'ORCA TERMINATED ABNORMALLY' in text:
            state, evidence = '异常结束标记', 'ORCA error termination'
        else:
            state, evidence = '结束未确认', 'ORCA banner; no recognized terminal marker in sampled text'
    elif re.search(r'\bx T B\b|\*\s*x t b\s*\*|xtb version|normal termination of xtb', text, re.IGNORECASE):
        program = 'xTB'
        if 'abnormal termination' in text.lower():
            state, evidence = '异常结束标记', 'abnormal termination'
        elif 'normal termination of xtb' in tail.lower():
            state, evidence = '正常结束标记', 'normal termination of xtb'
        else:
            state, evidence = '结束未确认', 'xTB signature; no recognized terminal marker'
    else:
        program, state, evidence = '未识别', '未解析', ''
    return program, state, evidence


def inventory_file(root, path, tracked, ignored):
    before = path.stat()
    digest = hashlib.sha256()
    head, tail = b'', b''
    with path.open('rb') as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
            if len(head) < 131072:
                head = (head + chunk)[:131072]
            tail = (tail + chunk)[-262144:]
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError(f'File changed while hashing: {path}')
    rel = path.relative_to(root)
    role, collection, historical = classify(rel)
    program, state, evidence = '不适用', '不适用', ''
    if path.suffix.lower() in LOG_EXTENSIONS:
        program, state, evidence = log_signals(head.decode('utf8', errors='replace'),
                                              tail.decode('utf8', errors='replace'))
        if program != '未识别':
            role = '计算日志'
    return {'path': rel.as_posix(), 'collection': collection, 'role': role,
            'program': program, 'log_status': state, 'status_evidence': evidence,
            'bytes': after.st_size, 'mtime_ns': after.st_mtime_ns,
            'sha256': digest.hexdigest(), 'git_state': 'tracked' if rel.as_posix() in tracked
            else 'ignored_local' if rel.as_posix() in ignored else 'untracked',
            'historical_path_hint': historical, 'scientific_admission': 'NOT_INFERRED'}


def git_paths(root, paths):
    tracked = subprocess.check_output(['git', '-C', str(root), 'ls-files', '-z']).decode('utf8').split('\0')
    payload = b''.join(p.relative_to(root).as_posix().encode('utf8') + b'\0' for p in paths)
    result = subprocess.run(['git', '-C', str(root), 'check-ignore', '--stdin', '-z'],
                            input=payload, capture_output=True, check=False)
    if result.returncode not in (0, 1):
        raise RuntimeError(result.stderr.decode('utf8', errors='replace'))
    return set(tracked), set(result.stdout.decode('utf8').split('\0'))


def write_catalog(root, output, rows, skipped, errors):
    counts, groups = Counter(), defaultdict(list)
    collections = defaultdict(lambda: {'files': 0, 'bytes': 0, 'roles': Counter()})
    for row in rows:
        counts[row['role']] += 1
        groups[(row['bytes'], row['sha256'])].append(row['path'])
        item = collections[row['collection']]
        item['files'] += 1
        item['bytes'] += row['bytes']
        item['roles'][row['role']] += 1
    duplicates = [{'bytes_per_copy': size, 'sha256': sha, 'copies': len(paths), 'paths': paths}
                  for (size, sha), paths in groups.items() if len(paths) > 1]
    duplicates.sort(key=lambda d: (-d['bytes_per_copy'] * (d['copies'] - 1), d['sha256']))
    multiplicity = {p: d['copies'] for d in duplicates for p in d['paths']}
    db = sqlite3.connect(output / 'files.sqlite')
    columns = list(rows[0]) if rows else []
    db.execute('CREATE TABLE files (' + ','.join(f'"{c}" ' + (
        'INTEGER' if c in {'bytes', 'mtime_ns', 'historical_path_hint'} else 'TEXT') for c in columns) + ')')
    if rows:
        db.executemany('INSERT INTO files VALUES (' + ','.join('?' for _ in columns) + ')',
                       [tuple(r.values()) for r in rows])
    db.execute('CREATE INDEX files_sha ON files(sha256)')
    db.execute('CREATE INDEX files_collection ON files(collection)')
    db.execute('CREATE VIEW exact_duplicates AS SELECT sha256, bytes, COUNT(*) AS copies '
               'FROM files GROUP BY sha256, bytes HAVING COUNT(*) > 1')
    db.commit()
    assert db.execute('PRAGMA integrity_check').fetchone()[0] == 'ok'
    db.close()
    with (output / 'files.jsonl').open('w', encoding='utf8', newline='\n') as stream:
        for row in rows:
            stream.write(json.dumps(row, ensure_ascii=False) + '\n')
    (output / 'duplicates.json').write_text(json.dumps(duplicates, ensure_ascii=False, indent=2)
                                            + '\n', encoding='utf8')
    summary = {'schema': 'repository_data_catalog/v1', 'created_at': datetime.now(UTC).isoformat(),
               'root': str(root), 'file_count': len(rows), 'total_bytes': sum(r['bytes'] for r in rows),
               'roles': dict(counts), 'collections': dict(sorted(collections.items())),
               'git_states': dict(Counter(r['git_state'] for r in rows)),
               'log_signals': dict(Counter(r['program'] + ': ' + r['log_status'] for r in rows
                                          if r['role'] == '计算日志')),
               'exact_duplicate_groups': len(duplicates),
               'duplicate_copy_bytes': sum(d['bytes_per_copy'] * (d['copies'] - 1) for d in duplicates),
               'zero_byte_files': sum(r['bytes'] == 0 for r in rows),
               'excluded_directory_names': sorted(EXCLUDED),
               'excluded_catalogs': 'repository_data_catalog_* and output directory',
               'skipped_links_or_junctions': skipped, 'errors': errors, 'complete': not errors,
               'scope': 'Local working tree including ignored research data. No cluster query. '
                        'All file counts include repeated snapshots; not molecule/job/minimum counts. '
                        'Log statuses are bounded text signals, never scientific admission. '
                        'Historical flags are path hints only; no latest-version inference.'}
    (output / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    compact = [[r['path'], r['collection'], r['role'], r['program'], r['log_status'], r['bytes'],
                r['git_state'], r['sha256'], multiplicity.get(r['path'], 1)] for r in rows]
    template = Path(__file__).with_name('repository_data_catalog.html').read_text(encoding='utf8')
    data = json.dumps(compact, ensure_ascii=False).replace('<', '\\u003c')
    prefix = json.dumps(os.path.relpath(root, output).replace('\\', '/') + '/')
    page = template.replace('/*CATALOG_DATA*/[]', data).replace('/*ROOT_PREFIX*/""', prefix)
    page = page.replace('<!--SUMMARY-->', html.escape(
        f"{len(rows):,} 个文件 · {summary['total_bytes'] / 1e9:.3f} GB · "
        f"{len(duplicates):,} 组内容相同的副本 · {summary['created_at']}"))
    (output / 'index.html').write_text(page, encoding='utf8', newline='\n')
    write_readme(output, summary)
    return summary


def write_readme(output, summary):
    text = ['# 全仓计算数据总目录', '',
            '[打开可搜索总目录](index.html) · [机器摘要](summary.json) · [重复副本清单](duplicates.json)', '',
            f"盘点 {summary['file_count']:,} 个本地文件，原始大小 {summary['total_bytes']:,} 字节。",
            '包括 Git 忽略的研究文件及 .w18domain；排除 Git 内部、Python/Node 环境和缓存、目录自身及其他同类目录。',
            '原文件未移动、改名、删除或规范化；SHA256 按完整原始字节计算。不同路径的相同内容仍完整保留。', '',
            '文件数量含归档、重试、失败和重复副本，不等于分子、作业或合格极小值数量。',
            'ORCA/xTB 状态只来自日志开头128 KiB及结尾256 KiB的标记；正常结束不代表频率、身份或电子态验收通过。',
            '未识别日志及历史路径提示不作推断。此目录为本地快照，不是超算实时状态。', '',
            '## 怎么找', '',
            '- 按文件名、InChIKey、工作包编号或 SHA256 在网页搜索；可同时筛选用途、程序、日志状态、工作包和Git状态。',
            '- `files.jsonl`：逐文件路径、用途、原始大小、mtime_ns、SHA256、Git状态和日志标记证据。',
            '- `files.sqlite`：同一完整目录，可用 SQLite 查询；`exact_duplicates` 视图按原始字节哈希分组。',
            '- `duplicates.json`：相同内容的所有路径；副本字节数不是建议删除量，证据快照或许可证文件可能必须保留。', '',
            '```sql', "SELECT path, program, log_status FROM files WHERE program = 'ORCA';",
            "SELECT path, bytes FROM files WHERE git_state = 'ignored_local' ORDER BY bytes DESC;",
            'SELECT * FROM exact_duplicates ORDER BY bytes * (copies - 1) DESC;', '```', '',
            '## 分层导航', '',
            '| 位置 | 内容 |', '| --- | --- |',
            '| data/raw、external、external_raw、restricted | 原始来源、实验数据载体与缓存；部分材料仅本地保留 |',
            '| data/interim | xTB、早期DFT等计算中间产物 |',
            '| data/processed、data根目录版本表 | 标准化观测、计算特征及建模表 |',
            '| outputs/b700、b740、b750 | ORCA生产、扩展与补算 |',
            '| outputs/b760–b779 | 离子体系、几何/频率验收、修正迁移及v7.7交付 |',
            '| probes、models、.w18domain | 探针结果、训练模型和早期分域重跑数据 |',
            '| scripts、src、tests、docs、reports、paper | 生成代码、测试、方案和结论证据 |', '',
            '## 当前v7.7入口（以原件记录时间为准）', '',
            '- [目标状态](../../docs/plan_b_v7/V77_GOAL_STATUS.json)',
            '- [当前验收报告](../b779_multiscale_evaluation/final/COMPLETION_REPORT.md)',
            '- [四盐部分特征包](../b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json)',
            '- [A5独立几何指标](../b773_corrected_transfer/a5_geometry_20261207/geometry.json)',
            '- [原扭转失败批次](../b772_multiconformer_orca/torsion_diversity_20261207_recovery_1235/report.json)',
            '- [独立重试提交回执](../b772_multiconformer_orca/torsion_diversity_20261207_retry1_submission.json)', '',
            '准入与排除以这些原始记录为准，本盘点不修改其科学判定。', '',
            '## 工作包体量', '', '| 工作包/目录 | 文件数 | 大小（MB，十进制） |', '| --- | ---: | ---: |']
    for name, item in sorted(summary['collections'].items(), key=lambda kv: -kv[1]['bytes']):
        text.append(f"| {name} | {item['files']:,} | {item['bytes'] / 1e6:.3f} |")
    text += ['', '## 复现', '', '在仓库根目录用项目Python 3.12运行（新目录，不覆盖已有快照）：', '',
             '```powershell', '.venv/Scripts/python.exe scripts/build_repository_data_catalog.py --output outputs/repository_data_catalog_新日期',
             '```', '', f"读取错误：{len(summary['errors'])}；跳过链接/目录联接：{len(summary['skipped_links_or_junctions'])}。", '']
    (output / 'README.md').write_text('\n'.join(text), encoding='utf8', newline='\n')


def build(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any((output / n).exists() for n in ('files.sqlite', 'files.jsonl', 'summary.json')):
        raise ValueError('Use a new output directory; inventories are immutable snapshots')
    paths, skipped, discovery_errors = discover(root, output)
    tracked, ignored = git_paths(root, paths)
    errors, rows = list(discovery_errors), []

    def read(path):
        try:
            return inventory_file(root, path, tracked, ignored)
        except (OSError, ValueError) as error:
            return {'error': str(error), 'path': path.relative_to(root).as_posix()}

    with ThreadPoolExecutor(max_workers=4) as pool:
        for i, row in enumerate(pool.map(read, paths), 1):
            (errors if 'error' in row else rows).append(row)
            if i % 10000 == 0:
                print(f'Hashed {i}/{len(paths)} files', flush=True)
    return write_catalog(root, output, rows, skipped, errors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML"))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = build(args.root, args.output)
    print(json.dumps({k: result[k] for k in ('file_count', 'total_bytes', 'complete', 'errors')}))
    raise SystemExit(0 if result['complete'] else 1)
