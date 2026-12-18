"""Catalogue scope and lexical status must not silently claim scientific admission."""
import hashlib
import importlib.util
import json
import sqlite3
import subprocess
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location('catalog', __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
                                             / 'scripts/build_repository_data_catalog.py')
catalog = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(catalog)


def test_raw_bytes_ignored_data_and_duplicate_snapshots_are_preserved(tmp_path):
    subprocess.run(['git', 'init', '-q', str(tmp_path)], check=True)
    (tmp_path / '.gitignore').write_text('data/raw/\n')
    raw = tmp_path / 'data/raw/job.out'
    raw.parent.mkdir(parents=True)
    payload = b'O   R   C   A\r\nINPUT ERROR\r\nPOLAR\r\n'
    raw.write_bytes(payload)
    archived = tmp_path / 'outputs/archive/job.out'
    archived.parent.mkdir(parents=True)
    archived.write_bytes(payload)
    env = tmp_path / '.venv/ignored.py'
    env.parent.mkdir(); env.write_text('not research')
    intermediate = tmp_path / '.w18domain/seed_42.json'
    intermediate.parent.mkdir(); intermediate.write_text('{}')
    output = tmp_path / 'outputs/repository_data_catalog_test'
    summary = catalog.build(tmp_path, output)
    assert summary['complete'] and summary['file_count'] == 4
    assert raw.read_bytes() == archived.read_bytes() == payload
    rows = [json.loads(line) for line in (output / 'files.jsonl').read_text(encoding='utf8').splitlines()]
    record = next(r for r in rows if r['path'] == 'data/raw/job.out')
    assert record['git_state'] == 'ignored_local'
    assert record['sha256'] == hashlib.sha256(payload).hexdigest()
    assert record['log_status'] == '输入错误' and record['scientific_admission'] == 'NOT_INFERRED'
    assert next(r for r in rows if r['path'] == 'outputs/archive/job.out')['historical_path_hint']
    with sqlite3.connect(output / 'files.sqlite') as db:
        assert db.execute('SELECT COUNT(*) FROM files').fetchone()[0] == 4
        assert db.execute('SELECT copies FROM exact_duplicates').fetchall() == [(2,)]
    with pytest.raises(ValueError, match='immutable'):
        catalog.build(tmp_path, output)


def test_normal_termination_is_only_a_text_signal_and_partial_logs_are_unconfirmed():
    assert catalog.log_signals('O   R   C   A', 'ORCA TERMINATED NORMALLY')[:2] == ('ORCA', '正常结束标记')
    assert catalog.log_signals('O   R   C   A', 'SCF still running')[:2] == ('ORCA', '结束未确认')
    assert catalog.log_signals('O   R   C   A\nINPUT ERROR', 'ORCA TERMINATED NORMALLY')[1] == '输入错误'
    assert catalog.log_signals('xtb version 6.7.1', 'normal termination of xtb')[:2] == ('xTB', '正常结束标记')
    assert catalog.log_signals('xtb version 6.7.1', 'abnormal termination of xtb')[1] == '异常结束标记'
    assert catalog.log_signals('random log', 'done')[:2] == ('未识别', '未解析')


def test_directory_read_errors_are_reported_without_losing_readable_neighbors(tmp_path, monkeypatch):
    subprocess.run(['git', 'init', '-q', str(tmp_path)], check=True)
    research = tmp_path / 'research'
    research.mkdir()
    (research / 'hidden.out').write_text('data')
    (tmp_path / 'neighbor.xyz').write_text('readable')
    original = catalog.os.scandir

    def denied(path):
        if Path(path) == research:
            raise PermissionError(13, 'simulated unreadable research directory', str(path))
        return original(path)

    monkeypatch.setattr(catalog.os, 'scandir', denied)
    paths, _, errors = catalog.discover(tmp_path, tmp_path / 'output')
    assert [p.name for p in paths] == ['neighbor.xyz']
    assert len(errors) == 1 and errors[0]['path'] == 'research'
    summary = catalog.build(tmp_path, tmp_path / 'output')
    assert not summary['complete'] and summary['errors'] == errors
    assert summary['file_count'] == 1


def test_script_like_file_names_cannot_escape_embedded_catalog_data(tmp_path):
    source = tmp_path / 'source.txt'
    source.write_text('sample')
    row = catalog.inventory_file(tmp_path, source, set(), set())
    row['path'] = 'data/</script><script>alert(1)</script>.json'
    output = tmp_path / 'catalog'
    output.mkdir()
    catalog.write_catalog(tmp_path, output, [row], [], [])
    page = (output / 'index.html').read_text(encoding='utf8')
    assert 'data/</script>' not in page
    assert r'data/\u003c/script>' in page


def test_links_are_not_followed(tmp_path):
    root, outside = tmp_path / 'root', tmp_path / 'outside'
    root.mkdir();outside.mkdir();(outside / 'secret.out').write_text('outside')
    try:
        (root / 'link').symlink_to(outside, target_is_directory=True)
    except OSError:
        pytest.skip('Creating symlinks is unavailable')
    paths, skipped, errors = catalog.discover(root, root / 'catalog')
    assert not paths and skipped == ['link']
    assert not errors
