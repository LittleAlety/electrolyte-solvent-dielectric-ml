"""Resolve external assets from configuration, independent of folder spelling."""
import json
import os
from pathlib import Path

def workspace(config=None):
    if os.environ.get('UER_WORKSPACE_ROOT'):
        return Path(os.environ['UER_WORKSPACE_ROOT']).expanduser().resolve()
    config_path = Path(config) if config else Path(__file__).resolve().parents[2] / 'configs/workspace.json'
    values = json.loads(config_path.read_text(encoding='utf-8'))
    return (config_path.parent / values['workspace_root']).resolve()

def asset_path(kind, config=None):
    config_path = Path(config) if config else Path(__file__).resolve().parents[2] / 'configs/workspace.json'
    values = json.loads(config_path.read_text(encoding='utf-8'))
    return workspace(config_path) / values['assets'][kind]

def legacy_project_root(project, config=None):
    override = os.environ.get('UER_LEGACY_ROOT_' + project)
    if override:
        return Path(override).expanduser().resolve()
    config_path = Path(config) if config else Path(__file__).resolve().parents[2] / 'configs/workspace.json'
    values = json.loads(config_path.read_text(encoding='utf-8'))
    return workspace(config_path) / values['legacy_projects'][project]

