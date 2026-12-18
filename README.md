# Electrolyte Solvent Multiscale

Research code for electrolyte-solvent characterization, quantum-chemical workflows, property modeling, and uncertainty-aware screening. This repository brings the ML and HB projects into one Git history while retaining their existing Python interfaces.

## Packages and scope

| Package | Responsibilities |
| --- | --- |
| `electrolyte_ml` | Molecular standardization, ThermoML ingestion, xTB-derived features, numerical helpers, tabular data, and applicability checks. |
| `electrolyte_ranking` | xTB / ORCA inputs and output parsing, provenance, quality checks, ranking robustness, and uncertainty utilities. |
| `uer` | Configurable external-asset paths and explicit lazy adapters to the two research packages. |

The consolidation preserves scientific implementations. It does not establish new benchmark results or replace the validation required for individual research workflows.

## Installation

Use Python **3.12** for this unified project. From the repository root:

```shell
python -m venv .venv
# Activate .venv with your platform's activation command.
python -m pip install -e ".[dev,science]"
python -m unittest discover -s tests/unified
```

The `ml` extra retains the ML project's dependency requirements; install it when running those workflows. Original dependency definitions remain under `environments/ML` and `environments/HB`. ORCA, xTB, cluster access, and restricted datasets must be supplied separately where a workflow requires them. They are not downloaded by the base installation.

## Repository layout

```text
src/uer/                 Shared asset paths and adapters
src/electrolyte_ml/      ML research implementation
src/electrolyte_ranking/ HB research implementation
scripts/ML/             ML scripts, retaining their original script hierarchy
scripts/HB/             HB scripts, retaining their original script hierarchy
tests/                  Unified tests and the two historical test collections
configs/                Workspace configuration and project configuration
contracts/              Data admission and workflow contracts
registry/               External-asset references
environments/           Original environment definitions
docs/                   Validation notes and historical documentation
```

Local credentials, generated caches, database files, migration bundles, and large research assets are excluded from new commits.

## External workspace

The local research workspace is named `electrolyte-solvent-workspace`. Its first-level directories use English names:

```text
electrolyte-solvent-workspace/
  00_project_management/  01_literature/  02_literature_search/
  03_ai_logs/             04_research_topics/
  05_code/electrolyte-solvent-multiscale/   # this repository
  05_code/worktrees/                      # local historical worktrees
  06_data/               07_runs/        08_evidence/
  09_papers/             90_migration/   99_local/
```

`configs/workspace.json` describes asset directories and the two reconstructed legacy project roots. The default relative workspace path matches this layout. For a standalone clone or a different workspace location, set `UER_WORKSPACE_ROOT` to your external workspace root and edit the configuration if its layout differs.

```python
from uer.paths import asset_path
from uer.backends import load

data_root = asset_path("data")
orca = load("quantum.orca")
```

The `UER_LEGACY_ROOT_ML` and `UER_LEGACY_ROOT_HB` variables can override the legacy roots. `scripts/run_legacy.py` runs a Python script in a reconstructed legacy layout:

```shell
python scripts/run_legacy.py ML scripts/your_script.py --help
```

Historical worktrees and external research assets are local workspace resources; cloning this repository does not recreate them. Internal historical directory names and frozen archive members retain their original spelling.

## Validation and provenance

The default test target covers the unified path layer. Representative numerical, path, decision-state, ORCA-input, and xTB-parser checks are recorded in [validation notes](docs/validation.md). A full scientific or remote-compute rerun is outside the scope of this directory consolidation.

The `main` history includes both projects' preserved ancestry. Local migration bundles, archived refs (`refs/archive/ML/*`, `refs/archive/HB/*`), and reconstructed `legacy/*` worktrees provide additional recovery context; they are not all published by pushing `main`.

Historical byte hashes and source paths remain unchanged in `90_migration`. The relocation manifest maps their old root and first-level prefixes to the current workspace. Local data admission, literature licensing, and existing software notices continue to apply. This consolidation adds no new license grant.
