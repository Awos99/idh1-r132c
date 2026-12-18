# Environments

[Workflow](../docs/README.md) · [Project dependencies](../pyproject.toml) · [Lockfile](../uv.lock) · [Compute jobs](../docs/compute.md)

## Read the result tables

```sh
uv run --no-project --python 3.13.13 tools/check_results.py
```

This is the smallest reproducibility check. It uses standard-library Python and the committed CSVs. It requires no API credentials or GPU.

## Prepare a local analysis copy

Run from the root with [uv](https://docs.astral.sh/uv/). The project pins [Python 3.13.13](../.python-version) and uses a uv-managed interpreter. Preserve both settings.

```sh
uv sync --frozen
uv run --frozen python -c "import numpy, rdkit, scipy, yaml; print(rdkit.__version__)"
```

The lock covers the project’s Python dependencies. Use `uv add` for deliberate dependency changes and review both project files. Use a separate copy for exploratory runs because scripts can overwrite tables and append dated logs. The [path definitions](../src/tfm/paths.py) resolve paths from the source tree.

| Component | Additional prerequisites |
| --- | --- |
| React viewer | Node.js and npm, the [npm lockfile](../app/package-lock.json), matching viewer data and a WebGL-capable browser. The local build was checked with Node 26.9.0 and npm 11.19.1. |
| Docking | The [runner](../src/tfm/gnina.py) looks for `GNINA`, then `gnina` on PATH and, where configured, Docker. Record the actual binary version or image digest. The image tag in the configuration is mutable. |
| Boltz-2 | Separate compute environment, model files and GPU capacity. The [Boltz-2 settings](../config/boltz2.yaml) describe the earlier run and its version constraints. |
| MD and MM-GBSA | The analysis scripts import `openmmforcefields`, which is absent from the checked-in lock. The local analysis environment reports version 0.15.1. Confirm this dependency and the force-field resources in the execution environment before staging. Production jobs also require a compatible GPU runtime. |
| Thesis figures | A sibling thesis workspace and a LaTeX installation with TikZ. Neither is required to inspect CSVs. |

Check the simulation dependency with `uv run --frozen python -c "from openmmforcefields.generators import SMIRNOFFTemplateGenerator"`. A missing import limits simulation work. The CSV check remains available.

The [shared modules](../src/tfm) separate path and run management (`paths`, `run`), coordinate parsing and geometry (`structure`, `boxes`, `frames`), docking and pose evaluation (`gnina`, `plausibility`, `siterule`) and regulatory text processing (`labels`).
