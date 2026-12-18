# Contributing to the study

## Report a discrepancy

Identify the commit, the table or viewer step, and the expected and observed result. Include the parent ChEMBL ID or PDB entry where possible. If two ranks differ, check the [table keys](results/tables/README.md) first. For a viewer problem, include the browser version, viewport, step URL and export date. Omit local account names, credentials and patient information. Use [private reporting](SECURITY.md) for sensitive material.

## Check a change

1. Read the relevant [stage guide](docs/README.md) and [input provenance](data/README.md). Work in a separate copy for computations that overwrite outputs. Keep raw inputs immutable.
2. Run `uv run --no-project --python 3.13.13 tools/check_results.py` from the repository root. This checks the recorded thesis snapshot. Explain any expected differences for new experiments separately.
3. For viewer changes, follow [the viewer guide](app/README.md) with matching exports. Run `npm run build` in `app/`. Inspect affected steps on desktop and a narrow screen, including missing-data states.
4. Describe the affected cohorts, commands, results and any checks you could not run. Include the source of each new measurement. Keep clinical interpretation separate from computational findings.

Use uv for Python dependencies. Keep generated assets, downloaded datasets, local credentials and remote machine details out of commits. Preserve dated run evidence. Move superseded standalone guides or runs to the nearest `old/` folder and update the [archive index](docs/old/README.md). Keep comparison inputs in place while active scripts read them.

The original software is distributed under the [MIT licence](LICENSE). Please discuss proposed code or third-party data contributions with the maintainer before submitting them.
