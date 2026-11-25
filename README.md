# tfm-idh1-r132c

Computational pipeline for *In silico screening of approved drugs against the
IDH1 R132C mutant for the treatment of enchondromatosis, assessed by paediatric
safety evidence* (UOC/UB MSc in Bioinformatics and Biostatistics).

Work in progress. The methodology is specified in Chapter 3 of the memoria.

## The shape of the study

Two independent inputs converge: three crystal structures of the enzyme, and
the approved-drug library. From them, **twelve candidate search regions were
built and three are screened**, one sub-pocket per structure. That reduction
is a measured result rather than a choice, and it is what makes the screen
affordable: 16,143 site-region runs instead of 64,572.

The decision, its evidence and its accepted limitations are written in
[docs/decisions/2026-11-25-three-search-regions.md](docs/decisions/2026-11-25-three-search-regions.md).
The version the pipeline actually reads is `config/docking.yaml` under
`screen:`.

```
  the protein ──┐                    the drug library ──┐
                ▼                                       │
     12 candidate regions ──────────────────────────────┤
                                                        ▼
                               which regions do we need?
                                            │
                                            ▼
                                  THREE SEARCH REGIONS
                                            │
                                            ▼
                                does the method work?
                                            │
                                            ▼
                      screen → rank → safety → hypothesis set
```

The viewer in `app/` draws this as a clickable map; each step opens on its
inputs, its analysis and what it concluded.

## Running

Package management is [uv](https://docs.astral.sh/uv/).

```bash
uv sync                        # create .venv from the lock
uv run python pipeline/...     # run inside it
```
