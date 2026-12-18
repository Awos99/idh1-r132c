# External computation

[Environment](../env/README.md) · [Validation](../pipeline/03_validation/README.md) · [Screening](../pipeline/04_screening/README.md)

Reading the tables and serving an existing viewer snapshot require no rented compute. Large docking, co-folding and dynamics jobs were executed separately. The scripts staging a job and those collecting its results perform different tasks.

## Handoffs

| Work | Package and execution | What to bring back |
| --- | --- | --- |
| Validation | [Stage for Colab](../pipeline/03_validation/04_stage_for_colab.py) and [validation notebook](../notebooks/colab_dock.ipynb) | Pose files, run settings and timing records for collection |
| Library screen | [Shard preparation](../pipeline/04_screening/02_stage_shard.py), [screen notebook](../notebooks/colab_screen.ipynb) or [standalone runner](../pipeline/04_screening/run_shard.py) | All shard outputs for [collection](../pipeline/04_screening/03_collect.py) |
| Repeatability, enrichment and wild type | Each staging script writes a dedicated job set for the runner | Keep separate output directories and retain the original identifiers |
| Boltz-2 | [Earlier environment](../config/boltz2.yaml) and [matched test](../pipeline/04_screening/README.md) | Prediction files, confidence and affinity data, and the original submitted cohort |
| MD | [Calibration](../pipeline/04_screening/20_stage_md_calibration.py) followed by [production staging](../pipeline/04_screening/21_stage_md_production.py) | Complex inputs, trajectories, logs and checkpoints under the expected per-parent layout |

## Checks before and after a job

1. Confirm costs, available storage, runtime versions and access to required model files. Keep credentials and machine-specific settings outside the repository.
2. Check input hashes and the staged job list. Use separate directories for different settings. The standalone runner can skip outputs that already exist.
3. Save the actual command, versions, device, seeds and exit status. Check returned file counts and parseability before collecting. A completed upload does not prove a complete scientific run.
4. Verify local copies before releasing remote storage. Confirm that billed resources have stopped. Keep returned files out of version control and retain the dated collection log.

The [November rental notes](old/vastai-gpu-runbook.md) document one provider-specific setup. Commands, prices and hardware there are historical. The final workflow uses the manifests and stage scripts above.
