# Study settings

[Pipeline order](../docs/README.md) · [Dated runs](../logs/README.md) · [Results](../results/tables/README.md)

| File | Purpose |
| --- | --- |
| [receptors.yaml](receptors.yaml) | Deposited structures, region construction and checks on the coordinates |
| [library.yaml](library.yaml) | Drug selection, form generation and 3D preparation |
| [docking.yaml](docking.yaml) | Receptor preparation and shared validation and screening settings |
| [mmgbsa.yaml](mmgbsa.yaml) | Pilot rescoring of redocked poses |
| [boltz2.yaml](boltz2.yaml) | Earlier unsteered experiment and its environment |
| [safety.yaml](safety.yaml) | Label and trial evidence assessment |
| [report.yaml](report.yaml) | Tissue properties and reviewed clinical annotations |
| [md.yaml](md.yaml) | Stability thresholds applied to the production trajectories |

To check a historical file hash, use the configuration from the matching run revision. The wording update after `4fc7f20` changed only YAML comments and preserved every parameter value. The [current viewer](../app/README.md) places the final report at step 08. Check the [stage 04 scripts](../pipeline/04_screening/README.md) for the later steered experiment and production simulation settings.

For a new experiment, record the configuration and code revision alongside the run. Even editing a comment changes the file hash. Keep the published cohort and manual annotations together when comparing results.
