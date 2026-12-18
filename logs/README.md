# Run records

The [run logger](../src/tfm/run.py) appends records to `YYYY-MM-DD_stage.log` in UTC. Several invocations may share one file. Read from the relevant script heading to its completion marker. Published logs use repository-relative paths in place of local home directories. Preserve failed attempts and configuration hashes when tracing a result.

| Evidence | Selected runs |
| --- | --- |
| Structures and molecule exports | [Regions](2026-11-28_01_receptors.log) · [Library](2026-11-28_02_library.log) |
| Validation | [Redocking](2026-11-28_03_validation.log) · [Cross-docking](2026-11-29_03_validation.log) · [Enrichment and seeds](2026-11-30_03_validation.log) |
| Screen | [Collection](2026-11-26_04_screening.log) · [Consensus and simulations](2026-12-01_04_screening.log) · [Wild type](2026-12-09_04_screening.log) |
| Paediatric evidence | [Final shortlist](2026-12-01_05_safety.log) |
| Report and viewer | [Report](2026-12-01_06_report.log) · [Figures](2026-12-07_06_report.log) · [Facts](2026-12-18_03_validation.log) · [Exports](2026-12-18_06_report.log) |

[Old runs](old/) contain earlier standalone iterations replaced by later runs. Files that also document an input or a comparison used in the final study remain here. When a historical record names an old path, search for the filename in both directories.
