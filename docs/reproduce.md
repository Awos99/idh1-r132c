# Reproduce the IDH1 R132C study

[Study overview](../README.md) · [Data sources](../data/README.md) · [Run records](../logs/README.md) · [Results dictionary](../results/tables/README.md)

Choose the level of reproduction you need. Commands use a POSIX shell in the repository root unless a step changes directories.

| Goal | Required material | What you can check |
| --- | --- | --- |
| [Verify the published results](#1-check-the-published-results) | Git, [uv](https://docs.astral.sh/uv/) and the source branch | Cohort membership, ranks and final candidates |
| [Rebuild the website](#2-rebuild-the-website) | Both branches, tar, Node.js and npm | All eight stages with the original viewer exports |
| [Regenerate the results figures](#3-regenerate-the-results-figures) | Tables, PyYAML and optionally LaTeX | Five Chapter 4 figure sources and PDFs |
| [Repeat the computations](#4-prepare-an-independent-run) | Source snapshots, analysis environment, external jobs and manual assessments | New results to compare with the thesis |

The first three routes use published files. The full computational route requires additional inputs. The repository excludes the original database downloads, full pose collections, prediction files, model weights and simulation trajectories. Live database queries, different software builds and stochastic calculations can change results. The [limitations](../KNOWN_GAPS.md) explain what a fresh run can establish.

## 1. Check the published results

Use a normal clone with history. A ZIP download of `main` omits the website branch and the earlier experimental cohorts.

```sh
git clone https://github.com/Awos99/tfm-idh1-r132c.git
cd tfm-idh1-r132c
git rev-parse HEAD origin/gh-pages
git log -1 --format=%s origin/gh-pages
uv run --no-project --python 3.13.13 tools/check_results.py
```

Record the two commit IDs with your analysis. The website commit subject identifies the source revision used to build it. To reproduce a previous website, select its `gh-pages` commit in the archive command below and use the matching source revision in a separate clean checkout.

The [checker](../tools/check_results.py) uses only standard-library Python. uv may download the interpreter on first use. A successful check prints the two candidate lists and exits with status 0.

| Checkpoint | Thesis snapshot |
| --- | --- |
| Library and screen | 2,114 parents, 5,381 forms, 15,190 runs, 2,066 docked parents |
| Site selection | 369 ranked, 100 shortlisted, 13 flagged |
| Evidence and dynamics | 20 under-12 reviews, 22 trajectories, 15 stable including two controls |
| Stable hypotheses | Two in Track A and eleven in Track B |

To reconstruct Table 4.3 independently, open [the MD summary](../results/tables/phase2_md_summary.csv), retain `stability_tier = stable`, exclude `cohort = approved_control` and group by cohort. Map `secondary_paediatric_sub12` to A and `primary_blind_go2` to B. Join [the report](../results/tables/report_three_axes.csv) and [the caveats](../results/tables/report_table43_limitations.csv) by `parent_chembl_id`. The two Track A records should be amlodipine and valacyclovir.

## 2. Rebuild the website

Run in a fresh checkout. Stop if `app/public/data` already exists. Mixing two exports can produce a plausible-looking but inconsistent viewer.

```sh
test ! -e app/public/data && git archive origin/gh-pages data | tar -xf - -C app/public
uv run --no-project --python 3.13.13 pipeline/06_report/06_check_viewer.py
cd app
npm ci
npm run build
cmp ../LICENSE dist/LICENSE.txt
npm run preview -- --host 127.0.0.1
```

Open the address printed by Vite. Check the eight sections, including `#receptors` for protein structures and `#report` for both tracks. Follow the footer links to the MIT licence and data sources. Stop the server with Ctrl+C and run `cd ..` to return to the root. The [viewer guide](../app/README.md) maps each export to its producer. The [release guide](release.md) covers publication.

The build runs the viewer check again. It compares exported records with the CSVs, including structure metadata, evidence counts and 2,200 MD time points. No GPU, API credentials or scientific Python packages are needed for this route.

## 3. Regenerate the results figures

Use an isolated parent directory. The [figure generator](../pipeline/06_report/05_generate_thesis_figures.py) writes to a sibling `00 - TFM` directory and can overwrite existing figure sources. The following commands place both the code and outputs in a new temporary directory.

```sh
figure_root=$(mktemp -d)
mkdir "$figure_root/study"
git archive HEAD | tar -xf - -C "$figure_root/study"
uv run --no-project --python 3.13.13 --with pyyaml==6.0.4 "$figure_root/study/pipeline/06_report/05_generate_thesis_figures.py"
printf '%s\n' "$figure_root/00 - TFM/figures/src"
```

With `pdflatex` and TikZ installed, compile the five standalone sources in the same shell.

```sh
(
  cd "$figure_root/00 - TFM/figures/src" || exit 1
  for source in fig4_*.tex; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=.. "$source" || exit 1
  done
)
```

The PDFs are in `figures/`. The thesis text, university template and borrowed figures are maintained separately. This procedure reproduces the five results figures only.

## 4. Prepare an independent run

Use another clone for analysis. Keep the published checkout for comparison. Scripts can reuse existing poses, overwrite tables and append logs. In the new clone, move the published tables aside before generating replacements. Keep the manually curated Table 4.3 file in reserve until the final review.

```sh
git clone https://github.com/Awos99/tfm-idh1-r132c.git tfm-rerun
cd tfm-rerun
mv results/tables results/reference
mkdir results/tables
uv sync --frozen
uv run --frozen python -c "import rdkit, scipy, yaml, openmm"
```

Define these shortcuts once in that shell. Each accepts the script name followed by any flags. For example, `receptor 02_ligands` runs `uv run --frozen python pipeline/01_receptors/02_ligands.py`. Stop at any error before moving to the next command.

```sh
study_step() {
  file="pipeline/$1/$2.py"
  shift 2
  case "$file" in
    */11_mmgbsa.py|*/18b_relax_boltz_steered.py|*/22_analyze_md_production.py)
      uv run --frozen --with openmmforcefields==0.15.1 python "$file" "$@" ;;
    *) uv run --frozen python "$file" "$@" ;;
  esac
}
receptor() { study_step 01_receptors "$@"; }
library_step() { study_step 02_library "$@"; }
validate_step() { study_step 03_validation "$@"; }
screen_step() { study_step 04_screening "$@"; }
safety_step() { study_step 05_safety "$@"; }
report_step() { study_step 06_report "$@"; }
```

Consult [environment requirements](../env/README.md), [configuration](../config/README.md) and [external compute instructions](compute.md) before launching jobs. Record the commit, input hashes, configuration, executable versions, device, seeds and timings. The Python lock excludes the external docking binary, model weights, compute environments and `openmmforcefields`. The shortcuts request `openmmforcefields==0.15.1` for the three local scripts that import it. Provide it separately on the simulation host. Verify the import and force-field resources before running. The external GPU jobs can incur substantial costs.

### Structures and library

Restore the three original PDB files from the website branch. Supply the corresponding mmCIF snapshots from the original archive or retrieve them from RCSB in this fresh analysis copy. The following substitutes for the missing historical fetch script. Compare all six files against the [PDB manifest](../data/raw/pdb/PROVENANCE.md) before proceeding.

```sh
for entry in 6io0 6u4j 8t7o; do
  if test ! -e "data/raw/pdb/$entry.pdb"; then
    git show "origin/gh-pages:data/receptors/structures/$entry.pdb" > "data/raw/pdb/$entry.pdb" || break
  fi
  code=$(printf '%s' "$entry" | tr '[:lower:]' '[:upper:]')
  if test ! -e "data/raw/pdb/$entry.cif"; then
    curl -fsS "https://files.rcsb.org/download/$code.cif" -o "data/raw/pdb/$entry.cif" || break
  fi
done
uv run --no-project --python 3.13.13 - <<'PY'
from pathlib import Path
import hashlib, re
folder = Path("data/raw/pdb")
records = re.findall(r"SHA-256 `([^`]+)`: `([0-9a-f]{64})`", (folder / "PROVENANCE.md").read_text())
assert len(records) == 6
for name, digest in records:
    if hashlib.sha256((folder / name).read_bytes()).hexdigest() != digest:
        raise SystemExit(f"Different PDB revision: {name}")
print("All six structure files match")
PY
```

If a digest differs, use the matching archived revision for exact comparisons. Record newer input revisions as a separate experiment. For ChEMBL, restore the original [release 37 extract](../data/raw/chembl/PROVENANCE.md) under `data/raw/chembl/`. Without it, `01_fetch` queries the live service. Avoid `--force` on existing snapshots.

```sh
receptor 02_ligands
receptor 03_superpose
receptor 04_selftest_boxes
receptor 06_regions
receptor 05_export_app
library_step 01_fetch
library_step 02_standardise
library_step 03_conformers
library_step 05_reference_charge
library_step 04_export_app
library_step 06_crystal_check
```

Expect [12 regions](../pipeline/01_receptors/README.md) and [5,381 3D forms](../pipeline/02_library/README.md). Crystal checks and redocking retrieve missing RCSB chemical component templates in `data/raw/ccd/`. Compare the [recorded template checksums](../data/raw/ccd/PROVENANCE.md).

### Validation and region selection

Follow the [validation map](../pipeline/03_validation/README.md). With gnina available, run the following baseline and variants separately. Preserve pose filenames and timing files.

```sh
validate_step 01_prepare_receptors
validate_step 02_selftest_frames
validate_step 03_redock
validate_step 03_redock --cnn none
validate_step 03_redock --region M
validate_step 03_redock --only 8t7o --exhaustiveness 64
validate_step 14_crossdock
```

For remote execution, add `--dry-run` to one docking command, run `validate_step 04_stage_for_colab`, follow the printed transfer instructions and run [colab_dock.ipynb](../notebooks/colab_dock.ipynb). Return its results, run `validate_step 04_stage_for_colab --collect`, then repeat the same docking command without `--dry-run` to analyse the poses. Finish each batch before generating the next `jobs.json`.

```sh
validate_step 03_redock --cnn none --dry-run
validate_step 06_split_check --append
validate_step 07_region_comparison --prepare
validate_step 04_stage_for_colab
```

Run the validation notebook for these additional jobs. Return results and timings before continuing.

```sh
validate_step 04_stage_for_colab --collect
validate_step 06_split_check --compare
validate_step 07_region_comparison --compare
validate_step 08_region_evidence
validate_step 09_posebusters
validate_step 05_export_app
validate_step 10_facts
validate_step 11_mmgbsa
validate_step 12_scoring_compare
validate_step 13_future_methods
```

Check four recovered copies out of five and merged-region agreement for three of 20 compounds. Step 13 describes the earlier cost pilot. Later Boltz-2 and MD experiments have separate outputs.

### Screen and benchmark

```sh
screen_step 01_plan --rate-seconds 29.7 --shard-hours 8
screen_step 02_stage_shard --all
```

The recorded planning rate fixes the partitioning. Transfer the contents of `data/interim/colab_upload_screen/shard_all/` and [run_shard.py](../pipeline/04_screening/run_shard.py) to the same working directory on a compute host with gnina. Run `python3 run_shard.py --jobs data/interim/docking/screen/jobs.json --workers 8` there, adapting worker count to the host. Return the `data/interim/docking/screen/poses/` tree intact and place `timings.jsonl` in `data/interim/docking/screen/`. Alternatively stage one numbered shard at a time with `screen_step 02_stage_shard 0` and [colab_screen.ipynb](../notebooks/colab_screen.ipynb), collecting each downloaded archive with `screen_step 03_collect --archive path/to/shard_00.tar.gz`.

```sh
screen_step 03_collect
screen_step 04_scores
screen_step 05_size_bias
validate_step 15_fetch_chembl_actives
validate_step 17_build_enrichment_set
```

Check `screen_progress.csv` for 15,190 completed runs before scoring. The enrichment, seed and wild-type jobs each use a folder under `data/interim/docking/` named `enrichment`, `seed_variance` or `wt_counterdock`. For each, transfer its `stage/` contents, run `python3 run_shard.py --jobs jobs.json --workers 8` in the transferred directory and return `poses/` to the local job folder beside `stage/`. Collect enrichment first with `validate_step 18_collect_enrichment`. Verify 50 actives, 496 library decoys and 75 measured inactives.

### Recover earlier comparisons before the final ranking

The unsteered experiment and the three-seed test used two earlier shortlists. Using today's site ranks would substitute different drugs. These steps assume the fresh analysis copy created above. Save each comparison in its own directory if you intend to recompute it more than once.

1. For the unsteered run, restore the historical input pool with `git show 9168003:results/tables/screen_site_rule.csv > results/tables/screen_site_rule.csv`. Run `screen_step 10_boltz_inputs --top 100` once. Compare the submitted parents with `results/reference/boltz_inputs.csv`, including enasidenib. The script protects existing submissions.
2. Transfer the YAML input directory to the separate [Boltz-2 environment](../config/boltz2.yaml). The archived invocation was `boltz predict inputs --out_dir out_all --no_kernels`. Copy the per-compound prediction directories inside `out_all/boltz_results_inputs/predictions/` to `data/interim/boltz/predictions/`. Wait for the next step before analysing these predictions. The historical run returned 100 predictions for 101 submissions. If reusing those results instead, copy `boltz_inputs.csv` and `boltz_results.csv` from `results/reference/` to `results/tables/` and record the reuse.
3. Restore the later pre-consensus pool with `git show 11aff96:results/tables/screen_site_rule.csv > results/tables/screen_site_rule.csv`. If you have returned predictions, run `screen_step 11_boltz_results` now. This revision reproduces all 100 historical docking ranks in the prediction table. For the seed test run `validate_step 16_stage_seed_variance`. Run the 450 jobs using the transfer procedure above. Run `validate_step 19_collect_seed_variance`. Compare all 50 IDs and ranks with `validation_seed_variance.csv` in the reference directory.
4. While this earlier site table is active, run `screen_step 15_consensus_rerank` for the historical comparison. Its optional evidence columns depend on which earlier analyses were available. Keep the published comparison for an exact historical display.

### Final screen and sensitivity analysis

These commands replace the temporary site table with the final consensus ranking. The tagged pass leaves the main ranking intact.

```sh
screen_step 05b_add_consensus_score
screen_step 06_rank
screen_step 07_plausible --depth 400
screen_step 08_site_rule
screen_step 06_rank --predominant-only --tag _predominant
screen_step 07_plausible --predominant-only --tag _predominant
screen_step 08_site_rule --tag _predominant
screen_step 09_protonation_sensitivity
screen_step 13_stage_wt_counterdock
```

Run the wild-type jobs and return their poses. Defer collection until the safety axis is ready. Verify 399 plausible parents and 369 retained site ranks. Compare `site_rank` 1–100 by parent ID with the [reference shortlist](../results/tables/screen_site_rule.csv). Keep the 13 proximity flags visible. Keep the earlier Boltz-2 results fixed. Ten of the 100 scored parents are absent from the final site table, so rerunning the historical collector here would fail. Join by parent ID to recover the 55 scored members of the final top 100.

### Paediatric evidence and report

Restore the [source snapshots](../data/README.md) for all selected parents if available. The fetch steps may contact openFDA, ChEMBL, ClinicalTrials.gov and EMA for uncached records. Preserve retrieval dates and note any refreshed evidence. Review the manual classifications in [report.yaml](../config/report.yaml) against the retrieved labels and the new cohort before generating the report.

```sh
safety_step 01_candidates
safety_step 02_fetch_labels
safety_step 03_label_status
safety_step 04_fetch_names
safety_step 05_fetch_trials
safety_step 06_trial_exposure
safety_step 07_safety_axis
safety_step 09_g14_age_audit
safety_step 08_export_app
screen_step 14_collect_wt_counterdock
report_step 01_tissue_properties
report_step 02_hypothesis_set
safety_step 10_fetch_ema_status
screen_step 12_orthogonal_signals
screen_step 16_select_phase2_cohort
```

Check [the evidence counts](../pipeline/05_safety/README.md), 100 rows in `report_three_axes.csv` and 22 parents in `phase2_cohort.csv`. Compare their IDs and roles before starting simulations. The cohort contains three approved controls, fifteen oral candidates and four Tier 1 candidates.

### Steered predictions and molecular dynamics

Use the [screening guide](../pipeline/04_screening/README.md) and [compute notes](compute.md). Each staging script writes a bundle under `data/interim/`. Inspect the generated launchers before running them on the compute host. Adapt their working directories, environment paths and device allocation to that host.

| Local command | Remote launcher and returned files |
| --- | --- |
| `screen_step 17_stage_boltz_steered` | Run `run_steered.sh` and restore predictions under `boltz_steered/predictions/`. |
| `screen_step 17b_stage_boltz_steered_8t7o` | Run `run_steered_8t7o.sh` and restore predictions under `boltz_steered_8t7o/predictions/`. |
| `screen_step 20_stage_md_calibration` | Use `run_cal.sh` in the calibration bundle. Check the log, parameterisation and throughput before production. |
| `screen_step 21_stage_md_production` | Run `launch_md.sh` from the extracted production bundle. Restore `md_production/out/<parent ID>/` for all 22 complexes, including `done.json`, `traj_solute.dcd`, `solute_top.pdb` and `prod_log.csv`. Preserve logs, system and state files. |

With both prediction sets available, run `screen_step 18_analyze_boltz_steered` and then `screen_step 18b_relax_boltz_steered`. Expect 23 rows including the extra control. After MD collection, run `screen_step 22_analyze_md_production`. The study analysed 10–25 ns of each 25 ns trajectory. Check the classifications against [md.yaml](../config/md.yaml).

### Final exports and reconciliation

Reconstruct the stable cohort as in section 1. Review the manually transcribed Table 4.3 caveats. Only reuse the published file when the IDs, evidence and interpretation still match. For a changed study, prepare and review a new table with the same columns.

```sh
test -e results/tables/report_table43_limitations.csv || cp results/reference/report_table43_limitations.csv results/tables/
validate_step 10_facts
report_step 04_export_phase1_app
report_step 06_check_viewer
uv run --no-project --python 3.13.13 tools/check_results.py
git diff --stat -- results/tables
```

Run the website build from section 2 using the newly generated exports. Skip the archive extraction. The snapshot checks intentionally enforce the thesis counts. For a new experiment, investigate differences in the first affected table, record the input or method change and preserve the original comparison. The [table dictionary](../results/tables/README.md) explains the joins and units.
