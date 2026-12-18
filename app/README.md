# Interactive results viewer

[Study overview](../README.md) · [Data audit](AUDIT.md) · [Pipeline order](../docs/README.md)

The React viewer presents eight steps from protein structures to a two-track research shortlist. Each step opens with a question, three numbered substeps and a conclusion. Choose **See the evidence** to explore the measurements behind a substep. **Step guide** returns to the explanation. The URL follows the selection, so you can share a [protein view](https://awos99.github.io/idh1-r132c/#receptors/structure), [review of duration in children](https://awos99.github.io/idh1-r132c/#safety/duration) or [candidate comparison](https://awos99.github.io/idh1-r132c/#report/summary) directly.

The overview explains why the study asks about children under 12. The two candidate tracks separate drugs selected for their paediatric evidence from those selected independently of that evidence. Each stage has a **Data sources** menu for its underlying JSON. The protein, crystal and redocking views also use local PDB or SDF files.

## Start with a matching export

[Open the live viewer](https://awos99.github.io/idh1-r132c/) in a browser without installing anything.

A fresh checkout of `main` omits `app/public/data/`. To restore the published snapshot in a clean checkout, run these commands from the repository root. The directory check prevents overwriting locally generated results.

```sh
git fetch origin gh-pages
test ! -e app/public/data && git archive FETCH_HEAD data | tar -x -C app/public
```

Use a matching version of the source and exports. The website commit message records the source commit.

To explore the study without those files, use the [CSV catalogue](../results/tables/README.md) and [read-only result check](../tools/check_results.py). For the viewer, restore the complete export tree for the same study run, or generate it from the underlying pipeline artefacts. Copying the CSVs into the public directory will not populate the viewer.

From the repository root, with [uv, Node.js and npm](../env/README.md) installed and the export tree present, run

```sh
cd app
npm ci
npm run verify
npm run dev -- --host 127.0.0.1
```

Open the local address printed by Vite, normally `http://127.0.0.1:5173/`. Keep the server running while changing steps. For a production check, run `npm run build` and then `npm run preview -- --host 127.0.0.1` from `app/`. The build verifies the exports before writing `dist/`. Verification uses only the Python standard library. The [replication guide](../docs/reproduce.md) covers the full analysis and independent checks. Relative URLs and hash navigation keep all assets inside the project directory on GitHub Pages. See [website releases](../docs/release.md).

## Where the files come from

| Directory under `public/data/` | Producer | Contents |
| --- | --- | --- |
| Root | Stage exporters and [shared facts](../pipeline/03_validation/10_facts.py) | `manifest.json` for readiness and `facts.json` for shared measurements |
| `receptors/` | [01, step 05](../pipeline/01_receptors/05_export_app.py) | Metadata, binding regions, ligand markers and three PDBs |
| `library/` | [02, steps 04 and 06](../pipeline/02_library/README.md) | Index, summary, SDFs and crystal overlays |
| `validation/` | [03, steps 05, 08, 12 and 13](../pipeline/03_validation/README.md) | Poses, region evidence, scoring and pilot cost data |
| `screen/` | [04, steps 05–09, 11 and 22](../pipeline/04_screening/README.md) | Ranks, poses, filters, sensitivity and MD series |
| `safety/` | [05, step 08](../pipeline/05_safety/08_export_app.py) | Statements, classifications and studies |
| `report/` | [06, step 02](../pipeline/06_report/02_hypothesis_set.py) | Three-axis report and clinical dossiers |
| Across directories | [06, step 04](../pipeline/06_report/04_export_phase1_app.py) | Benchmark, wild-type, age, EMA, steered Boltz-2 and limitation exports |

The [guide](src/guide.js) uses the same study exports as the charts. The [protein preview](src/components/ProteinTrace.jsx) draws the primary structure from the deposited coordinates. The [candidate notes](../results/tables/report_table43_limitations.csv) supply both the technical caveats and the plain-language explanations in `report/candidate_context.json`. Regenerate them with `uv run python pipeline/06_report/04_export_phase1_app.py` from the repository root after changing the CSV.

The [study loader](src/study.js) reads shared results at start-up. [Navigation](src/stages.js) defines eight sections from six pipeline stages. [Stage components](src/stages) load detailed files on demand. The verifier checks the joins and key assets, including both protein chains and ligand markers.

## Troubleshooting

| Symptom | Check |
| --- | --- |
| Study data unavailable | Confirm that the reported file exists under `app/public/data/`. Restore all exports from one run. |
| Empty structure or missing molecules | Confirm the server is reachable, check `receptors/receptors.json` and the corresponding lowercase PDB under `receptors/structures/`, then use Retry. Check WebGL support if the metadata loads. |
| A build stops during verification | Compare the named CSV with its producer above and regenerate the affected stage. The [supplementary exporter](../pipeline/06_report/04_export_phase1_app.py) alone cannot rebuild the base assets. |
| A direct link works locally but data requests fail on a subpath | Keep the trailing slash on the project URL. Confirm that `data/` and `assets/` are siblings of `index.html`. |
