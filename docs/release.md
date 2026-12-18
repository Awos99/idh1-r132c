# Website releases

[Live website](https://awos99.github.io/tfm-idh1-r132c/) · [Viewer setup](../app/README.md) · [Data sources](../data/README.md)

The source and result tables live on `main`. GitHub Pages serves the root of `gh-pages`. That branch has a separate history and contains only the compiled viewer, public notices, reviewed data snapshot and an empty `.nojekyll` file. Changes on `main` do not automatically update the website.

## Prepare a snapshot

1. Run `uv run --no-project --python 3.13.13 tools/check_results.py` at the project root. Compare the output with the [table catalogue](../results/tables/README.md).
2. Follow the [viewer guide](../app/README.md) to restore or regenerate matching exports. Check the [acknowledgements](../app/public/sources.html), [software notices](../app/public/notices.txt) and source-specific redistribution terms. Review every added file for credentials, personal information and local paths. Never publish raw downloads or private job settings.
3. From `app/` run `npm ci` and `npm run build`. The build verifies the stage exports. Serve the resulting `dist/` at the project path and check data links, molecular structures and all eight sections.
4. Commit the reviewed source changes on `main`. Record that revision in the website commit message so that readers can match the viewer to the analysis.

## Publish the reviewed build

Use a separate checkout of `gh-pages`. Replace the website contents with the contents of `app/dist/`, preserving the checkout’s Git metadata and `.nojekyll`. Check the staged changes, including removals and any unexpected files. Push the release commit to `gh-pages` and monitor the Pages deployment.

Verify the [overview](https://awos99.github.io/tfm-idh1-r132c/), [receptor deep link](https://awos99.github.io/tfm-idh1-r132c/#receptors) and [final candidates](https://awos99.github.io/tfm-idh1-r132c/#report) on the public site. To roll back a faulty release, revert the release commit on `gh-pages` and verify the replacement deployment.

Publication includes all reachable history on both branches. Review [archived material](old/README.md) as well as current files. Vite copies the [MIT licence](../LICENSE) to `LICENSE.txt` in the published site. Check that the two files match. The thesis PDF is maintained separately.
