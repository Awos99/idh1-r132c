# Before making the repository public

This checklist covers the code repository. Publishing the thesis, a hosted viewer or a data bundle is a separate decision.

## Review what people will see

- Review the working tree and all published branches, tags and history for secrets and personal information. Dated logs contain local home paths. An earlier version of the GPU notes included rental connection details. Decide which identifiers may remain visible. Moving material to [old folders](old/README.md) preserves it in Git.
- Review [data provenance](../data/README.md), third-party notices and redistribution terms for each included table, excerpt and asset. Keep the software licence undecided until the author selects one. Check the [citation](../CITATION.cff) and repository description against the release.
- Check the private reporting route in [SECURITY.md]. Confirm where readers should send sensitive findings.

## Verify the release candidate

1. In a clean checkout, run `uv run --no-project --python 3.13.13 tools/check_results.py`. Compare the output with the [overview](../README.md) and [table catalogue](../results/tables/README.md).
2. For a viewer release, verify a matching export tree with `npm run build` in `app/`. Test the served build at its intended origin, including the three structures and direct links to all eight steps. The Git checkout alone omits these assets.
3. Check that the [reproducibility limits](../KNOWN_GAPS.md) still describe the distribution. If supplying an export bundle, provide its version, checksum, source acknowledgements and retrieval instructions.
4. Confirm the owner, visibility and commit to publish before changing access. Add a homepage only after a public site is available.
