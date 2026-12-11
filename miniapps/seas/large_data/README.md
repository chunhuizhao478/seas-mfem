# Large data kept on Zenodo

The raw outputs of the gold runs and the large meshes are not stored in git. They are on Zenodo, in one record, packed as zip files. Each zip entry has its repo-relative path (`miniapps/seas/...`), so unzipping at the repository root puts every file back exactly where it was.

- **Record:** see `zenodo.json` (record id and DOI). The concept DOI covers all versions; each version is frozen.
- **Source commit:** the files were taken byte for byte from commit `6893f5365d9c148c41b2b526465cf5f8bc852ea6` (branch `scec-benchmarks`) with `git archive`.
- **MANIFEST.sha256:** sha256 and repo path of every file in the zips (643 files).

## Restore

```bash
python3 miniapps/seas/large_data/fetch_large_data.py              # all zips
python3 miniapps/seas/large_data/fetch_large_data.py seas-meshes  # one zip
python3 miniapps/seas/large_data/fetch_large_data.py --verify     # check what is on disk
```

Downloads come only from `https://zenodo.org/`. A zip is checked against Zenodo's md5 (also when it is reused from the cache), and each file is checked against `MANIFEST.sha256` before it is moved into place, so a bad file is never left in the tree.

Every extracted file is checked against `MANIFEST.sha256`. Downloads are cached in `~/.cache/seas-mfem-large-data` (`--cache` to change). With zips already on disk, use `--from-dir DIR`.

## What is in which zip

| Zip | Content |
|---|---|
| `seas-gold-tpv31` | `tpv31/gold/*/results` station files |
| `seas-gold-tpv205` | `tpv205/gold/*/results` |
| `seas-gold-tpv102-tpv104` | `tpv102/gold`, `tpv104/gold` |
| `seas-gold-tpv22-tpv26-tpv27` | `tpv22/gold`, `tpv26/gold`, `tpv27/gold` |
| `seas-gold-tpv6-tpv7-tpv12-tpv15` | `tpv6`, `tpv7`, `tpv12`, `tpv15` gold |
| `seas-gold-bp5` | `bp5/benchmark_data/golden_*` raw outputs (not the 50-step regression goldens, which stay in git) |
| `seas-meshes` | the large `.msh` files of BP1, BP2, BP5 (incl. `bp5/mesh/reference/bp5_tandem_{250m,500m,exact}.msh`) |

## What stays in git

- Gold READMEs, MANIFESTs, run logs, job scripts, decks, comparison plots (PDF/PNG) and small summaries.
- The 50-step regression goldens (`bp5/benchmark_data/golden_*_50step`), used by the regression checks.
- Small meshes, the `.geo` files and mesh generators.
- Files that decks, job scripts or scripts in the repo read from the checkout also stay in git (203 of the 643; Zenodo holds copies too): the referenced BP1 and BP5 meshes, the BP5 goldens `golden_fd_vista_576r_p2_1000m`, `golden_parallel_400r_p1_1000m`, `golden_tandem_p1_1000m` and `golden_vista_144r_p1_1000m`, nine TPV104/TPV205 gold folders read by the profiling and rheology jobs, and the 13 SeisSol files in `tpv15/gold/*/reference_seissol_gap/`. So a fresh checkout reports `verify: 203 ok, 0 bad, 440 missing` until the zips are restored.

## Not on Zenodo

Other modelers' SCEC reference outputs (`*/benchmark_data/scec_*`, BP1/BP2 `*-res.txt`, DRDG3D) are not ours to republish, so they are not on Zenodo. They stay in git for now, because fetch scripts exist only for some problems (TPV7, TPV102 body, TPV34 on another branch).

One exception: zip `seas-gold-tpv6-tpv7-tpv12-tpv15` also holds 13 SeisSol TPV15 reference files (`tpv15/gold/*/reference_seissol_gap/`, CVWS user pelties), because they sit inside our gold folder. Their originals stay in git.

## Adding new large files

1. Put the files in a new Zenodo version as a new zip with repo-relative paths.
2. Add their lines to `MANIFEST.sha256`, add the zip to `zenodo.json`, and add a "raw data" line to the gold README.
3. Commit after review.
