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
- None of the 643 files listed in `MANIFEST.sha256` is in git on `main`: a fresh checkout reports `verify: 0 ok, 0 bad, 643 missing`. Decks, job scripts and scripts that read gold outputs or the large BP1/BP5 meshes need the zips restored first (`fetch_large_data.py`, above).

## Not on Zenodo

Other modelers' SCEC reference outputs (`*/benchmark_data/scec_*`, DRDG3D, SeisSol, BP1/BP2 `*-res.txt` of other groups) are not ours to republish, so they are neither on Zenodo nor in git on `main`. [`REFERENCE_DATA.md`](REFERENCE_DATA.md) lists each folder, code and file names; download the files from the SCEC Code Verification site (https://strike.scec.org/cvws/) or the SEAS benchmark site (https://strike.scec.org/cvws/seas/) into the folder named there before running a comparison script.

One exception: zip `seas-gold-tpv6-tpv7-tpv12-tpv15` also holds 13 SeisSol TPV15 reference files (`tpv15/gold/*/reference_seissol_gap/`, CVWS user pelties), because they sit inside our gold folder.

## Adding new large files

1. Put the files in a new Zenodo version as a new zip with repo-relative paths.
2. Add their lines to `MANIFEST.sha256`, add the zip to `zenodo.json`, and add a "raw data" line to the gold README.
3. Commit after review.
