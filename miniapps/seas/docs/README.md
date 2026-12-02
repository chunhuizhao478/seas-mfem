---
title: "SEAS docs: how they work"
updated: 2026-12-02
---

# SEAS docs: how they work

Theory and implementation notes for the SEAS miniapp, versioned with the code. A doc here describes the code of the commit it names, so the two can be checked against each other.

## Layout

```text
miniapps/seas/docs/
  README.md                      this file: rules, build, checks
  _templates/
    theory-part.md               copy to start the theory doc of a part
    implementation-part.md       copy to start the implementation doc of a part
    decision-entry.md            copy to add a decision
  features/<feature>/
    README.md                    workflow of the feature + table of its parts
    theory/<part>.md             the math of a part: derivations, assumptions, no code
    implementation/<part>.md     the code of a part: workflow, keys, functions, tests
    decisions.md                 the feature's decision log, append-only
    figures/                     PNGs + the make_figs.py that draws them
  tools/
    build_pdf.sh, md2body.lua    Markdown -> PDF in the project report style
    check_docs.py                doc/code link check (run by the owning thread before each commit request)
```

- One folder per feature (`ucerf-3d`, `fault-opening`, `cvmsi-wave`, …). Each part of a feature has two docs with the same file name: `theory/<part>.md` and `implementation/<part>.md`. They link to each other; the implementation doc cites theory equations as "theory T3.4".
- `miniapps/seas/document/` (older notes) stays as it is, as an archive.

## Writing rules

1. **Front matter** names `feature`, `branch`, `doc_revision`, `updated`. No commit sha: the doc describes the code of the commit it sits in.
2. **Theory doc:** what it explains → numbered sections T1, T2, … → references. Math only: no code links, no deck keys; where the code enforces an assumption, one sentence points to the implementation doc section.
3. **Implementation doc:** workflow → deck keys → functions → tests and results → open points → where it lives. **Each function:** what it does, inputs and outputs, pseudocode, one code link, and the theory equations it implements.
4. **Code links** are relative, one form:
   ``[`Symbol` · `file.hpp:LINE`](../../../solver/file.hpp#LLINE)``.
   On GitHub a relative link opens the file at the same commit as the doc, so doc and code are always read together. `Symbol` must be on line `LINE`, and the label must name the target file and line (checked). Every `file:line` reference in a doc is such a link.
5. **Theory:** define every symbol where it first appears, derive every step, number equations `(T3.2)` with `\tag{}`, repeat an earlier equation where it is used, a sketch per mechanism, final results boxed.
6. **Numbers** come with their source: job id, review folder, or test name. Estimates say "estimate" and their basis.
7. **No revision boxes.** A change is folded into the text; history is git's (`git log -p docs/...`).
8. Math is `$...$` and `$$...$$`, which GitHub renders on the page.

## When code changes

- **Theory doc:** written before the code for new physics or a new solver path, and reviewed with the plan. Afterwards it changes only when the math changes (a new term, a new or broken assumption), and each change goes through the independent review.
- **Implementation doc:** a commit that changes behaviour described in it updates it **in the same commit**: text, pseudocode, keys, results, and the line numbers of moved links. Because links are relative, the doc in that commit describes the code in that commit; `check_docs.py` checks it at that commit.
- A choice between alternatives gets a new entry in `decisions.md` (never edit an old entry; a changed decision is a new entry naming the one it replaces).
- **Results and open points:** updated in the commit that records a test or job result (for a cluster run, its gold or README commit).
- No separate "catch up the docs" pass later.

## Build a PDF

```bash
miniapps/seas/docs/tools/build_pdf.sh miniapps/seas/docs/features/ucerf-3d/implementation/qd-stage-solve.md out.pdf
```

- Code links in the PDF are pinned to the commit it is built from (`CODE_SHA`, default HEAD; the build refuses uncommitted changes unless `CODE_SHA` is set). The subtitle prints that commit.
- Needs pandoc and node. `REPORT_PDF` points at the report-pdf template folder (build.js, style.css; `npm install` once). `CHROME` points at a Chrome binary when not in the cloud container.
- PDFs are build products and are not committed (`.gitignore`).
- On a noexec mount (such as `/mnt/project-files`) run the tools as `bash build_pdf.sh` and `python3 check_docs.py`. When committing them, keep them executable: `git add --chmod=+x miniapps/seas/docs/tools/build_pdf.sh miniapps/seas/docs/tools/check_docs.py`.

## Check docs against code

```bash
python3 miniapps/seas/docs/tools/check_docs.py                         # every doc against HEAD
python3 miniapps/seas/docs/tools/check_docs.py --worktree BASE         # before a commit request: the uncommitted change against BASE
python3 miniapps/seas/docs/tools/check_docs.py --range BASE..HEAD      # a committed range
python3 miniapps/seas/docs/tools/check_docs.py --all-at-rev --rev origin/BRANCH   # weekly sweep: docs and code from git, no checkout
```

- `FAIL L1/L2/L3`: a link points at a missing file, at a line without its symbol (prints where the symbol is), or its label names another file or line.
- `FAIL L4`: a link to another doc, a figure or an image points at a missing file.
- `FAIL L5`: a `file:line` reference that is not a link.
- `FAIL L6`: a theory doc (`kind: theory`) has a code link.
- `FAIL R1`: a file cited by a doc changed in the range (or, with `--worktree`, since BASE), but the doc's text (front matter excluded) did not.
- `INFO R2`: a source file changed that no doc cites.
- Docs are read from the working tree and code from the commit given (`--worktree`: both from the working tree; `--all-at-rev`: both from the commit), so check out the range's HEAD before `--range`.

## Before a commit request (owning thread)

1. Run `check_docs.py --worktree <last reviewed commit>`; paste its output into the request. No FAIL; each INFO R2 file is cited by a doc or named as not needing one.
2. List the theory equations (T-numbers) cited by each changed function, and say for each whether the math changed. A changed equation needs a theory doc change, which goes through the full review.
3. Name the review report (or say it is a small deck-only change).

## What the reviewer checks

1. The checker output is there and clean.
2. For each changed function cited by a doc: the pseudocode and the inputs/outputs still match the diff; the theory list of step 2 above matches the diff.
3. A new deck key appears in the doc's key table; a new choice appears in `decisions.md`.
4. Numbers in the doc match their source.
5. A theory doc change: the derivation step by step (every symbol defined in that doc, assumptions stated where they enter).
