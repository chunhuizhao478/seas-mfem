---
title: "2.5D heterogeneity: decision log"
feature: hetero-2p5d
branch: fully-dynamic-fault-opening-hetergeneity
updated: 2026-12-02
---

# 2.5D heterogeneity: decision log

One entry per decision, newest at the bottom, never edited after the fact: a changed decision gets a new entry that names the one it supersedes. Times are PST.

This log starts with the part documented first (dense Green's function storage in the implicit QD solve). Earlier decisions of the feature (plan rev 1 to rev 5, H0 to H5, part A) are not back-filled. Sources: project memory note `heterogeneity-2p5d-plan`, commit messages, and the review folders in the Mac results folder.

---

### D-01 · 2026-11-28 · Fix the H5 +V memory blow-up generally: parts A and B, then rerun base, +S, +V only

- **Decision:** replace the rejected cap on new open points by the general fix of plan rev 2: part A (`stage_guess = "safeguarded"`) and part B (prebuilt gap columns, G once per node); implement part B before any rerun; rerun only base, +S and +V with the fix; +V+S keeps its run on the old build.
- **Why:** the +V run fetched and kept a gap column for every point a Newton iterate flagged open and was killed for memory on Vista (about 3,000 columns, about 0.31 GB per rank, diagnostic job 1171010; 6,580 columns and 0.69 GB per rank in the Mac reproduction at `d5c19110`).
- **Alternatives:** cap the number of new open points per step (`max_new_open`; rejected by Andy 11-27 as not general); part A alone (passed gate M1, job 1177524, but G stayed on every rank: 167 GB per node).
- **Decided by:** Andy, 11-27 8:10 pm, answers to plan rev 2 section 9 (F1: parts A and B both; F2 b: rerun only base/+S/+V); 11-28 9 pm: "let's proceed with part B, this project is not that urgent, so we want better codebase". Rejection of the cap: Andy, 11-27 evening (fixes must be general). Source: Andy's messages in the thread of this feature in the project; project memory note `heterogeneity-2p5d-plan` (entries 11-27 eve, 11-27 8:10 pm, 11-28 9 pm).
- **Code:** `c8795cc9` (A), `47cf17e8` (B). **Doc:** implementation/qd-green-storage.md (what this part does). **Status:** active.

### D-02 · 2026-11-29 · Prebuilt gap columns only with node-shared storage

- **Decision:** the deck refuses `opening_columns = "prebuilt"` unless `storage = "shared"`.
- **Why:** replicated, the two column arrays cost $16 N^2$ bytes on every rank: 93 GiB per 144-rank Vista node at $N = 6{,}580$ (theory T2.2).
- **Alternatives:** allow replicated prebuilt (kept only inside unit tests, `Problem::Ggt/Ggs`).
- **Decided by:** thread, answering the question of the independent review of part B (11-29), inside plan rev 2; approved with the code ("approve the code commit", Andy, 11-29, his message in the thread of this feature in the project just before commit `47cf17e8`, made 11-29 12:28 pm). Review question: `hetero-genfix-partB-review-2026-11-29.md`; answer in `results/h5dbg/p3/logs/README.md`.
- **Code:** `47cf17e8`. **Doc:** implementation/qd-green-storage.md 3.1. **Status:** active.

### D-03 · 2026-11-29 · Shared-memory window: one passive-target epoch and MPI_Win_sync at each hand-over

- **Decision:** `NodeSharedMatrix` holds its window in `MPI_Win_lock_all(MPI_MODE_NOCHECK)` for its life and brackets each synchronization with `MPI_Win_sync`.
- **Why:** independent review M1: plain loads and stores on a shared window need a memory barrier to be visible to other ranks on weakly ordered cores (Vista's Arm Grace); x86 would hide the bug.
- **Alternatives:** barriers only (not enough under the MPI unified model); copies through MPI messages on the node (costs the memory this part saves).
- **Decided by:** thread, fixing review finding M1 (`hetero-genfix-partB-review-2026-11-29.md`); approved with the code ("approve the code commit", Andy, 11-29, his message in the thread of this feature in the project just before commit `47cf17e8`).
- **Code:** `47cf17e8`. **Doc:** implementation/qd-green-storage.md 3.4; theory/qd-green-storage.md T3.2. **Status:** active.

### D-04 · 2026-11-30 · H5 reruns use prebuilt + shared + safeguarded, reusing the 7048b5bd binaries

- **Decision:** the three 100-event rerun decks are copies of the old decks with `stage_guess = "safeguarded"`, `opening_columns = "prebuilt"`, `storage = "shared"`; they run from the Vista `-genfix` checkout with `CYCLE_BUILD_JOB=none` (binaries of `7048b5bd`; the decks are the only change).
- **Why:** the 2-event +V gate (job 1180637) ran with these keys at 76 GB peak node memory and matched the part A events to 12 digits.
- **Decided by:** Andy, 11-30: "commit and push three new decks, and submit the three 100-event reruns on Vista." Source: his message in the thread of this feature in the project, just before commit `b2911907`; project memory note `heterogeneity-2p5d-plan` (2026-11-29/30 section).
- **Code:** `b2911907`. **Doc:** implementation/qd-green-storage.md 4. **Status:** active; runs in progress (jobs 1182339, 1182344, 1182349 and their links).
