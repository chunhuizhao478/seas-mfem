---
title: "Coulomb stress: decision log"
feature: coulomb-stress
branch: coulomb-stress
updated: 2026-12-02
---

# Coulomb stress: decision log

This log has one entry per decision, newest at the bottom. Entries are never edited afterwards: a changed decision gets a new entry that names the one it supersedes. Times are PST.

Each entry has: **Decision** (what was chosen), **Why**, **Alternatives** (and why not), **Decided by** (Andy's words, or "thread" for a choice inside an approved plan), **Code** (commit), **Doc** (the section that explains it) and **Status**.

Sources for this first fill: the project memory note `seas-mfem-coulomb-stress` (which logs each of Andy's words below with its time), the project threads named in each entry, the plan PDFs rev1 to rev4 in `/mnt/project-files/coulomb-stress/`, and the review files in `/mnt/project-files/reviews/coulomb-*`. This first fill covers part C1 and the plan-level decisions it rests on.

---

### D-01 · 2026-11-28 · Plan decisions D1 to D4

- **Decision:**
  - **D1:** the test event is 2019 Ridgecrest M7.1.
  - **D2:** receivers are CFM 7.0 geometry with UCERF3 FM3.1 rake and slip rate, within 100 km and at least 1 mm/yr.
  - **D3:** friction is $\mu' = 0.4$, shown with a band from 0 to 0.8.
  - **D4:** the code lives on a new branch `coulomb-stress` off `scec-wave-propagation`, as Python under `miniapps/seas/tools/coulomb/`. Engine B uses MUMPS first.
- **Why:** Ridgecrest has a USGS FFM, SRCMOD models and published ΔCFS on the Garlock fault to compare with. CFM has the 3-D surfaces, and UCERF3 has the rakes and rates. The base branch shares the event reader and the CVM table with the wave-propagation work. It has MUMPS, not PCG + aux_h1 (plan rev2 review M2).
- **Alternatives:** UCERF3 sections alone as receivers (planar, no 3-D shape); a branch off the 3-D UCERF branch, for PCG (it carries the 3-D UCERF history).
- **Decided by:** Andy, decision card "Approve all four as recommended" (11-28 9:27 pm), then "approve the coulomb-stress branch" (11-28 9:27 pm, relayed from the project chat). Source: thread "scec-coulomb-stress-change"; memory note `seas-mfem-coulomb-stress`.
- **Code:** branch made at c43cdd08. **Doc:** plan rev3/rev4 §9.1; theory/c1-inputs.md T4.4. **Status:** active. D1 is extended by D-06.

### D-02 · 2026-11-28 · Engine A first: half-space triangular dislocations (cutde)

- **Decision:** the first engine is closed-form triangular dislocations in a homogeneous half-space (cutde, Nikkhoo–Walter), with Okada as a check. The FEM engine in CVM-S4.26 (Engine B) comes later, in C5 and C6.
- **Why:** the strain at a receiver is a closed-form sum over source triangles, with no solve. This is the standard method behind published ΔCFS (Coulomb 3), so Ridgecrest can be compared directly.
- **Alternatives:** going straight to the FEM in a 3-D velocity model (a mesh and a solve per event; nothing to check it against first).
- **Decided by:** thread, inside plan rev3, approved with D-01.
- **Code:** C1 `2a4c4539` (readers, jump test); C2 to come. **Doc:** theory/c1-inputs.md T6. **Status:** active.

### D-03 · 2026-11-28 · The cutde slip sign is measured, not assumed

- **Decision:** source slip is passed to cutde in its Nikkhoo–Walter triangle frame, times a sign $\sigma$. The value $\sigma = -1$ comes from a displacement-jump test. `c1_check` repeats the test on every real source patch.
- **Why:** the side that a triangular-dislocation code moves is a convention of that code. A wrong sign flips every ΔCFS. On vertical, dipping, oblique and horizontal synthetic sources, only $\sigma = -1$ gives a jump ratio within 0.02 of 1 (`test_jump_test_measures_cutde_sign`).
- **Alternatives:** take the sign from the cutde documentation (not stated there for this frame).
- **Decided by:** thread, inside C1, reviewed (`coulomb-c1-readers-review-2026-11-28.md`), committed on "approve the C1 commit" (11-28 10:11 pm).
- **Code:** `2a4c4539`. **Doc:** theory/c1-inputs.md T6; implementation/c1-inputs.md 3.14, 3.15. **Status:** active.

### D-04 · 2026-11-28 · Receiver rake from the nearest section surface in 3-D

- **Decision:** each CFM triangle takes the rake, dip direction and slip rate of the nearest UCERF3 section. Distance is measured in 3-D to the section's trace swept down dip, with no lower limit, within 5 km. Unmatched patches are flagged, never filled in.
- **Why:** reasoning while writing C1, not a measurement on the CFM files: a triangle at depth $h$ on a surface dipping at $\delta$ lies about $h/\tan\delta$ from the trace in map view (17 km at 10 km depth and 30° dip), far beyond the 5 km tolerance. The 3-D distance is in the first C1 diff, before the real files were reachable.
- **Alternatives:** horizontal distance to the trace (misses down-dip triangles); a rake taken from the CFM name (not in the files).
- **Decided by:** thread, inside C1, reviewed, committed on "approve the C1 commit" (11-28 10:11 pm).
- **Code:** `2a4c4539`. **Doc:** theory/c1-inputs.md T4.3; implementation/c1-inputs.md 3.18. **Status:** active.

### D-05 · 2026-11-29 · CFM NAD27 → WGS84 with the operation for the data's area; UCERF3 XML sections

- **Decision:** CFM 7.0 vertices (EPSG:26711) are converted to WGS84 UTM 11N with the PROJ operation ranked first for the data's longitude–latitude box. The operation, its accuracy and whether a better one exists are recorded. UCERF3 sections are read from the `fault_sections.xml` that UCERF3 ships.
- **Why:**
  - The Mac check of the real files found that CFM 7.0 is on NAD27, 212.5 m from WGS84 near Ridgecrest.
  - Without an area, PROJ's first-ranked operation was a Canadian one, 8.7 m off (C1b review M1).
  - The UCERF3 FM3.1 archive (Zenodo 5519802) has XML sections, not GeoJSON.
- **Alternatives:** ignore the datum (a 200 m error); a fixed 3-parameter shift (no accuracy statement).
- **Decided by:** thread, inside C1b, reviewed (`coulomb-c1b-sections-xml-datum-review-2026-11-29.md`), committed on "approve the C1b commit" (11-29 12:34 pm).
- **Code:** `a7b91696`. **Doc:** theory/c1-inputs.md T5; implementation/c1-inputs.md 3.3, 3.16, 3.17. **Status:** active. Grid accuracy is open (implementation 5.1).

### D-06 · 2026-11-29 · Target event Manhattan Beach ci41581136, Ridgecrest stays the check

- **Decision:** run both. Ridgecrest is the verification case against Coulomb 3. The 2026-11-28 Mw 5.0 Manhattan Beach event (ci41581136) is the target.
- **Why:** Andy: "we would like to target on most-recent earthquake in socal, which involves fault system" (11-29 12:26 pm, thread "scec-coulomb-stress-change", with the SeisSol run-plan PDF), then "you can also search online for the event details". Manhattan Beach has no FFM, so it cannot be the verification case.
- **Alternatives:** Manhattan Beach alone (no check against published ΔCFS).
- **Decided by:** Andy, decision card "Both: Ridgecrest check, MB target" (11-29, early afternoon, thread "scec-coulomb-stress-change"; memory note `seas-mfem-coulomb-stress`).
- **Code:** `a7b91696` (mechanism sources). **Doc:** theory/c1-inputs.md T3. **Status:** active.

### D-07 · 2026-11-29 · No FFM: one Wells & Coppersmith rectangle per nodal plane, as an ensemble

- **Decision:** every nodal plane of every moment-tensor and focal-mechanism solution becomes one uniform-slip rectangle:
  - size from Wells & Coppersmith (1994), all slip types, using the solution's own $M_w$;
  - slip $D = M_0/(\mu L W)$ with $\mu = 30$ GPa;
  - centred on the hypocentre.

  `--plane` adds planes that ComCat lacks; for ci41581136 these are the CI TMTS planes 95/46/62 and 313/51/116.

- **Why:**
  - Only the nodal planes and the moments are known, and they do not say which plane slipped.
  - At $M_w$ 5 the rupture is about 3 km, small next to the receiver distances (tens of km), so a uniform rectangle is enough for receivers that are not close by.
  - The CI tensor, the preferred one, has no planes in ComCat.
- **Alternatives:** a point source (no finite size near the source); pick one plane now (not supported by the data; the aftershock plane fit is still to come).
- **Decided by:** thread, inside the approved D-06 work, reviewed (C1b r3, no findings), committed on "approve the C1b commit" (11-29 12:34 pm).
- **Code:** `a7b91696`. **Doc:** theory/c1-inputs.md T3; implementation/c1-inputs.md 3.11, 3.12. **Status:** active.

### D-08 · 2026-11-29 · Manhattan Beach rectangles centred at the hypocentre, 12.8 km

- **Decision:** the rectangles are centred at the ComCat hypocentre depth, 12.82 km. The USGS Mww centroid depth (17.5 km) is not used.
- **Why:** Andy: "i think it is 12.8km" (11-29 12:34 pm), answering the C1b r3 review question (b) (`/mnt/project-files/reviews/coulomb-c1b-sections-xml-datum-review-2026-11-29.md`).
- **Alternatives:** the Mww centroid depth; both depths as ensemble members.
- **Decided by:** Andy, 11-29 12:34 pm, thread "Independent-Reviewer" (message cmsg_01TGUk4qRy595PtmJmmUfgw3U7q5bjBqZsm82q6h6pAnWD, relayed to this thread); memory note `seas-mfem-coulomb-stress`.
- **Code:** `a7b91696` (already the behaviour). **Doc:** theory/c1-inputs.md T3.4. **Status:** active.

### D-09 · 2026-11-29 · Disagreeing mechanisms: weight, with the moment tensors as the main result

- **Decision:** the main Manhattan Beach result combines the three moment tensors (USGS Mww, USGS Mwr, CI) with weights. The CI first-motion solution (oblique strike-slip, unlike the reverse tensors) is shown only as a sensitivity case.
- **Why:** Andy: "then let's go with weighting" (11-29 12:36 pm), after the reviewer explained the two options.
- **Alternatives:** report the spread (minimum, median, maximum) over all members with no weights (the thread's earlier recommendation).
- **Decided by:** Andy, 11-29 12:36 pm, thread "Independent-Reviewer" (message cmsg_01TGUk4qRy595PtmJmmUfgw32rTxVvAEGzhUS9UQ4hymap, after his question cmsg_01TGUk4qRy595PtmJmmUfgw31nGTFv1ALto52wLCTHNGRe); memory note `seas-mfem-coulomb-stress`.
- **Code:** C2, to come. **Doc:** theory/c1-inputs.md T3.5. **Status:** open: the weights are to be proposed in C2.

### D-10 · 2026-11-29 · Manhattan Beach C1 run used a 50 km receiver radius

- **Decision:** the Manhattan Beach C1 gate run selected receivers within 50 km (`--radius-km 50`). This departs from the approved D2 rule of 100 km (D-01, plan rev4 §9.1); the `c1_check` default stays 100 km.
- **Why:** the thread's choice in the 11-29 Mac brief, reasoning that a Mw 5.0 source (about 3 km across) gives stress changes that fall off roughly as distance cubed, so faults beyond about 50 km see a negligible change. It is reasoning, not a measurement, and it was not put to Andy.
- **Alternatives:** keep 100 km as approved (D-01): more receiver triangles (not counted for Manhattan Beach), at little cost for Engine A.
- **Decided by:** thread only (11-29 Mac brief); not approved by Andy. Source: memory note `seas-mfem-coulomb-stress`; run record `/mnt/project-files/coulomb-stress/c1-review/c1-mac-gates-2026-11-29.md`.
- **Code:** none (a command-line value). **Doc:** theory/c1-inputs.md T4.4; implementation/c1-inputs.md 5. **Status:** open: Andy to keep 50 km or return to 100 km before C2.
