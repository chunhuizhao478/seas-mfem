# tests/ucerf3d/ucerf3d.mk - build file of the UCERF 3-D branch's tests
# (fully-dynamic-fault-opening-3d, plan rev5 Section 10).  It includes the PML
# test file (which includes the 2D in-plane file, cycle/cycle.mk and the
# shared Makefile unchanged), so every target there works through it too.
#
# Run from miniapps/seas:
#   make -f tests/ucerf3d/ucerf3d.mk test-qd-pcg          # Q1.1: U-Q1 (p = 1, 1 rank, amg and aux_h1) and U-Q2
#   make -f tests/ucerf3d/ucerf3d.mk test-vertex-normals-3d  # P1.1: U-N1, U-N2 (3-D vertex normals)
#   make -f tests/ucerf3d/ucerf3d.mk test-a-field-3d      # P1.2: U-A1 (3-D tip and depth a-field)
#   make -f tests/ucerf3d/ucerf3d.mk test-qd-pcg UQ1_ORDERS="1 2" UQ1_NPS="1 4"
#       (p = 2: MUMPS ran out of memory, error -13, on the 14 GB cloud host; a cluster node)

include tests/pml/pml.mk

TEST_QD_PCG_SRC = tests/ucerf3d/test_qd_pcg.cpp
TEST_QD_PCG_OBJ = $(TEST_QD_PCG_SRC:.cpp=.o)
$(TEST_QD_PCG_OBJ): %.o: $(SRC)%.cpp solver/qd_linear_solver.hpp $(CYCLE_HEADERS) \
                    $(CYCLE_STAMP) $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_qd_pcg: $(TEST_QD_PCG_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_QD_PCG_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

UQ1_ORDERS ?= 1
UQ1_NPS ?= 1
UQ2_REFUSALS = 1:pcg_rel_tol needs [cycle.qd].solver = "pcg"|2:pcg_rel_tol must lie in (0, 1)|3:pcg_max_it must be >= 1|4:pcg_amg_strength must lie in (0, 1)|5:pcg_smoother must be "default", "l1_jacobi" or "chebyshev"|6:solver must be "mumps", "mumps_blr" or "pcg"|7:function is a direct-solver build; use one or the other|8:needs a symmetric positive definite K|9:QD PCG: no convergence in 2 iterations|10:pcg_preconditioner must be "amg" or "aux_h1"|11:pcg_amg_strength needs [cycle.qd].pcg_preconditioner|12:pcg_guess needs [cycle.qd].solver = "pcg"|13:pcg_guess must be "zero", "last" or "projection"|14:pcg_guess_vectors needs [cycle.qd].pcg_guess = "projection"|15:pcg_guess_vectors must be >= 1|16:pcg_tol_rule must be "fixed" or "step_error"|17:pcg_tol_min needs [cycle.qd].pcg_tol_rule = "step_error"|18:0 < pcg_tol_min <= pcg_tol_max < 1 is needed|19:is not coded for integrator = "esdirk"
test-qd-pcg: seas_test_qd_pcg
	@for p in $(UQ1_ORDERS); do for n in $(UQ1_NPS); do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_qd_pcg --order $$p || exit 1; \
	done; done
	@list='$(UQ2_REFUSALS)'; set -f; IFS='|'; for r in $$list; do n=$${r%%:*}; msg=$${r#*:}; \
	   out=$$($(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 1 ./seas_test_qd_pcg --refuse $$n 2>&1); rc=$$?; \
	   if [ $$rc -ne 0 ] && printf '%s' "$$out" | grep -qF "$$msg"; then \
	      echo "  PASSED: U-Q2 refusal $$n: exit $$rc, \"$$msg\""; \
	   else printf '%s\n' "$$out" | tail -15; echo "  FAILED: U-Q2 refusal $$n: exit $$rc, \"$$msg\" not found"; exit 1; fi; \
	done

.PHONY: test-qd-pcg

# Q1.2 (plan rev5 U-Q3): the initial guess of the PCG solve.  A QD run on
# T-bend with a patch at 1e-3 m/s (T-bend_qd_patch.toml) records 50
# right-hand sides; they are solved again with each guess (zero, last,
# projection), then the run is repeated with each guess through the deck
# keys (4 ranks, about 10 minutes).  Then a short sequence of the slow-creep
# deck (T-bend_loading_A.toml) on 2 ranks.
#   make -f tests/ucerf3d/ucerf3d.mk test-qd-guess UQ3_VECTORS="4 8 16"
TEST_QD_GUESS_SRC = tests/ucerf3d/test_qd_guess.cpp
TEST_QD_GUESS_OBJ = $(TEST_QD_GUESS_SRC:.cpp=.o)
$(TEST_QD_GUESS_OBJ): %.o: $(SRC)%.cpp solver/qd_linear_solver.hpp $(CYCLE_HEADERS) \
                      $(CYCLE_STAMP) $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_qd_guess: $(TEST_QD_GUESS_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_QD_GUESS_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

UQ3_NP ?= 4
UQ3_VECTORS ?= 8
UQ3_RUN = OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP)
test-qd-guess: seas_test_qd_guess
	$(UQ3_RUN) $(UQ3_NP) ./seas_test_qd_guess --vectors "$(UQ3_VECTORS)"
	$(UQ3_RUN) 2 ./seas_test_qd_guess --deck tests/ucerf3d/configs/T-bend_loading_A.toml \
	   --steps 2 --nseq 12 --vectors "$(UQ3_VECTORS)" --no-rerun

.PHONY: test-qd-guess

# Q1.3 (plan rev5 U-Q4): the tolerance rule and the restart.  U-Q3t: the QD
# run of U-Q3 with fixed tolerances 1e-12 to 1e-6 and with [cycle.qd]
# pcg_tol_rule = "step_error", every run to t = 1.5 s (4 ranks, about 5
# minutes).  U-Q4: seas_fd_cycle_driver on T-bend_qd_pcg.toml (PCG,
# projection guess, tolerance rule), 6 steps against 3 steps + restart: the
# same bytes in every file and the same PCG iterations after the checkpoint
# (1 rank, about 15 minutes).
UQ4_TMP ?= $(or $(TMPDIR),/tmp)/seas_test_qd_pcg_restart
test-qd-tol: seas_test_qd_guess seas_fd_cycle_driver
	$(UQ3_RUN) $(UQ3_NP) ./seas_test_qd_guess --tol-study
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPIRUN="$(MFEM_MPIEXEC)" \
	   tests/ucerf3d/test_qd_pcg_restart.sh tests/ucerf3d/configs/T-bend_qd_pcg.toml $(UQ4_TMP) 3 1

.PHONY: test-qd-tol

# Q1.4 (plan rev5, plan revision 2; test U-Q5): the QD stage solve by PCG in
# a run on the mfem device against the host.
#   solver  seas_test_qd_pcg on T-plane, 10 right-hand sides, both
#           preconditioners, each smoother hypre runs on a GPU, zero and
#           projection guess: a host run writes, the device run compares
#   cycle   test_qd_pcg_device.sh: 3 QD steps of the driver on T-bend
# Here on the debug device, where hypre stays on the host (<= 1e-13, the
# device handling of the vectors only).  With hypre on a GPU:
# UQ5_DEVICE=cuda UQ5_TOL=1e-10 UQ5_PCG_TOL=1e-12.
UQ5_DEVICE ?= debug
UQ5_HYPRE ?= device
UQ5_TOL ?= 1e-13
UQ5_PCG_TOL ?= 1e-10
UQ5_NPS ?= 1 2
UQ5_SMOOTHERS ?= l1_jacobi chebyshev
UQ5_GUESSES ?= zero projection
UQ5_CYCLE_NP ?= 4
UQ5_CYCLE_STEPS ?= 3
UQ5_TMP ?= $(or $(TMPDIR),/tmp)/seas_test_qd_pcg_device
UQ5_RUN = OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP)
test-qd-device: seas_test_qd_pcg seas_fd_cycle_driver
	@mkdir -p $(UQ5_TMP)
	@for n in $(UQ5_NPS); do for x in $(UQ5_SMOOTHERS); do for g in $(UQ5_GUESSES); do \
	   echo "== U-Q5 solver: $$n rank(s), smoother $$x, guess $$g"; \
	   $(UQ5_RUN) $$n ./seas_test_qd_pcg --reference none --smoother $$x --guess $$g \
	      --tol $(UQ5_PCG_TOL) --write $(UQ5_TMP)/uq5_$${n}_$${x}_$$g.bin || exit 1; \
	   $(UQ5_RUN) $$n ./seas_test_qd_pcg --reference none --smoother $$x --guess $$g \
	      --tol $(UQ5_PCG_TOL) --device $(UQ5_DEVICE) --hypre $(UQ5_HYPRE) \
	      --compare $(UQ5_TMP)/uq5_$${n}_$${x}_$$g.bin --uq5-tol $(UQ5_TOL) || exit 1; \
	done; done; done
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPIRUN="$(MFEM_MPIEXEC)" \
	   tests/ucerf3d/test_qd_pcg_device.sh tests/ucerf3d/configs/T-bend_qd_pcg.toml \
	   $(UQ5_TMP)/cycle $(UQ5_CYCLE_STEPS) $(UQ5_CYCLE_NP) $(UQ5_DEVICE) $(UQ5_TOL) \
	   l1_jacobi $(UQ5_HYPRE)

.PHONY: test-qd-device

# Averaged vertex normals on the mfem device (GPU builds read the key from
# 2026-12): U-Q5's cycle part (3 QD steps, then 30 dynamic steps with the
# device step and back) on T-bend with [fault_geometry] vertex_normals =
# "averaged" and vertex_normal_max_turn_deg = 25 (the 20 degree bend is
# averaged, so the frame varies along the faces at it) and with [stress] kind
# = "constant_tensor" (the start state takes BuildTensorPrestress's psi0, as
# the pilot's).  The deck is derived from T-bend_qd_pcg.toml; the run on the
# device against the host, 1 and 2 ranks.  For the debug device (adaptive
# steps, bound 1e-13: the arithmetic is the host's); a cuda run needs
# test_qd_pcg_device.sh's FIXED_DT and PCG_FIXED_TOL, as the Horizon jobs set.
UQ5A_NPS ?= 1 2
UQ5A_DECK = $(UQ5_TMP)/T-bend_avg_tensor.toml
test-qd-device-avg: seas_fd_cycle_driver
	@mkdir -p $(UQ5_TMP)
	sed -E -e 's/^(pin_min_margin *=.*)$$/\1\nvertex_normals = "averaged"\nvertex_normal_max_turn_deg = 25.0/' \
	   -e 's/^kind *= *"fault_local_prestress"/kind = "constant_tensor"/' \
	   -e '/^tau_strike_pa|^tau_dip_pa|^sigma_n_default/d' \
	   -e 's/^sigma_n_pa *=.*/sigma_xx_pa = -25.0e6\nsigma_yy_pa = -25.0e6\nsigma_zz_pa = -25.0e6\nsigma_xy_pa = 10.0e6\nsigma_yz_pa = 0.0\nsigma_xz_pa = 0.0/' \
	   tests/ucerf3d/configs/T-bend_qd_pcg.toml > $(UQ5A_DECK)
	grep -q '^vertex_normal_max_turn_deg = 25.0$$' $(UQ5A_DECK)
	grep -q '^kind = "constant_tensor"$$' $(UQ5A_DECK)
	grep -q '^sigma_xy_pa = 10.0e6$$' $(UQ5A_DECK)
	@for n in $(UQ5A_NPS); do \
	   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPIRUN="$(MFEM_MPIEXEC)" QD_OPERATORS=matrix \
	      tests/ucerf3d/test_qd_pcg_device.sh $(UQ5A_DECK) $(UQ5_TMP)/avg_np$$n \
	      $(UQ5_CYCLE_STEPS) $$n $(UQ5_DEVICE) $(UQ5_TOL) l1_jacobi $(UQ5_HYPRE) || exit 1; \
	   grep -a -q "vertex normals averaged (turn <= 25 deg)" $(UQ5_TMP)/avg_np$$n/device/run.log \
	      || { echo "FAILED: no averaged vertex normals in the device run"; exit 1; }; \
	   grep -a -q "^Device configuration: $(UQ5_DEVICE)" $(UQ5_TMP)/avg_np$$n/device/run.log \
	      || { echo "FAILED: the device run is not on $(UQ5_DEVICE)"; exit 1; }; \
	done

.PHONY: test-qd-device-avg

# P1.1 (plan rev5 U-N1, U-N2; Chunhui Zhao, 2026-11-25: "start P1"): the
# averaged vertex normals on 3-D fault surfaces on 1, 2 and 4 ranks, the
# VN3-DIGEST lines the same on every rank count, then the refusals.
TEST_VN3D_SRC = tests/ucerf3d/test_vertex_normals_3d.cpp
TEST_VN3D_OBJ = $(TEST_VN3D_SRC:.cpp=.o)
$(TEST_VN3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_vertex_normals_3d: $(TEST_VN3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_VN3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

VN3D_TMP = $(or $(TMPDIR),/tmp)/seas_test_vertex_normals_3d
VN3D_REFUSALS = 1:junction|2:must be > 0
test-vertex-normals-3d: seas_test_vertex_normals_3d
	@mkdir -p $(VN3D_TMP)
	@set -e; for n in 1 2 4; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_vertex_normals_3d > $(VN3D_TMP)/np$$n.log 2>&1 \
	      || { cat $(VN3D_TMP)/np$$n.log; echo "  FAILED: $$n rank(s)"; exit 1; }; \
	   grep -E "PASSED|FAILED|tests passed|^  +[0-9]+ +[0-9.]+ " $(VN3D_TMP)/np$$n.log; \
	   grep "^VN3-DIGEST" $(VN3D_TMP)/np$$n.log > $(VN3D_TMP)/digest_np$$n.txt; done; \
	 d=$(VN3D_TMP)/digest_np; \
	 if cmp -s $${d}1.txt $${d}2.txt && cmp -s $${d}1.txt $${d}4.txt && [ "$$(wc -l < $${d}1.txt)" -eq 3 ]; \
	 then echo "  PASSED: U-N1d the vertex-normal tables are the same bit for bit on 1, 2 and 4 ranks"; \
	 else echo "  FAILED: U-N1d the VN3-DIGEST lines differ between rank counts"; exit 1; fi
	@list='$(VN3D_REFUSALS)'; set -f; IFS='|'; for r in $$list; do n=$${r%%:*}; msg=$${r#*:}; \
	   out=$$($(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 2 ./seas_test_vertex_normals_3d --refuse $$n 2>&1); rc=$$?; \
	   if [ $$rc -ne 0 ] && printf '%s' "$$out" | grep -qF "$$msg"; then \
	      echo "  PASSED: refusal $$n: exit $$rc, \"$$msg\""; \
	   else printf '%s\n' "$$out" | tail -15; echo "  FAILED: refusal $$n: exit $$rc, \"$$msg\" not found"; exit 1; fi; \
	done

.PHONY: test-vertex-normals-3d

# P1.2 (plan rev5 U-A1; Chunhui Zhao, 2026-11-25: "start P1"): the tip and
# depth a-field on 3-D fault surfaces on 1, 2 and 4 ranks, the AF3-DIGEST
# lines the same on every rank count, then the refusals.
TEST_AF3D_SRC = tests/ucerf3d/test_a_field_3d.cpp
TEST_AF3D_OBJ = $(TEST_AF3D_SRC:.cpp=.o)
$(TEST_AF3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) cycle/fault_surface_zones.hpp $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_a_field_3d: $(TEST_AF3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_AF3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

AF3D_TMP = $(or $(TMPDIR),/tmp)/seas_test_a_field_3d
AF3D_REFUSALS = 1:three or more fault faces|2:lies on no fault triangle
test-a-field-3d: seas_test_a_field_3d
	@mkdir -p $(AF3D_TMP)
	@set -e; for n in 1 2 4; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_a_field_3d > $(AF3D_TMP)/np$$n.log 2>&1 \
	      || { cat $(AF3D_TMP)/np$$n.log; echo "  FAILED: $$n rank(s)"; exit 1; }; \
	   grep -E "PASSED|FAILED|tests passed" $(AF3D_TMP)/np$$n.log; \
	   grep "^AF3-DIGEST" $(AF3D_TMP)/np$$n.log > $(AF3D_TMP)/digest_np$$n.txt; done; \
	 d=$(AF3D_TMP)/digest_np; \
	 if cmp -s $${d}1.txt $${d}2.txt && cmp -s $${d}1.txt $${d}4.txt && [ "$$(wc -l < $${d}1.txt)" -eq 4 ]; \
	 then echo "  PASSED: U-A1d the a samples are the same bit for bit on 1, 2 and 4 ranks"; \
	 else echo "  FAILED: U-A1d the AF3-DIGEST lines differ between rank counts"; exit 1; fi
	@list='$(AF3D_REFUSALS)'; set -f; IFS='|'; for r in $$list; do n=$${r%%:*}; msg=$${r#*:}; \
	   out=$$($(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 2 ./seas_test_a_field_3d --refuse $$n 2>&1); rc=$$?; \
	   if [ $$rc -ne 0 ] && printf '%s' "$$out" | grep -qF "$$msg"; then \
	      echo "  PASSED: refusal $$n: exit $$rc, \"$$msg\""; \
	   else printf '%s\n' "$$out" | tail -15; echo "  FAILED: refusal $$n: exit $$rc, \"$$msg\" not found"; exit 1; fi; \
	done

.PHONY: test-a-field-3d

# P1.3 (plan rev5 U-C1 to U-C3; Chunhui Zhao, 2026-11-26: "proceed next"):
# unilateral contact in the 3-D Nitsche dynamic phase, on 1 and 2 ranks.
TEST_CT3D_SRC = tests/ucerf3d/test_contact_3d.cpp
TEST_CT3D_OBJ = $(TEST_CT3D_SRC:.cpp=.o)
$(TEST_CT3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) domain/nitsche_energy.hpp $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_contact_3d: $(TEST_CT3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_CT3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

test-contact-3d: seas_test_contact_3d
	@for n in 1 2; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_contact_3d || exit 1; \
	done

.PHONY: test-contact-3d

# P1.9 (plan rev5 U-G3): the device step's contact branch against the host
# (U-G3a U-C1's block, U-G3b U-C3's T-bend run, U-G3c that run with the
# relaxed contact condition, U-G3d with a reduction, a floor and the floor
# taper), debug device, 1 and 2 ranks.
test-device-contact-3d: seas_test_contact_3d
	@for n in 1 2; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_contact_3d --device cpu \
	      --write test_device_contact_3d_np$$n || exit 1; \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_contact_3d --device debug \
	      --compare test_device_contact_3d_np$$n || exit 1; \
	   rm -f test_device_contact_3d_np$$n.U-G3*; \
	done

.PHONY: test-device-contact-3d

# P1.4 (plan rev5 U-P1, U-P2): the CFS-PML band and local time stepping in
# 3-D.  U-P1 (--only P1C): a plane P wave down a uniform column, band on the
# two end walls, against the band's design law (about 8 min on 2 ranks).
# U-P2 (--only P2): an event on T-pml to 14 s with global stepping, rate-2
# clusters at one step and rate-2 clusters (about 12 min on 4 ranks).
TEST_PL3D_SRC = tests/ucerf3d/test_pml_lts_3d.cpp
TEST_PL3D_OBJ = $(TEST_PL3D_SRC:.cpp=.o)
$(TEST_PL3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_pml_lts_3d: $(TEST_PL3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_PL3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

test-pml-lts-3d: seas_test_pml_lts_3d
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 2 ./seas_test_pml_lts_3d --only P1C
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 4 ./seas_test_pml_lts_3d --only P2 --sync 1480

.PHONY: test-pml-lts-3d

# P1.10 (plan rev5 U-G4): the PML band on the mfem device.  K: the
# matrix-free stiffness with the band's penalty factor against the assembled
# one.  W: the plane wave into the band, the device run (debug device: the
# device code on the CPU with memory checks) against the host run, on 1 and
# 2 ranks; one device per process, so the host run writes a file first.
G4_TMP ?= /tmp/seas_ug4
test-device-pml-3d: seas_test_pml_lts_3d
	@mkdir -p $(G4_TMP)
	for np in 1 2; do \
	  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$np ./seas_test_pml_lts_3d --only G4K || exit 1; \
	  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$np ./seas_test_pml_lts_3d --only G4W --device cpu --write $(G4_TMP)/h$$np || exit 1; \
	  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$np ./seas_test_pml_lts_3d --only G4W --device debug --compare $(G4_TMP)/h$$np || exit 1; \
	done

.PHONY: test-device-pml-3d

# P1.11 (plan rev5 U-G5): Dirichlet loading on the mfem device, the debug
# device against the host on 1 and 2 ranks.  W: held, moving walls behind
# the band (the band's wall faces) and the Kelvin-Voigt term with the walls'
# velocity.  a, b, c: U-L1's deck (walls and creep faces), the same without
# creep faces (U-L2) and U-G1's event between held walls, in the cycle's
# dynamic phase.
G5_TMP ?= /tmp/seas_ug5
G5_DECK = tests/ucerf3d/configs/T-bend_loading_A.toml
G5_RUN = OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP)
test-device-dirichlet-3d: seas_test_pml_lts_3d seas_test_device_cycle_3d
	@mkdir -p $(G5_TMP)
	for np in 1 2; do \
	  $(G5_RUN) $$np ./seas_test_pml_lts_3d --only G5W --device cpu --write $(G5_TMP)/w$$np || exit 1; \
	  $(G5_RUN) $$np ./seas_test_pml_lts_3d --only G5W --device debug --compare $(G5_TMP)/w$$np || exit 1; \
	  for dev in "cpu --write" "debug --compare"; do \
	    $(G5_RUN) $$np ./seas_test_device_cycle_3d --device $$dev $(G5_TMP)/a$$np.bin --name U-G5a \
	       --deck $(G5_DECK) --t-s 1e6 --min-peak -1 --reenter 50 || exit 1; \
	    $(G5_RUN) $$np ./seas_test_device_cycle_3d --device $$dev $(G5_TMP)/b$$np.bin --name U-G5b \
	       --deck $(G5_DECK) --t-s 1e6 --min-peak -1 --creep 0 || exit 1; \
	    $(G5_RUN) $$np ./seas_test_device_cycle_3d --device $$dev $(G5_TMP)/c$$np.bin --name U-G5c \
	       --absorbing off --t-s 1e6 || exit 1; \
	  done; \
	done

.PHONY: test-device-dirichlet-3d

# P1.5 (plan rev5 U-S1): the constant stress tensor on a dipping fault
# (T-dip), on 1, 2 and 4 ranks.
TEST_TP3D_SRC = tests/ucerf3d/test_tensor_prestress_3d.cpp
TEST_TP3D_OBJ = $(TEST_TP3D_SRC:.cpp=.o)
$(TEST_TP3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_tensor_prestress_3d: $(TEST_TP3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_TP3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

test-tensor-prestress-3d: seas_test_tensor_prestress_3d
	@for n in 1 2 4; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_tensor_prestress_3d || exit 1; \
	done

.PHONY: test-tensor-prestress-3d

# P1.6 (plan rev5 U-L1, U-L2): loading options A (walls and creep faces
# off the plane) and B (walls only) on T-bend: all checks on 1 rank; on 2
# and 4 ranks without the two static solves (the second direct solve on
# several ranks was killed for memory on the 15 GB test machine); then with
# the mesh cut along the fault and creep planes on 2 and 4 ranks, so that
# the creep faces are shared.
TEST_LD3D_SRC = tests/ucerf3d/test_loading_3d.cpp
TEST_LD3D_OBJ = $(TEST_LD3D_SRC:.cpp=.o)
$(TEST_LD3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_loading_3d: $(TEST_LD3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_LD3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

test-loading-3d: seas_test_loading_3d
	$(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) 1 ./seas_test_loading_3d
	@for n in 2 4; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_loading_3d --no-solve || exit 1; \
	done
	@for n in 2 4; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_loading_3d --split --no-solve || exit 1; \
	done

.PHONY: test-loading-3d

# P1.7 (plan rev5 U-G1): the cycle's dynamic phase on the mfem device
# ([cycle].device_step) against the host: a switch-in, 300 steps and the
# hand-back state on T-plane, debug device, 1 and 2 ranks.
TEST_DC3D_SRC = tests/ucerf3d/test_device_cycle_3d.cpp
TEST_DC3D_OBJ = $(TEST_DC3D_SRC:.cpp=.o)
$(TEST_DC3D_OBJ): %.o: $(SRC)%.cpp $(CYCLE_HEADERS) $(CYCLE_STAMP) \
                  $(CYCLE_SHARED_HEADERS) $(MFEM_LIB_FILE) $(CONFIG_MK)
	@mkdir -p $(@D)
	$(MFEM_CXX) $(CYCLE_CXXFLAGS) -c $< -o $@

seas_test_device_cycle_3d: $(TEST_DC3D_OBJ) $(CYCLE_LINK_OBJS)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) -o $@ $(TEST_DC3D_OBJ) $(CYCLE_LINK_OBJS) $(CYCLE_LIBS)
	$(SEAS_POST_LINK_DEDUP_RPATH)

test-device-cycle-3d: seas_test_device_cycle_3d
	@for n in 1 2; do \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_device_cycle_3d --device cpu \
	      --write test_device_cycle_3d_np$$n.bin || exit 1; \
	   $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_device_cycle_3d --device debug \
	      --compare test_device_cycle_3d_np$$n.bin || exit 1; \
	   rm -f test_device_cycle_3d_np$$n.bin; \
	done

.PHONY: test-device-cycle-3d

# P1.8 (plan rev5 U-G2): the device step's quench, relaxation r and floor
# against the host, debug device, 1 and 2 ranks.
#   a  one step: quench on, r below (x < 0) and above (x >= 0) the floor
#   b  300 steps: the same, quench on after step 100 and off after step 200
#   c  300 steps: quench on from the start, r without a floor
TEST_DQ3D_A = --name U-G2a --steps 1 --min-peak 0 --quench-from 0 --relax --floor 24.5e6
TEST_DQ3D_B = --name U-G2b --steps 300 --quench-from 100 --quench-to 200 --relax --floor 24.5e6
TEST_DQ3D_C = --name U-G2c --steps 300 --quench-from 0 --relax
test-device-quench-3d: seas_test_device_cycle_3d
	@for n in 1 2; do \
	   for c in "$(TEST_DQ3D_A)" "$(TEST_DQ3D_B)" "$(TEST_DQ3D_C)"; do \
	      $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_device_cycle_3d $$c --device cpu \
	         --write test_device_quench_3d_np$$n.bin || exit 1; \
	      $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $$n ./seas_test_device_cycle_3d $$c --device debug \
	         --compare test_device_quench_3d_np$$n.bin || exit 1; \
	      rm -f test_device_quench_3d_np$$n.bin; \
	   done; \
	done

.PHONY: test-device-quench-3d
