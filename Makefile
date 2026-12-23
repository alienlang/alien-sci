# Makefile for alien-sci (Scientific & Engineering Libraries for the Alien Language)
#
# Point ALIEN_DIR (or ALIEN_HOME) at a built checkout of https://github.com/alienlang/alien
# so build/lib merges Alien's core standard library with alien-sci's scientific modules.

ALIEN_DIR ?= $(if $(ALIEN_HOME),$(ALIEN_HOME),../alien)
ALIEN_BIN ?= $(ALIEN_DIR)/build/alien
ALIEN_RUN ?= $(ALIEN_DIR)/build/alien-run
ALIEN_FMT ?= $(ALIEN_DIR)/build/alien-fmt

STAGE_LIB := build/lib
BENCH_STAGE := build/bench-stage
TEST_JOBS ?= 8
OPT_LEVEL ?= -O2
SUITE ?=
BENCH_ARGS ?=
FILTER ?=

.PHONY: help lib-stage bench-stage check test-runner test-smoke test-fast test ci bench bench-list fmt-check clean

help:
	@printf '%s\n' \
	  'alien-sci targets (set ALIEN_DIR or ALIEN_HOME to your alienlang/alien checkout):' \
	  '  make lib-stage          Merge $$(ALIEN_DIR)/lib and ./lib into build/lib (regular files, fails closed on symlinks)' \
	  '  make check              Type-check representative modules across all domains (--strict-types --caps none)' \
	  '  make test-runner        Run deterministic self-tests for tests/run_sci_tests.aln output classification' \
	  '  make test-smoke         Compile and run the 20-suite cross-domain smoke set' \
	  '  make test-fast          Compile and run all core suites (skips *_edge/*_scale/*_hostile stress suites)' \
	  '  make test               Compile and run the full alien-sci test suite (FILTER=<substr> optional)' \
	  '  make ci                 Run fmt-check, test-runner, check, test-smoke, test-fast, and smt_euf_proof_time' \
	  '  make bench-list         List all 112 benchmark suites under bench/' \
	  '  make bench SUITE=<name> Run a single benchmark suite (e.g. make bench SUITE=cfd)' \
	  '  make fmt-check          Verify alien-fmt formatting across tests/run_sci_tests.aln' \
	  '  make clean              Remove build/ staging directory'

# Build a symlink-free merged --lib-dir combining core alienlang/alien/lib and alien-sci/lib.
# Rejects any input symlink BEFORE copying/overlaying so a symlink can never redirect writes outside staging.
lib-stage:
	@set -eu; \
	if [ ! -d "$(ALIEN_DIR)/lib" ]; then \
	  echo "ERROR: ALIEN_DIR=$(ALIEN_DIR) does not contain lib/ (clone and build https://github.com/alienlang/alien)" >&2; \
	  exit 1; \
	fi; \
	IN_LINKS="$$(find "$(ALIEN_DIR)/lib" "lib" -type l)"; \
	if [ -n "$$IN_LINKS" ]; then \
	  echo "ERROR: input symlinks rejected before staging $(STAGE_LIB):" >&2; \
	  echo "$$IN_LINKS" >&2; \
	  exit 1; \
	fi; \
	rm -rf "$(STAGE_LIB)"; \
	mkdir -p "$(STAGE_LIB)"; \
	cp -R -P -f "$(ALIEN_DIR)/lib/." "$(STAGE_LIB)/"; \
	MID_LINKS="$$(find "$(STAGE_LIB)" -type l)"; \
	if [ -n "$$MID_LINKS" ]; then \
	  echo "ERROR: symlinks detected in $(STAGE_LIB) before overlay:" >&2; \
	  echo "$$MID_LINKS" >&2; \
	  exit 1; \
	fi; \
	cp -R -P -f "lib/." "$(STAGE_LIB)/"; \
	LINKS="$$(find "$(STAGE_LIB)" -type l)"; \
	if [ -n "$$LINKS" ]; then \
	  echo "ERROR: symlinks detected in $(STAGE_LIB):" >&2; \
	  echo "$$LINKS" >&2; \
	  exit 1; \
	fi

check: lib-stage
	@set -eu; \
	if [ ! -x "$(ALIEN_BIN)" ]; then \
	  echo "ERROR: ALIEN_BIN=$(ALIEN_BIN) not found; run 'make bootstrap' in $(ALIEN_DIR)" >&2; \
	  exit 1; \
	fi; \
	echo "[check] Strict type-checking representative modules across all 10 domains..."; \
	for mod in \
	  lib/cfd.aln \
	  lib/spice_tran.aln \
	  lib/bio_align.aln \
	  lib/chem_kinetics.aln \
	  lib/orbit_kepler.aln \
	  lib/slam.aln \
	  lib/nurbs_surface.aln \
	  lib/milp.aln \
	  lib/sat.aln \
	  lib/quantum_sv.aln \
	  lib/series/quant.aln \
	  lib/series/queue_rely.aln \
	  lib/num/bvp_solve.aln \
	  lib/num/spectral_pde.aln \
	  lib/stats/bayes_nuts.aln; do \
	  "$(ALIEN_BIN)" --strict-types --caps none --check-only --lib-dir "$(STAGE_LIB)" --file "$$mod"; \
	done; \
	echo "[OK] All 15 representative domain modules type-checked cleanly."

test-runner: lib-stage
	@set -eu; \
	"$(ALIEN_RUN)" --lib-dir "$(STAGE_LIB)" tests/run_sci_tests.aln --self-test

test-smoke: lib-stage
	@set -eu; \
	ALIEN_BIN="$(ALIEN_BIN)" ALIEN_SCI_LIB_DIR="$(STAGE_LIB)" \
	  "$(ALIEN_RUN)" --lib-dir "$(STAGE_LIB)" tests/run_sci_tests.aln \
	  --alien "$(ALIEN_BIN)" --lib-dir "$(STAGE_LIB)" --opt "$(OPT_LEVEL)" --jobs "$(TEST_JOBS)" --smoke

test-fast: lib-stage
	@set -eu; \
	ALIEN_BIN="$(ALIEN_BIN)" ALIEN_SCI_LIB_DIR="$(STAGE_LIB)" \
	  "$(ALIEN_RUN)" --lib-dir "$(STAGE_LIB)" tests/run_sci_tests.aln \
	  --alien "$(ALIEN_BIN)" --lib-dir "$(STAGE_LIB)" --opt "$(OPT_LEVEL)" --jobs "$(TEST_JOBS)" --fast $(FILTER)

test: lib-stage
	@set -eu; \
	ALIEN_BIN="$(ALIEN_BIN)" ALIEN_SCI_LIB_DIR="$(STAGE_LIB)" \
	  "$(ALIEN_RUN)" --lib-dir "$(STAGE_LIB)" tests/run_sci_tests.aln \
	  --alien "$(ALIEN_BIN)" --lib-dir "$(STAGE_LIB)" --opt "$(OPT_LEVEL)" --jobs "$(TEST_JOBS)" $(FILTER)

ci: fmt-check test-runner check test-smoke test-fast
	@$(MAKE) test FILTER=smt_euf_proof_time

bench-list:
	@ls -1 bench | sort

bench-stage: lib-stage
	@set -eu; \
	if [ ! -x "$(ALIEN_BIN)" ] || [ ! -x "$(ALIEN_RUN)" ]; then \
	  echo "ERROR: ALIEN_BIN=$(ALIEN_BIN) and ALIEN_RUN=$(ALIEN_RUN) must be executable" >&2; \
	  exit 1; \
	fi; \
	if [ -z "$(SUITE)" ]; then \
	  echo "Usage: make bench SUITE=<name> (run 'make bench-list' to see all 112 suites)" >&2; \
	  exit 2; \
	fi; \
	if [ ! -d "bench/$(SUITE)" ]; then \
	  echo "ERROR: unknown benchmark suite 'bench/$(SUITE)'" >&2; \
	  exit 2; \
	fi; \
	IN_LINKS="$$(find "bench" -type l)"; \
	if [ -n "$$IN_LINKS" ]; then \
	  echo "ERROR: input symlinks rejected before staging $(BENCH_STAGE):" >&2; \
	  echo "$$IN_LINKS" >&2; \
	  exit 1; \
	fi; \
	rm -rf "$(BENCH_STAGE)"; \
	mkdir -p "$(BENCH_STAGE)/build" "$(BENCH_STAGE)/lib" "$(BENCH_STAGE)/bench"; \
	cp -R -P -f "$(STAGE_LIB)/." "$(BENCH_STAGE)/lib/"; \
	cp -R -P -f "bench/." "$(BENCH_STAGE)/bench/"; \
	cp -L "$(ALIEN_BIN)" "$(BENCH_STAGE)/build/alien"; \
	cp -L "$(ALIEN_RUN)" "$(BENCH_STAGE)/build/alien-run"; \
	chmod +x "$(BENCH_STAGE)/build/alien" "$(BENCH_STAGE)/build/alien-run"; \
	BIN_DIR="$$(dirname "$(ALIEN_BIN)")"; \
	for b in alien-compiler alien-runner alien-fmt alien-ir-verify; do \
	  if [ -e "$$BIN_DIR/$$b" ]; then \
	    cp -L "$$BIN_DIR/$$b" "$(BENCH_STAGE)/build/$$b"; \
	  elif [ -e "$(ALIEN_DIR)/build/$$b" ]; then \
	    cp -L "$(ALIEN_DIR)/build/$$b" "$(BENCH_STAGE)/build/$$b"; \
	  fi; \
	done; \
	LINKS="$$(find "$(BENCH_STAGE)" -type l)"; \
	if [ -n "$$LINKS" ]; then \
	  echo "ERROR: symlinks detected in $(BENCH_STAGE):" >&2; \
	  echo "$$LINKS" >&2; \
	  exit 1; \
	fi

bench: bench-stage
	@set -eu; \
	if [ -f "bench/$(SUITE)/run.aln" ]; then \
	  cd "$(BENCH_STAGE)" && \
	    ALIEN_BIN="$(abspath $(BENCH_STAGE)/build/alien)" \
	    ALIEN_RUN="$(abspath $(BENCH_STAGE)/build/alien-run)" \
	    ./build/alien-run --lib-dir lib "bench/$(SUITE)/run.aln" $(BENCH_ARGS); \
	else \
	  echo "Suite bench/$(SUITE) has no run.aln; see bench/$(SUITE)/README.md for reproduction steps."; \
	fi

fmt-check:
	@set -eu; \
	if [ ! -x "$(ALIEN_FMT)" ]; then \
	  echo "ERROR: ALIEN_FMT=$(ALIEN_FMT) not found" >&2; \
	  exit 1; \
	fi; \
	"$(ALIEN_FMT)" --check tests/run_sci_tests.aln

clean:
	rm -rf build
