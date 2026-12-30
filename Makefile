# Makefile for alien-sci (Scientific & Engineering Libraries for the Alien Language)
#
# Point ALIEN_DIR (or ALIEN_HOME) at a built checkout of https://github.com/alienlang/alien
# matching ALIEN_REV so build/lib merges Alien's core standard library with alien-sci's
# scientific modules and install-hooks snapshots the trusted 5-binary Alien toolchain.

ALIEN_DIR ?= $(if $(ALIEN_HOME),$(ALIEN_HOME),../alien)
ALIEN_BIN_DIR := $(ALIEN_DIR)/build
ALIEN_LIB_DIR := $(ALIEN_DIR)/lib
ALIEN_BIN ?= $(ALIEN_BIN_DIR)/alien
ALIEN_RUN ?= $(ALIEN_BIN_DIR)/alien-run
ALIEN_FMT ?= $(ALIEN_BIN_DIR)/alien-fmt
CHECK_HEAD ?= HEAD

STAGE_LIB := build/lib
BENCH_STAGE := build/bench-stage
TEST_JOBS ?= 8
OPT_LEVEL ?= -O2
SUITE ?=
BENCH_ARGS ?=
FILTER ?=

.PHONY: help install-hooks lib-stage bench-stage gate-check typecheck check test-runner test-smoke test-fast test ci bench bench-list fmt-check bigo-ratchet clean

help:
	@printf '%s\n' \
	  'alien-sci targets (set ALIEN_DIR or ALIEN_HOME to your alienlang/alien checkout at ALIEN_REV):' \
	  '  make install-hooks      Install immutable trusted git hooks + 5-binary Alien toolchain snapshot' \
	  '  make lib-stage          Merge $$(ALIEN_DIR)/lib and ./lib into build/lib (regular files, fails closed on symlinks)' \
	  '  make gate-check         Run Pure-Alien pre-push gate self-test, staged/HEAD checks, and alien-fmt --check' \
	  '  make typecheck          Strict type-check 15 representative modules across all 10 domains (--strict-types --caps none)' \
	  '  make check              Run gate-check and typecheck' \
	  '  make test-runner        Run deterministic self-tests for tests/run_sci_tests.aln output classification' \
	  '  make test-smoke         Compile and run the 20-suite cross-domain smoke set' \
	  '  make test-fast          Compile and run all core suites (skips *_edge/*_scale/*_hostile stress suites)' \
	  '  make test               Compile and run the full alien-sci test suite (FILTER=<substr> optional)' \
	  '  make ci                 Run fmt-check, test-runner, check, test-smoke, test-fast, and smt_euf_proof_time' \
	  '  make bench-list         List all 112 benchmark suites under bench/' \
	  '  make bench SUITE=<name> Run a single benchmark suite (e.g. make bench SUITE=cfd)' \
	  '  make fmt-check          Verify alien-fmt formatting across tests/run_sci_tests.aln' \
	  '  make bigo-ratchet       Count lib/ + tests/ quadratic traps vs pinned 40/17/0 baselines (run from repo root)' \
	  '  make clean              Remove build/ staging directory'

# Atomically install immutable trusted hooks, all 5 Alien toolchain binaries, Alien lib/,
# and tools/scripts/ into <git-common-dir>/alien-trusted-hooks.d/v-<sha256-16>, verify
# check_pre_push.aln --self-test from the snapshot, and point core.hooksPath at it.
install-hooks:
	@set -eu; \
	if command -v sha256sum >/dev/null 2>&1; then \
	  SHA_CMD="sha256sum"; \
	  SHA_CHK="sha256sum -c --status"; \
	elif command -v shasum >/dev/null 2>&1; then \
	  SHA_CMD="shasum -a 256"; \
	  SHA_CHK="shasum -a 256 -c -s"; \
	else \
	  echo "install-hooks: neither sha256sum nor shasum found (fail-closed)" >&2; \
	  exit 1; \
	fi; \
	for bin in alien alien-compiler alien-fmt alien-run alien-test; do \
	  if [ ! -x "$(ALIEN_BIN_DIR)/$$bin" ]; then \
	    echo "install-hooks: missing $(ALIEN_BIN_DIR)/$$bin (set ALIEN_DIR or build Alien toolchain)" >&2; \
	    exit 1; \
	  fi; \
	done; \
	if [ ! -d "$(ALIEN_LIB_DIR)" ]; then \
	  echo "install-hooks: missing $(ALIEN_LIB_DIR) (set ALIEN_DIR to your alien checkout)" >&2; \
	  exit 1; \
	fi; \
	CDIR=$$(cd "$$(git -c core.hooksPath=/dev/null rev-parse --git-common-dir)" && pwd -P); \
	VROOT="$$CDIR/alien-trusted-hooks.d"; \
	mkdir -p "$$VROOT"; \
	STAGE=$$(mktemp -d "$$VROOT/stage-XXXXXXXX"); \
	INV_TMP=$$(mktemp -d "$${TMPDIR:-/tmp}/install-hooks-inv-XXXXXX"); \
	cleanup() { \
	  if [ -n "$$STAGE" ] && [ -d "$$STAGE" ]; then \
	    chmod -R u+w "$$STAGE" 2>/dev/null || true; \
	    rm -rf "$$STAGE"; \
	    STAGE=""; \
	  fi; \
	  if [ -n "$$INV_TMP" ] && [ -d "$$INV_TMP" ]; then rm -rf "$$INV_TMP"; INV_TMP=""; fi; \
	}; \
	on_sig() { cleanup; exit 130; }; \
	trap 'cleanup' EXIT; \
	trap 'on_sig' HUP INT TERM; \
	mkdir -p "$$STAGE/tools"; \
	cp -f .githooks/pre-commit "$$STAGE/pre-commit"; \
	cp -f .githooks/pre-push "$$STAGE/pre-push"; \
	for bin in alien alien-compiler alien-fmt alien-run alien-test; do \
	  cp -f "$(ALIEN_BIN_DIR)/$$bin" "$$STAGE/$$bin"; \
	done; \
	cp -R "$(ALIEN_LIB_DIR)" "$$STAGE/lib"; \
	cp -R tools/scripts "$$STAGE/tools/scripts"; \
	find "$$STAGE" ! -type f ! -type d > "$$INV_TMP/stage.bad"; \
	if [ -s "$$INV_TMP/stage.bad" ]; then \
	  echo "install-hooks: symlinks or special files forbidden inside snapshot (fail-closed)" >&2; \
	  exit 1; \
	fi; \
	chmod 0755 "$$STAGE/pre-commit" "$$STAGE/pre-push" "$$STAGE/alien" "$$STAGE/alien-compiler" \
	  "$$STAGE/alien-fmt" "$$STAGE/alien-run" "$$STAGE/alien-test" "$$STAGE/tools/scripts/check_pre_push.aln"; \
	PATH="/usr/bin:/bin" "$$STAGE/alien-run" --lib-dir "$$STAGE/lib" \
	  "$$STAGE/tools/scripts/check_pre_push.aln" --self-test >/dev/null; \
	(cd "$$STAGE" && LC_ALL=C find . ! -name . -print0 > "$$INV_TMP/stage.all.nul"); \
	tr '\n' '\001' < "$$INV_TMP/stage.all.nul" | tr '\0' '\n' > "$$INV_TMP/stage.all.raw"; \
	if grep -q "$$(printf '\001')" "$$INV_TMP/stage.all.raw" 2>/dev/null; then \
	  echo "install-hooks: newline forbidden in snapshot path (fail-closed)" >&2; \
	  exit 1; \
	fi; \
	(cd "$$STAGE" && LC_ALL=C find lib tools/scripts -type f -print0 > "$$INV_TMP/sub.nul"); \
	{ printf '%s\n' pre-commit pre-push alien alien-compiler alien-fmt alien-run alien-test; \
	  tr '\0' '\n' < "$$INV_TMP/sub.nul"; } | LC_ALL=C sort > "$$INV_TMP/all.sorted"; \
	(cd "$$STAGE" && tr '\n' '\0' < "$$INV_TMP/all.sorted" | xargs -0 $$SHA_CMD > .hook-manifest.sha256); \
	HASH16=$$($$SHA_CMD "$$STAGE/.hook-manifest.sha256" | awk '{print substr($$1, 1, 16)}'); \
	find "$$STAGE/lib" "$$STAGE/tools/scripts" -type f -exec chmod 0444 {} +; \
	chmod 0555 "$$STAGE/pre-commit" "$$STAGE/pre-push" "$$STAGE/alien" "$$STAGE/alien-compiler" \
	  "$$STAGE/alien-fmt" "$$STAGE/alien-run" "$$STAGE/alien-test" "$$STAGE/tools/scripts/check_pre_push.aln"; \
	chmod 0444 "$$STAGE/.hook-manifest.sha256"; \
	chmod -R a-w "$$STAGE"; \
	VDIR="$$VROOT/v-$$HASH16"; \
	SBASE=$$(basename "$$STAGE"); \
	verify_vdir() { \
	  d="$$1"; \
	  [ -s "$$d/.hook-manifest.sha256" ] || return 1; \
	  find "$$d" ! -type f ! -type d > "$$INV_TMP/chk.bad" || return 1; \
	  [ ! -s "$$INV_TMP/chk.bad" ] || return 1; \
	  cmp -s "$$STAGE/.hook-manifest.sha256" "$$d/.hook-manifest.sha256" || return 1; \
	  (cd "$$d" && LC_ALL=C find . ! -name . -print0 > "$$INV_TMP/chk.all.nul") || return 1; \
	  tr '\n' '\001' < "$$INV_TMP/chk.all.nul" | tr '\0' '\n' > "$$INV_TMP/chk.all.raw"; \
	  if grep -q "$$(printf '\001')" "$$INV_TMP/chk.all.raw" 2>/dev/null; then return 1; fi; \
	  (cd "$$d" && LC_ALL=C find . -type f ! -path './.hook-manifest.sha256' -print0 > "$$INV_TMP/chk.nul") || return 1; \
	  tr '\0' '\n' < "$$INV_TMP/chk.nul" | sed 's|^\./||' | LC_ALL=C sort > "$$INV_TMP/chk.actual"; \
	  awk '{sub(/^[^[:space:]]+[[:space:]]+\*?/, ""); print}' "$$d/.hook-manifest.sha256" | LC_ALL=C sort > "$$INV_TMP/chk.expect"; \
	  cmp -s "$$INV_TMP/chk.actual" "$$INV_TMP/chk.expect" || return 1; \
	  (cd "$$d" && $$SHA_CHK .hook-manifest.sha256); \
	}; \
	if ! verify_vdir "$$STAGE"; then \
	  echo "install-hooks: freshly staged snapshot failed pre-publish inventory/manifest check (fail-closed)" >&2; \
	  exit 1; \
	fi; \
	if [ -d "$$VDIR" ]; then \
	  if verify_vdir "$$VDIR"; then \
	    cleanup; \
	  else \
	    echo "install-hooks: existing snapshot $$VDIR failed integrity check (fail-closed); recover with: chmod -R u+w '$$VDIR' && rm -rf '$$VDIR' && make ALIEN_DIR=<path-to-alien> install-hooks" >&2; \
	    exit 1; \
	  fi; \
	else \
	  if mv -T "$$STAGE" "$$VDIR" 2>/dev/null; then \
	    STAGE=""; \
	  elif [ ! -d "$$VDIR" ] && mv "$$STAGE" "$$VDIR" 2>/dev/null && [ ! -e "$$VDIR/$$SBASE" ]; then \
	    STAGE=""; \
	  elif [ -d "$$VDIR" ] && verify_vdir "$$VDIR"; then \
	    cleanup; \
	  else \
	    echo "install-hooks: failed to atomically publish snapshot $$VDIR" >&2; \
	    exit 1; \
	  fi; \
	fi; \
	set_cfg() { \
	  scope="$$1"; \
	  n=0; \
	  until git config "$$scope" core.hooksPath "$$VDIR" 2>/dev/null; do \
	    n=$$((n + 1)); \
	    if [ "$$n" -ge 40 ]; then git config "$$scope" core.hooksPath "$$VDIR"; fi; \
	    sleep 0.05; \
	  done; \
	}; \
	set_cfg --local; \
	SCOPE=""; \
	if [ "$$(git config --bool --get extensions.worktreeConfig 2>/dev/null || echo false)" = "true" ]; then \
	  set_cfg --worktree; \
	  SCOPE=" (worktree + local config)"; \
	fi; \
	EFF=$$(git config --includes --get core.hooksPath 2>/dev/null || true); \
	if [ "$$EFF" != "$$VDIR" ]; then \
	  echo "install-hooks: effective core.hooksPath ('$$EFF') != '$$VDIR'; inspect 'git config --show-origin --includes --get-all core.hooksPath'" >&2; \
	  exit 1; \
	fi; \
	echo "[OK] Installed and verified trusted hooks + 5-binary toolchain in $$VDIR$$SCOPE"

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

# Run the Pure-Alien gate self-test, staged/HEAD gate check, and alien-fmt --check on tracked .aln/.als files.
gate-check:
	@set -eu; \
	if [ ! -x "$(ALIEN_RUN)" ] || [ ! -x "$(ALIEN_FMT)" ]; then \
	  echo "check: missing $(ALIEN_RUN) or $(ALIEN_FMT) (set ALIEN_DIR to your alien checkout)" >&2; \
	  exit 1; \
	fi; \
	ALIEN_TRUSTED_FMT="$(ALIEN_FMT)" "$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_pre_push.aln --self-test; \
	"$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_bigo_ratchet.aln --self-test; \
	TREF=$$(git -c core.hooksPath=/dev/null show-ref --verify --hash refs/remotes/origin/main 2>/dev/null || true); \
	if [ -n "$$TREF" ]; then \
	  ALIEN_TRUSTED_FMT="$(ALIEN_FMT)" "$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_pre_push.aln --staged --trusted-ref "$$TREF"; \
	  HEAD_SHA=$$(git -c core.hooksPath=/dev/null rev-parse --verify --end-of-options "$(CHECK_HEAD)^{commit}") || { \
	    echo "check: cannot resolve CHECK_HEAD='$(CHECK_HEAD)' to a commit (fail-closed)" >&2; \
	    exit 1; \
	  }; \
	  if [ "$$HEAD_SHA" != "$$TREF" ]; then \
	    ALIEN_TRUSTED_FMT="$(ALIEN_FMT)" "$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_pre_push.aln \
	      --base "$$TREF" --head "$$HEAD_SHA" --trusted-ref "$$TREF" --skip-review-trailer; \
	  fi; \
	elif git -c core.hooksPath=/dev/null rev-parse --verify HEAD >/dev/null 2>&1; then \
	  ALIEN_TRUSTED_FMT="$(ALIEN_FMT)" "$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_pre_push.aln --staged --bootstrap; \
	fi; \
	git -c core.hooksPath=/dev/null ls-files -z ':(icase)*.aln' ':(icase)*.als' | \
	  xargs -0 sh -c 'fmt="$$1"; shift; if [ "$$#" -gt 0 ]; then "$$fmt" --check -- "$$@"; fi' _ "$(ALIEN_FMT)"

typecheck: lib-stage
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

check: gate-check typecheck

test-runner: lib-stage
	@set -eu; \
	"$(ALIEN_RUN)" --lib-dir "$(STAGE_LIB)" tests/run_sci_tests.aln --self-test

bigo-ratchet:
	@set -eu; \
	"$(ALIEN_RUN)" --lib-dir "$(ALIEN_LIB_DIR)" tools/scripts/check_bigo_ratchet.aln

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

ci: fmt-check test-runner check bigo-ratchet test-smoke test-fast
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
