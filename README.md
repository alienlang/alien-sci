# alien-sci

Scientific computing, engineering simulation, computational geometry, operations research, and specialized numerical, statistical, and time-series domain libraries for the [Alien programming language](https://github.com/alienlang/alien).

Extracted from [`alienlang/alien`](https://github.com/alienlang/alien) (source commit `2746c035ea`) with full commit history preserved, keeping the core `alienlang/alien` repository focused on the compiler, runtime, systems stdlib, ML/GPU stack, and core general-purpose math primitives.

## What Lives Here vs. Core `alienlang/alien`

- **Stays in [`alienlang/alien`](https://github.com/alienlang/alien):**
  - Compiler, toolchain, runtime, AlienOS, AlienWeb, AlienDB, AlienDW, AlienBrowser, AlienTouch, Alien-ML, and all Lean-verified checked wire/media/archive codecs (`lib/*_checked.aln`).
  - Core general-purpose numeric and statistical primitives: `num.linalg*`, `num.fft*`, `num.autodiff*`, `nlsq*`, `num.sparse` (`sparse`, `sparse_core`, `sparse_iter`), `num.rational*`, `num.decimal*`, core `num.ode*` and `num.interp*`, `num.simd_batch`, `stats.core`, `stats.dist`, `stats.hypothesis`, `stats.regression`, `stats.sample`, `stats.num`, `stats.trees*`, `optim*`, `f32_math`, `math_tabs`, `dsp*`, and `vision*`.
- **Lives in `alien-sci` (`422` pure-Alien library modules, `343` test & reference files, `112` multi-language benchmark suites):**
  - Pure, capability-free (`--strict-types --caps none`) scientific and engineering domain packages built on top of Alien's core numeric primitives.

## Quickstart

Clone and build [`alienlang/alien`](https://github.com/alienlang/alien) at the
commit SHA pinned in `ALIEN_REV` as a sibling directory (or point `ALIEN_DIR` /
`ALIEN_HOME` / `ALIEN_BIN` at your existing checkout):

```sh
git clone https://github.com/alienlang/alien.git ../alien
git -C ../alien checkout "$(tr -d ' \t\r\n' < ALIEN_REV)"
make -C ../alien bootstrap
NO_RENDER=1 make -C ../alien -j4 build/alien-compiler build/alien build/alien-run build/alien-fmt build/alien-test

# Install immutable trusted git hooks once per clone/worktree and run checks:
make ALIEN_DIR=../alien install-hooks
make ALIEN_DIR=../alien check
make ALIEN_DIR=../alien test-smoke
```

Because Alien's `--lib-dir` takes one symlink-free directory root, `make lib-stage` creates `build/lib/` by copying `$(ALIEN_DIR)/lib` and overlaying `alien-sci`'s `lib/` as regular files. You can then compile any Alien program that imports both core and `alien-sci` modules:

```sh
make ALIEN_DIR=../alien lib-stage
../alien/build/alien -O2 --strict-types --caps none --lib-dir build/lib \
  --file tests/stdlib/sci/cfd_test.aln --bin /tmp/cfd_test
/tmp/cfd_test --call main
```

### Test and Benchmark Commands

- `make install-hooks`: atomically install immutable trusted `.githooks/{pre-commit,pre-push}` and the 5-binary Alien toolchain snapshot under `<git-common-dir>/alien-trusted-hooks.d/v-<sha256-16>` and configure `core.hooksPath`.
- `make gate-check`: run the Pure-Alien pre-push gate self-test, staged/HEAD hygiene checks (`tools/scripts/check_pre_push.aln`), and `alien-fmt --check` on all tracked `.aln`/`.als` files.
- `make typecheck`: strict type-check (`--strict-types --caps none --check-only`) of 15 representative modules spanning all 10 domains.
- `make check`: run `gate-check` and `typecheck`.
- `make test-runner`: run the deterministic 20-case classifier self-test suite for `tests/run_sci_tests.aln`.
- `make test-smoke`: compile and run 20 curated cross-domain oracle suites in parallel (`TEST_JOBS=8` by default).
- `make test-fast`: run all core oracle suites (skipping long `*_edge_test.aln`, `*_scale_test.aln`, and `*_hostile_test.aln` stress files).
- `make test` (or `make test FILTER=orbital`): run the full 335-suite test matrix (including `tests/stdlib/optim/smt_euf_proof_time.aln`) or a filtered subset.
- `make ci`: run the fail-closed CI gate (`fmt-check`, `test-runner`, `check`, `test-smoke`, `test-fast`, and `FILTER=smt_euf_proof_time`).
- `make bench-list` / `make bench SUITE=quantum` (or `SUITE=delaunay`, `SUITE=cfd`, `BENCH_ARGS="--rounds 1"`): list or run any of the 112 multi-language benchmark suites under `bench/` inside a clean symlink-free `build/bench-stage/` workspace (staging all `lib/`, `bench/`, and dereferenced `ALIEN_BIN`/`ALIEN_RUN` binaries, failing closed if any symlink enters `build/lib/` or `build/bench-stage/`).
- Active GitHub Actions workflows: [`.github/workflows/pre-push-gate.yml`](.github/workflows/pre-push-gate.yml) (trusted-base `pull_request_target` Pure-Alien gate, mirrored byte-identically at `tools/ci/pre-push-gate.yml`) and [`.github/workflows/ci.yml`](.github/workflows/ci.yml) (checks out `alienlang/alien` at `ALIEN_REV`, installs trusted hooks, runs `make ci` including `make check`, asserts zero symlinks under `build/bench-stage/`, and runs `make bench SUITE=quantum`).

## Domain Catalog

- **Physics, Mechanics, Fluids, Thermo, Materials, Acoustics, Optics & Quantum (`lib/`):**
  - Acoustics (`acoust_*`), aerodynamics & VLM (`aero_*`), boundary element methods & H-matrices (`bem_*`), CFD LBM & Navier-Stokes (`cfd*`), combustion equilibrium (`combust_*`), composite laminates & fracture (`comp_*`), crystallography & XRD (`cryst_*`), electromagnetic & acoustic FDTD (`fdtd_*`), 2D/3D finite elements (`fem*`), flight dynamics (`flight_*`), fast marching & level sets (`fmm_*`), compressible Euler FVM (`fvm_*`), heat transfer (`heat_*`), continuum material models (`mat_*`), molecular dynamics & thermodynamics (`md_*`, `thermo_eos`), N-body & FMM (`nbody*`), ray & wave optics (`optics_*`, `num/sharm_*`), 2D/3D rigid-body physics (`physics2d*`, `physics3d_*`), plasma & MHD (`plasma_*`), process engineering (`proc_*`), quantum statevector/stabilizer/density-matrix simulation (`quantum_*`), polymer rheology (`rheo_*`), SPH fluids & XPBD soft bodies (`sph_*`, `xpbd_soft`), structural frames & buckling (`struct_*`), Radon tomography (`tomo_*`), turbomachinery (`turbo_*`), mechanical vibration & rotordynamics (`vib_*`), wavelets (`wavelet_*`), parametric spectral analysis & ICA (`sig_*`, `stats/ica`), and CIE/CAM16 colorimetry (`color_*`).
- **Chemistry, Bioinformatics & Physiology (`lib/`):**
  - Sequence codecs & alignment (`bio_*`), chemical stoichiometry, kinetics & equilibrium (`chem_*`), and PK/PD, hemodynamic & neurophysiology models (`physio_*`).
- **Earth Sciences, Geodesy, Atmosphere, Ocean, Astronomy & Cosmology (`lib/`):**
  - Astronomy coordinates, time & ephemeris (`astro_*`), atmospheric thermodynamics & radiation (`atmo_*`), cosmology & stellar structure (`cosmo_*`), GIS geometry & geodesy (`geo*`), geotechnical engineering (`geotech_*`), pressurized hydraulics & aquifers (`hydro_*`), ocean waves & offshore structures (`ocean_*`), orbital mechanics (`orbit_*`), seismic raytracing & dispersion (`seis_*`), and underwater sonar (`sonar_*`).
- **Electrical Engineering, Circuits, Semiconductors, Power & RF (`lib/`):**
  - Channel coding LDPC/RS/Viterbi (`ecc_*`), electrochemistry & Li-ion battery SPM (`echem_*`), power electronics & motors (`pelec_*`), power-grid flow, fault & OPF (`power_*`), photovoltaic modeling (`pv_*`), RF networks & arrays (`rf_*`), 1D silicon TCAD (`semi_*`), and SPICE MNA DC/AC/transient simulation (`spice_*`).
- **Robotics, SLAM, Control, GNSS & Multiple-View Geometry (`lib/`):**
  - State-space, LQR/LQG & MPC control (`control_*`), civil GPS/INS navigation (`gnss_*`), motion planning RRT & Dubins/trajectories (`mplan_*`), multiple-view geometry & bundle adjustment (`mvg_*`), rigid-body kinematics & dynamics (`robo_*`), and filter/graph SLAM (`slam*`).
- **Computational Geometry & Meshes (`lib/`):**
  - BVH & raytracing (`bvh*`, `raytrace*`), discrete differential geometry (`ddg_*`), 2D Delaunay & Voronoi (`delaunay_*`), 3D geometry & SDF/QEM (`geom3d_*`), GJK collision (`gjk`), 3D Quickhull & tetrahedralization (`hull3d_*`), triangle meshes & OBJ/PLY/STL (`mesh*`), NURBS curves & surfaces (`nurbs_*`), point clouds & ICP (`pcloud_*`), exact 2D polygon booleans & offsetting (`poly2d_*`), R-trees & spatial booleans (`rtree`, `spatial*`).
- **Operations Research & Formal Solvers (`lib/`):**
  - Linear assignment & combinatorial optimization (`assign*`, `combopt_limits`, `flow*`), conic/SOCP optimization (`cone*`), finite-domain constraint programming (`cp*`), global derivative-free optimization CMA-ES/DE/DIRECT (`gopt_*`), exact & branch-and-cut MILP (`milp*`), exact max-flow/min-cost/matching (`netflow_*`), nonlinear programming IPM/SQP (`nlp_*`), optimal transport EMD/Sinkhorn (`ot*`), proximal FISTA/PDHG solvers (`prox_*`), CDCL/MaxSAT/DLX SAT (`sat*`), semidefinite programming (`sdp_*`), and EUF/LRA SMT (`smt*`).
- **Finance, Econometrics, Epidemiology, Queueing & Time Series (`lib/series/`):**
  - Causal econometrics & panel models (`econ_*`), compartmental & renewal epidemiology (`epi_*`), Kalman & nonlinear UKF/PF/IMM filters (`kalman*`, `nfilt_*`), quantitative finance & derivatives (`quant*`), queueing theory & reliability (`queue_*`), state-space models (`ssm_*`), stochastic SDEs & Gillespie SSA (`stoch*`), system identification DMD/SINDy (`sysid_*`), and ARIMA/GARCH/VAR/ETS/PELT time series (`timeseries*`, `tsa_*`).
- **Specialized Numerical Methods (`lib/num/`):**
  - Collocation BVP (`bvp_*`), symbolic CAS & Groebner bases (`cas*`), Chebyshev spectral ops & polynomial roots (`cheb*`, `poly_roots`), RBF interpolation (`interp_rbf`), geometric & algebraic multigrid (`multigrid*`), number theory (`ntheory_*`), finite-difference PDEs (`pde_fd`), N-D & oscillatory quadrature (`quad_*`), spherical harmonics (`sharm_*`), Sobol sequences (`sobol`), direct sparse Cholesky/LU/AMD & Lanczos eigen (`sparse_amd`, `sparse_direct*`, `sparse_eigen`), real special functions (`specfn_*`), Fourier spectral PDEs (`spectral_*`), stiff BDF/Radau/DAE integrators (`stiff_*`), and tensor-train/Tucker decompositions (`tensor_*`).
- **Specialized Bayesian, Graphical & Survival Statistics (`lib/stats/`):**
  - NUTS/ADVI/SMC Bayesian inference & Bayesian networks (`bayes_*`), HMMs & MCMC (`hmm*`, `mcmc*`, `prob_limits`), copulas, EVT & multivariate normal (`dist_copula`, `dist_evt`, `dist_mvn`), Gaussian processes & Bayesian optimization (`gp_*`), manifold learning MDS/t-SNE/spectral (`manifold_*`), probabilistic graphical models & CRFs (`pgm_*`), and Cox/KM/AFT survival analysis (`survival_*`).

## License and Attribution Notices

Dual-licensed under `MIT OR Apache-2.0`, identical to [`alienlang/alien`](https://github.com/alienlang/alien):

- [`LICENSE-MIT`](LICENSE-MIT)
- [`LICENSE-APACHE`](LICENSE-APACHE)

Third-party numerical and scientific table attributions preserved under `lib/`:

- [`lib/FDLIBM-NOTICE.txt`](lib/FDLIBM-NOTICE.txt) (FDLIBM / SunPro)
- [`lib/ASTRO-NOTICES.md`](lib/ASTRO-NOTICES.md) (ERFA BSD-3-Clause, Meeus MIT)
- [`lib/GEODESY-LICENSE.txt`](lib/GEODESY-LICENSE.txt) (GeographicLib, MIT)
- [`lib/color_spectral.NOTICE`](lib/color_spectral.NOTICE) (Colour, BSD-3-Clause)
