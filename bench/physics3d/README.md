# 3D rigid-body dynamics comparison

From the repository root, after `make compiler tools`, put `build/` on `PATH` and run `./bench/physics3d/run.aln --out-json bench/physics3d/results.json CPU [REPS]` on an idle, allowed logical CPU. It defaults to six repetitions and rotates the six arms within each scene. Times are process wall times, including startup and the final checksum; code generation, builds and sanitizer runs are untimed. The harness prints uptime before and after sampling and rejects every incorrect sample. Checked-in pinned measurements live in [`results.json`](results.json).

- **Eight-row box pyramid on a plane:**
  - **Dynamic bodies:** 36
  - **Steps:** 150
  - **Final position checksum : KE : PE:** `879163110:1000000000:2000509440`
- **Spheres settling in a five-plane container:**
  - **Dynamic bodies:** 192
  - **Steps:** 150
  - **Final position checksum : KE : PE:** `1421539921:1008628431:2362668429`
- **Ball-joint chain (32 bodies including one fixed end):**
  - **Dynamic bodies:** 31
  - **Steps:** 400
  - **Final position checksum : KE : PE:** `942638824:1113924417:3121807526`

Every arm uses the same initial order, `1/120` s steps, gravity, and eight sequential-impulse passes plus a warm start. The box fixture exercises sorted SAP, the 15-axis OBB test, clipped face manifolds and split contact correction. The sphere fixture exercises particle and wall contacts with circular Coulomb friction. The chain has 31 noncentral ball joints. The checksum folds all center coordinates in body-index order and checks kinetic and potential energy separately, each quantized toward zero to millionths and offset by one billion.

The Alien arm runs the public pure world API. The other arms are equivalent **fixture references**, not Bullet or Rapier benchmarks or general-purpose engines. [`scene.py`](scene.py) is the scalar reference, with NumPy used for checksum quantization. [`emit_refs.py`](emit_refs.py) emits independent, standalone C, Rust, Go and JavaScript programs in temporary scratch from that same scalar reference. No arm calls another language at runtime. The references use fixed scratch buffers and only implement the collision pairs these fixtures exercise; the Alien engine validates its inputs and returns persistent world values.

The runner requires GNU/Linux `taskset`, GNU-compatible `timeout`, Python with NumPy, a C11 compiler, a compiler with working address, undefined-behavior and leak sanitizers, Rust, Go 1.21 or later, and Node. Set `ALIEN_CC`/`ALIEN_GCC`/`CC` for the timed C compiler and `ALIEN_SANITIZER_CC` if its sanitizer runtime is unavailable. `ALIEN_PYTHON_BIN`, `ALIEN_NODE_BIN`, `ALIEN_RUSTC`, `ALIEN_GO`, and `ALIEN_OUT_JSON` select interpreters, toolchains, and JSON output; measured runs use the actual executables, not launch wrappers. `TMPDIR` selects the scratch parent.

## Baseline Disclosure & Open Compiler Optimization Opportunities (Active WIP)

- **C vs Rust baseline disclosure:** [`emit_refs.py`](emit_refs.py) transpiles the same scalar [`scene.py`](scene.py) AST into standalone C (`-O3 -march=native -ffp-contract=off`), Rust (`-O -C target-cpu=native`), Go, and JavaScript. Because the generated C arm uses unannotated `Body *`/`Contact *` pointers (no `restrict`) with `-ffp-contract=off` while Rust's `&mut [Body]`/`&mut [Contact]` carry LLVM `noalias` and allow LLVM SROA and FMA contraction on `#[derive(Clone, Copy)]` structs, Rust (`33.52 / 63.19 / 11.27 ms`) runs ~2.3x-3.5x faster than the generated C arm (`116.29 / 146.82 / 32.60 ms`) on identical source logic.
- **`pyramid`, `grains`, `chain` (Active WIP vs Rust; Alien beats GCC `-O3` by 1.82x-1.91x and Go by 2.71x-2.88x on all 3):** Latest pinned CPU-0 medians ([`results.json`](results.json), 5 rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean): `pyramid` `63.98 ms` vs C `116.29 ms` / Rust `33.52 ms` / Go `173.07 ms`; `grains` `76.91 ms` (down from `80.47 ms` baseline) vs C `146.82 ms` / Rust `63.19 ms` / Go `213.30 ms`; `chain` `17.11 ms` (down from `19.76 ms` baseline) vs C `32.60 ms` / Rust `11.27 ms` / Go `49.23 ms`. In `lib/physics3d_world.aln`, 6-GPR zero-TLS-spill `sap-finite-flat` (merging check budget into `jstop` and packing `afix` into `ia-enc`), rotation-free isotropic `rk4-rot-iso` + `write-tensor-bst` fast paths for spheres (`ix == iy == iz`), and hoisted `dt6 = dt / 6.0` preserved exact checksums across all 3 scenes and `physics3d_review` SHA-256 parity. Remaining compiler gap vs Rust verified in `objdump` is XMM register spilling (`pgs-contacts-vel` and `sat-scan`) plus `q/V3` struct SROA/unboxing.
