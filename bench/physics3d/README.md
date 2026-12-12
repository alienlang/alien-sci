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

- **C vs Rust baseline disclosure:** [`emit_refs.py`](emit_refs.py) transpiles the same scalar [`scene.py`](scene.py) AST into standalone C (`-O3 -march=native -ffp-contract=off`), Rust (`-O -C target-cpu=native`), Go, and JavaScript. Because the generated C arm uses unannotated `Body *`/`Contact *` pointers (no `restrict`) with `-ffp-contract=off` while Rust's `&mut [Body]`/`&mut [Contact]` carry LLVM `noalias` and allow LLVM SROA and FMA contraction on `#[derive(Clone, Copy)]` structs, Rust (`31.72 / 60.42 / 11.54 ms`) runs ~2.3x-3.5x faster than the generated C arm (`111.7 / 140.17 / 31.79 ms`) on identical source logic.
- **`pyramid`, `grains`, `chain` (Active WIP vs Rust; Alien beats GCC `-O3` by 1.7x-2.0x on all 3):** Latest pinned CPU-32 medians ([`results.json`](results.json)): `pyramid` `54.98 ms` (down from `61.41 ms`) vs C `111.7 ms` / Rust `31.72 ms`; `grains` `73.57 ms` (down from `81.18 ms`) vs C `140.17 ms` / Rust `60.42 ms`; `chain` `18.83 ms` (down from `19.96 ms`) vs C `31.79 ms` / Rust `11.54 ms`. In `lib/physics3d_collide.aln` and `lib/physics3d_world.aln`, `clip-side-loop` and `face-witnesses-ws` now keep <=4 f64 params via workspace slots (zero float-param boxing) and `pgs-contacts-vel` factors `dna`/`dnb`/`dua`/`dva`/`dub`/`dvb` scalars. Remaining compiler gap vs Rust verified in `objdump` is XMM register spilling (295 `%rbp` spills in `pgs-contacts-vel.lambda45`) plus `q/V3` struct SROA/unboxing and FMA/BCE passes.
