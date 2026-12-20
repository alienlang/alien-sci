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

## Baseline Disclosure & Verified Results

- **C vs Rust baseline disclosure:** [`emit_refs.py`](emit_refs.py) transpiles the same scalar [`scene.py`](scene.py) AST into standalone C (`-O3 -march=native -ffp-contract=off`), Rust (`-O -C target-cpu=native`), Go, and JavaScript. Because the generated C arm uses unannotated `Body *`/`Contact *` pointers (no `restrict`) with `-ffp-contract=off` while Rust's `&mut [Body]`/`&mut [Contact]` carry LLVM `noalias` and allow LLVM SROA and FMA contraction on `#[derive(Clone, Copy)]` structs, Rust (`30.29 / 58.66 / 10.46 ms`) runs `2.34x-3.54x` faster than the generated C arm (`107.33 / 137.48 / 30.82 ms`) on identical source logic.
- **3/3 `#1` clean sweep (`pyramid`, `grains`, `chain`):** Latest pinned CPU-134 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean; all compiled and Python arms `med/min <= 1.100`, max Alien `1.070`, Node `grains` `1.156` disclosed; `1.37x` suite geomean vs best native / `3.77x` vs C):
  - `chain` (**`10.12 ms` `#1` overall**): beats Rust `12.12 ms` (**1.20x**), C `32.93 ms` (**3.25x**), Go `46.46 ms` (**4.59x**), Node `280.00 ms` (**27.66x**), and Python/NumPy `3,268.21 ms` (**322.81x**).
  - `grains` (**`29.21 ms` `#1` overall**): beats Rust `61.29 ms` (**2.10x**), C `137.85 ms` (**4.72x**), Go `193.89 ms` (**6.64x**), Node `872.57 ms` (**29.87x**), and Python/NumPy `13,430.50 ms` (**459.80x**).
  - `pyramid` (**`31.19 ms` `#1` overall**): beats Rust `31.64 ms` (**1.01x**; sample ranges `30.74..33.02` vs `31.50..33.47 ms`), C `108.70 ms` (**3.49x**), Go `155.63 ms` (**4.99x**), Node `667.27 ms` (**21.40x**), and Python/NumPy `9,950.93 ms` (**319.07x**).
