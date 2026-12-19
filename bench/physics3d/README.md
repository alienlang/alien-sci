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
- **2/3 decisive `#1` + 1 within-3% near-tie (`pyramid`):** Latest pinned CPU-4 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean; all compiled and Python arms `med/min <= 1.078`, max Alien `1.071`, Node `grains` `1.233` disclosed; `1.34x` suite geomean vs best native / `3.71x` vs C):
  - `chain` (**`10.13 ms` `#1` overall**): beats Rust `12.06 ms` (**1.19x**), C `32.38 ms` (**3.20x**), Go `46.70 ms` (**4.61x**), Node `292.10 ms` (**28.85x**), and Python/NumPy `3,278.40 ms` (**323.76x**).
  - `grains` (**`29.44 ms` `#1` overall**): beats Rust `60.09 ms` (**2.04x**), C `138.55 ms` (**4.71x**), Go `193.24 ms` (**6.56x**), Node `885.90 ms` (**30.09x**), and Python/NumPy `13,613.53 ms` (**462.44x**).
  - `pyramid` (**`32.16 ms`, within-3% near-tie vs Rust `31.61 ms`**): `+1.8%` median delta with overlapping sample ranges (Alien `31.59..94.56 ms` vs Rust `31.06..33.11 ms`); decisively beats C `109.36 ms` (**3.40x**), Go `154.13 ms` (**4.79x**), Node `659.22 ms` (**20.49x**), and Python/NumPy `10,055.81 ms` (**312.63x**).
