"""Build and compare the six native/interpreted geodesy arms.

The Alien entry point is run.aln. Python is used here for the baseline build
matrix, immutable upstream archive verification and binary fixture generation.
"""

import argparse
import array
import hashlib
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile

from render_kernels import Kernel

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parent.parent
MODES = ("inverse", "utm", "ecef")
FLAGS = ["-O3", "-march=native", "-ffp-contract=fast", "-std=c11"]
RUST_FLAGS = ["--edition=2021", "-C", "opt-level=3", "-C", "target-cpu=native"]
ASSETS = {
    "geodesic.c": ("https://raw.githubusercontent.com/OSGeo/PROJ/9.5.1/src/geodesic.c",
                   "4f69709e0ac40d3855c00eedf451fe9414d93bc1abdb17b2758e9ad676bd8b07"),
    "geodesic.h": ("https://raw.githubusercontent.com/OSGeo/PROJ/9.5.1/src/geodesic.h",
                   "8932869f21181e0409ce8a2a3944bcc2a4dab077732a18c65b26a2f736a3feb4"),
    "geodesic.go": ("https://raw.githubusercontent.com/tidwall/geodesic/v1.52.4/geodesic.go",
                    "3703459204ab7ae883160be7a9487fd1f0545af374ecb92c50f06aaebb0bbe73"),
    "rs.tgz": ("https://static.crates.io/crates/geographiclib-rs/geographiclib-rs-0.2.7.crate",
               "c5a7f08910fd98737a6eda7568e7c5e645093e073328eeef49758cfe8b0489c7"),
    "libm.tgz": ("https://static.crates.io/crates/libm/libm-0.2.16.crate",
                 "b6d2cec3eae94f9f509c767b45932f1ada8350c4bdb85af2fcab4a3c14807981"),
    "js.tgz": ("https://registry.npmjs.org/geographiclib-geodesic/-/geographiclib-geodesic-2.1.0.tgz",
               "1d348565a5c29ea222f89a5e64b29b4e93f72b88b4f7409221264af2783f31be"),
    "geo.zip": ("https://files.pythonhosted.org/packages/31/b3/802576f2ea5dcb48501bb162e4c7b7b3ca5654a42b2c968ef98a797a4c79/geographiclib-2.1-py3-none-any.whl",
                "e2a873b9b9e7fc38721ad73d5f4e6c9ed140d428a339970f505c07056997d40b"),
}


def tool(name, env=None):
    explicit = os.environ.get(env) if env else None
    preferred = Path("/usr/bin") / name
    path = shutil.which(explicit or str(preferred)) or (None if explicit else shutil.which(name))
    if not path:
        print(f"[SKIP] {name} unavailable; all six arms are required", file=sys.stderr)
        raise SystemExit(2)
    return path


def run(argv, **kwargs):
    call = subprocess.run([str(x) for x in argv], text=True, capture_output=True, timeout=300, **kwargs)
    if call.returncode:
        raise RuntimeError(f"{Path(argv[0]).name} failed ({call.returncode}):\n{call.stdout}{call.stderr}")
    return call.stdout.strip()


def get_assets(work, local):
    for name, (url, sha) in ASSETS.items():
        out = work / name
        src = local / name if local else None
        if src and src.is_file():
            shutil.copyfile(src, out)
        else:
            run([tool("curl"), "--fail", "--silent", "--show-error", "--location", "--max-time", "30", url, "-o", out])
        if hashlib.sha256(out.read_bytes()).hexdigest() != sha:
            raise ValueError(f"archive digest mismatch: {name}")
    for name in ("rs.tgz", "libm.tgz", "js.tgz"):
        with tarfile.open(work / name) as tf:
            tf.extractall(work, filter="data")
    shutil.copyfile(work / "package/geographiclib-geodesic.js", work / "geographiclib-geodesic.js")


def put_array(path, values):
    flat = array.array("d", (v for row in values for v in row))
    if sys.byteorder != "little":
        flat.byteswap()
    with path.open("wb") as f:
        flat.tofile(f)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inverse_data():
    for i in range(50000):
        lat1 = (37 + i*12347) % 178000 / 1000.0 - 89.0
        lon1 = (149 + i*71257) % 358000 / 1000.0 - 179.0
        if i % 8 == 0:
            lon2 = lon1 + 179.99
            if lon2 > 180.0:
                lon2 -= 360.0
            yield lat1, lon1, -lat1 + 0.0007, lon2
        else:
            yield lat1, lon1, (17099 + i*13687) % 178000 / 1000.0 - 89.0, (1127 + i*10037) % 358000 / 1000.0 - 179.0


def utm_data():
    for i in range(250000):
        yield (375 + i*17713) % 160000 / 1000.0 - 80.0, (97 + i*9029) % 60000 / 1000.0 - 27.0


def ecef_data():
    for i in range(250000):
        yield ((31 + i*10133) % 160000 / 1000.0 - 80.0, (99 + i*35381) % 358000 / 1000.0 - 179.0,
               (197 + i*239017) % 42300000 - 6300000.0)


def polygon_data():
    for j in range(2500):
        yield 40.0, -6.0 + j/10000.0
    for j in range(2500):
        yield 40.0 + j/10000.0, -5.75
    for j in range(2500):
        yield 40.25, -5.75 - j/10000.0
    for j in range(2500):
        yield 40.25 - j/10000.0, -6.0


def c_arms(work, cc, sancc):
    base = [BENCH / "arm.c", work / "geodesic.c", "-I", work, "-lm"]
    run([cc, *FLAGS, *base, "-o", work / "c-arm"])
    san = ["-O1", "-g", "-no-pie", "-fsanitize=address,undefined,leak", "-fno-omit-frame-pointer", "-fno-sanitize-recover=all"]
    run([sancc, *san, *base, "-o", work / "san-arm"])


def rust_arm(work, rust):
    libm = work / "liblibm.rlib"
    geo = work / "libgeographiclib_rs.rlib"
    run([rust, *RUST_FLAGS, "--crate-type=rlib", "--crate-name=libm", work / "libm-0.2.16/src/lib.rs", "-o", libm])
    run([rust, *RUST_FLAGS, "--crate-type=rlib", "--crate-name=geographiclib_rs", "--extern", f"libm={libm}",
         work / "geographiclib-rs-0.2.7/src/lib.rs", "-o", geo])
    run([rust, *RUST_FLAGS, "--extern", f"geographiclib_rs={geo}", "-L", f"dependency={work}",
         work / "arm.rs", "-o", work / "rust-arm"])


def make_arms(work):
    cc, rust, go, node = (tool("clang", "CC"), tool("rustc", "RUSTC"), tool("go", "GO"), tool("node", "NODE"))
    alien = ROOT / "build/alien"
    if not os.access(alien, os.X_OK):
        raise RuntimeError("build/alien not found; build Alien before benchmarking")
    src = (BENCH / "kernels.py").read_text()
    for ext, file in (("c", "kernels.inc"), ("rs", "kernels.rs"), ("go", "kernels.go"), ("js", "kernels.cjs")):
        (work / file).write_text(Kernel(src, ext).render())
    for file in ("arm.cjs", "arm.go", "arm.py", "arm.rs", "kernels.py"):
        shutil.copyfile(BENCH / file, work / file)
    g = work / "geodesic.go"
    g.write_text(g.read_text().replace("\npackage geodesic\n", "\npackage main\n", 1))
    sancc = tool("gcc", "SAN_CC")
    c_arms(work, cc, sancc)
    rust_arm(work, rust)
    env = dict(os.environ, GO111MODULE="off", GOAMD64="v3", CGO_ENABLED="0", GOCACHE=str(work / "gocache"))
    run([go, "build", "-p", "4", "-o", work / "go-arm", work / "arm.go", work / "kernels.go", g], env=env)
    run([alien, "-O2", "--strict-types", "--caps", "io,fs-ro", "--lib-dir", ROOT / "lib",
         "--file", BENCH / "alien_arm.aln", "--bin", work / "alien-arm"], cwd=ROOT)
    versions = {"Alien": "native binary SHA-256 " + hashlib.sha256(alien.read_bytes()).hexdigest(),
                "C": run([cc, "--version"]).splitlines()[0],
                "Rust": run([rust, "--version"]), "Go": run([go, "version"]), "Node": run([node, "--version"]),
                "Python": sys.version.split()[0].split("+")[0]}
    arms = {"Alien": [work / "alien-arm"], "C": [work / "c-arm"], "Rust": [work / "rust-arm"],
            "Go": [work / "go-arm"], "Node": [node, work / "arm.cjs"], "Python": [sys.executable, work / "arm.py"]}
    return arms, versions


def load_info():
    return {"loadavg": Path("/proc/loadavg").read_text().split()[:3],
            "uptime_s": float(Path("/proc/uptime").read_text().split()[0])}


def checked_sample(arm, taskset, core, work, mode):
    env = dict(os.environ, PYTHONPATH=str(work / "geo.zip"), PYTHONNOUSERSITE="1", ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
               UBSAN_OPTIONS="halt_on_error=1")
    output = run([taskset, "-c", core, *arm, mode, work / f"{mode}.bin", work / "polygon.bin"], env=env)
    token = output.split()
    if len(token) != 4 or token[0] != "RESULT" or int(token[1]) < 1:
        raise ValueError(f"invalid {mode} transcript: {output}")
    return int(token[1]), " ".join(token[2:])


def compare(work, arms, args):
    taskset = tool("taskset")
    allowed = sorted(os.sched_getaffinity(0))
    core = args.core if args.core is not None else allowed[len(allowed) // 2]
    if core not in allowed:
        raise ValueError("selected affinity core is not available")
    core = str(core)
    result = {"affinity": int(core), "before": load_info(), "workloads": {}}
    names = list(arms)
    for mode in MODES:
        samples = {name: [] for name in names}
        _, oracle = checked_sample([work / "san-arm"], taskset, core, work, mode)
        for i in range(args.rounds):
            for name in names[i % 6:] + names[:i % 6]:
                ns, checksum = checked_sample(arms[name], taskset, core, work, mode)
                if checksum != oracle:
                    raise ValueError(f"{name} {mode}: {checksum} != sanitized C {oracle}")
                samples[name].append(ns)
                print(f"{mode} round {i+1} {name}: {ns/1e6:.3f} ms ({checksum})", flush=True)
        result["workloads"][mode] = {"checksum": oracle, "samples_ns": samples,
                                      "median_ms": {n: statistics.median(x)/1e6 for n, x in samples.items()}}
    result["after"] = load_info()
    result["sanitizers"] = "C AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer: all workloads passed"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--core", type=int)
    parser.add_argument("--output", type=Path, default=BENCH / "results.json")
    parser.add_argument("--deps", type=Path, help="optional directory of pre-fetched archives and C/Go sources")
    args = parser.parse_args()
    if not 1 <= args.rounds <= 30 or sys.version_info < (3, 12) or sys.byteorder != "little":
        parser.error("requires 1..30 rounds, CPython 3.12+ and a little-endian machine")
    with tempfile.TemporaryDirectory(prefix="alien-geodesy-") as tmp:
        work = Path(tmp)
        get_assets(work, args.deps)
        generators = [inverse_data, utm_data, ecef_data, polygon_data]
        data = {n: put_array(work / f"{n}.bin", f()) for n, f in zip((*MODES, "polygon"), generators)}
        arms, versions = make_arms(work)
        result = compare(work, arms, args)
    result.update({"rounds": args.rounds, "versions": versions, "input_sha256": data,
                   "flags": {"Alien": ["-O2", "--strict-types"], "C": FLAGS, "Rust": RUST_FLAGS,
                             "Go": ["GOAMD64=v3", "CGO_ENABLED=0"], "Node": ["8192 warmup rows"],
                             "Python": ["scalar array('d')"]},
                   "sizes": {"inverse": 50000, "utm": 250000, "ecef": 250000, "polygon": 10000}})
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
