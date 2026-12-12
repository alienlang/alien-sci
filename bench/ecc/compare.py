"""Build, check, and time the same scalar kernels over identical packed fixtures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile

from render_kernels import Renderer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SHAPES = {"rs": (1000, 223), "ldpc": (200, 1024), "viterbi": (500, 524)}
C_FLAGS = ["-O3", "-march=native", "-ffp-contract=fast", "-std=c11", "-Wall", "-Wextra", "-Werror"]
RUST_FLAGS = ["--edition=2021", "-C", "opt-level=3", "-C", "target-cpu=native"]

C_MAIN = r'''
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    int m = !strcmp(argv[1], "rs") ? 0 : !strcmp(argv[1], "ldpc") ? 1 : 2;
    const int n = m == 0 ? 1000 : m == 1 ? 200 : 500, w = m == 0 ? 223 : m == 1 ? 1024 : 524;
    size_t bytes = (size_t)n * w * (m == 0 ? 1 : sizeof(double));
    FILE *f = fopen(argv[2], "rb");
    if (!f) return 2;
    void *data = malloc(bytes);
    if (!data) { fclose(f); return 2; }
    bool loaded = fread(data, 1, bytes, f) == bytes && fgetc(f) == EOF;
    fclose(f);
    if (!loaded) { free(data); return 2; }
    int32_t cols[3072];
    for (int i=0; i<512; ++i) for (int j=0; j<6; ++j)
        cols[6*i+j] = (i + (j<2 ? 0 : j<4 ? 137 : 293)) % 512 + 512*(j&1);
    for (int pass=0; pass<3; ++pass) {
        struct timespec a, b;
        int sum = 0;
        clock_gettime(CLOCK_MONOTONIC, &a);
        for (int i=0; i<(pass<2 ? 16 : n); ++i) {
            if (m == 0) sum = rs_frame((const uint8_t*)data+w*i, i, sum);
            else if (m == 1) sum = ldpc_frame((const double*)data+w*i, cols, sum);
            else sum = viterbi_frame((const double*)data+w*i, sum);
            if (sum < 0) { free(data); return 1; }
        }
        clock_gettime(CLOCK_MONOTONIC, &b);
        if (pass == 2) printf("RESULT %lld %d\n", (b.tv_sec-a.tv_sec)*1000000000LL+b.tv_nsec-a.tv_nsec, sum);
    }
    free(data);
    return 0;
}
'''

GO_MAIN = r'''
func main() {
    if len(os.Args) != 3 { panic("usage: arm mode fixture") }
    m := os.Args[1]
    n, w := 1000, 223
    if m == "ldpc" { n, w = 200, 1024 } else if m == "viterbi" { n, w = 500, 524 }
    data, err := os.ReadFile(os.Args[2]); if err != nil { panic(err) }
    soft := make([]float64, 0)
    if m != "rs" {
        if len(data) != n*w*8 { panic("size") }
        soft = make([]float64, n*w)
        for i := range soft { soft[i] = math.Float64frombits(binary.LittleEndian.Uint64(data[8*i:])) }
    } else if len(data) != n*w { panic("size") }
    cols := make([]int32, 3072)
    for i:=0; i<512; i++ { for j:=0; j<6; j++ {
        cols[6*i+j] = int32((i + [3]int{0,137,293}[j/2]) % 512 + 512*(j&1))
    } }
    for pass:=0; pass<3; pass++ {
        count := n; if pass<2 { count=16 }
        sum, start := 0, time.Now()
        for i:=0; i<count; i++ {
            if m=="rs" { sum=rs_frame(data[w*i:w*(i+1)], i, sum) } else if m=="ldpc" {
                sum=ldpc_frame(soft[w*i:w*(i+1)], cols, sum)
            } else { sum=viterbi_frame(soft[w*i:w*(i+1)], sum) }
            if sum<0 { panic("rejected fixture") }
        }
        ns := time.Since(start).Nanoseconds()
        if pass==2 { fmt.Printf("RESULT %d %d\n", ns, sum) }
    }
}
'''

RUST_MAIN = r'''
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (n,w) = match args[1].as_str() { "rs" => (1000,223), "ldpc" => (200,1024), "viterbi" => (500,524), _ => panic!("mode") };
    let data = std::fs::read(&args[2]).unwrap();
    let soft = if args[1] == "rs" {
        assert_eq!(data.len(), n*w); Vec::new()
    } else {
        assert_eq!(data.len(), n*w*8);
        data.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect::<Vec<_>>()
    };
    let cols: Vec<i32> = (0..3072).map(|i| (i/6+[0,137,293][i%6/2]) as i32 % 512 + 512*(i as i32 & 1)).collect();
    for pass in 0..3 {
        let count = if pass<2 { 16 } else { n };
        let mut sum = 0;
        let start = std::time::Instant::now();
        for i in 0..count {
            let lo=i*w; let hi=lo+w;
            sum = match args[1].as_str() {
                "rs" => rs_frame(&data[lo..hi],i as i32,sum),
                "ldpc" => ldpc_frame(&soft[lo..hi],&cols,sum),
                _ => viterbi_frame(&soft[lo..hi],sum),
            };
            assert!(sum>=0);
        }
        let ns=start.elapsed().as_nanos();
        if pass==2 { println!("RESULT {} {}",ns,sum); }
    }
}
'''

JS_MAIN = r'''
const [mode, file] = process.argv.slice(2);
const [n,w] = {rs:[1000,223],ldpc:[200,1024],viterbi:[500,524]}[mode];
const data = require('node:fs').readFileSync(file);
if (data.length !== n*w*(mode === 'rs' ? 1 : 8)) throw new Error('size');
const packed = mode === 'rs' ? data : new Float64Array(data.buffer, data.byteOffset, n*w);
const cols = Int32Array.from({length:3072}, (_,i) =>
    (Math.floor(i/6)+[0,137,293][Math.floor((i%6)/2)])%512 + 512*(i&1));
for (let pass=0; pass<3; ++pass) {
    let sum = 0;
    const count = pass<2 ? 16 : n;
    const start = process.hrtime.bigint();
    for (let i=0; i<count; ++i) {
        const v = packed.subarray(i*w,(i+1)*w);
        if (mode === 'rs') sum=rs_frame(v,i,sum);
        else if (mode === 'ldpc') sum=ldpc_frame(v,cols,sum);
        else sum=viterbi_frame(v,sum);
        if (sum<0) throw new Error('rejected fixture');
    }
    const ns = process.hrtime.bigint()-start;
    if (pass===2) console.log(`RESULT ${ns} ${sum}`);
}
'''


def tool(name, env=None):
    chosen = os.environ.get(env, "") if env else ""
    path = shutil.which(chosen or f"/usr/bin/{name}") or (None if chosen else shutil.which(name))
    if not path:
        print(f"[SKIP] ECC benchmark: {name} not found", file=sys.stderr)
        raise SystemExit(2)
    return path


def run(argv, **options):
    call = subprocess.run([str(x) for x in argv], text=True, capture_output=True, timeout=240, **options)
    if call.returncode:
        raise RuntimeError(f"{Path(argv[0]).name} failed ({call.returncode}):\n{call.stdout}{call.stderr}")
    return call.stdout.strip()


def graph():
    from array import array
    return array('i', ((i + [0, 137, 293][j//2]) % 512 + 512*(j&1) for i in range(512) for j in range(6)))


def fixtures(work):
    import numpy as np
    rng = np.random.default_rng(20261206)
    data = rng.integers(0, 256, size=SHAPES['rs'], dtype=np.uint8)
    pair = rng.integers(0, 2, size=(200, 512), dtype=np.int16)
    ldpc = np.concatenate((pair, pair), axis=1)
    # A regular (3,6) quasi-cyclic code with paired columns has these valid words.
    # Keep a mix of easy, difficult, and stalled frames in the timed corpus.
    noisy = (1 - 2*ldpc) * 5.0 + rng.normal(0, 2.15, SHAPES['ldpc'])
    payload = rng.integers(0, 2, size=(500, 256), dtype=np.uint8)
    conv = np.empty(SHAPES['viterbi'], dtype=np.float64)
    for j, bits in enumerate(payload):
        reg = 0
        for i in range(262):
            reg = ((reg << 1) | (int(bits[i]) if i < 256 else 0)) & 127
            conv[j, 2*i] = 1 - 2*((reg & 121).bit_count() & 1)
            conv[j, 2*i+1] = 1 - 2*((reg & 91).bit_count() & 1)
    vectors = {"rs": data, "ldpc": np.rint(32*noisy)/32,
               "viterbi": np.rint(32*(conv+rng.normal(0, 0.58, conv.shape)))/32}
    digests = {}
    for mode, matrix in vectors.items():
        raw = matrix.tobytes() if mode == 'rs' else matrix.astype('<f8').tobytes()
        (work / mode).write_bytes(raw)
        digests[mode] = hashlib.sha256(raw).hexdigest()
    expected = 0
    for x in data.tobytes():
        expected = (expected*127+x) & 16777215
    return digests, expected


def python_arm(mode, path):
    import numpy as np
    import time
    from kernels import rs_frame, ldpc_frame, viterbi_frame
    n, width = SHAPES[mode]
    dtype = np.uint8 if mode == 'rs' else np.dtype('<f8')
    table = np.frombuffer(Path(path).read_bytes(), dtype=dtype).reshape(n, width)
    frames, cols = [memoryview(row) for row in table], graph()
    def batch(count):
        checksum = 0
        for i in range(count):
            frame = frames[i]
            if mode == 'rs':
                checksum = rs_frame(frame, i, checksum)
            elif mode == 'ldpc':
                checksum = ldpc_frame(frame, cols, checksum)
            else:
                checksum = viterbi_frame(frame, checksum)
            if checksum < 0:
                raise ValueError('rejected fixture')
        return checksum
    batch(16)
    batch(16)
    start = time.perf_counter_ns()
    checksum = batch(n)
    print(f'RESULT {time.perf_counter_ns()-start} {checksum}')


def clean_ver(line):
    i = line.find('(')
    if i >= 0:
        rest = line[i:]
        if '://' in rest or '/' in rest:
            line = line[:i].strip()
    p = line.find('+')
    if p >= 0:
        line = line[:p].strip()
    return line


def build(work):
    import numpy as np
    cc = os.environ.get('ALIEN_CC') or os.environ.get('ALIEN_GCC') or tool('gcc', 'CC')
    rust, go, node = [tool(name, env) for name, env in (("rustc", "RUSTC"), ("go", "GO"), ("node", "NODE"))]
    # Run the Node binary itself if a shell wrapper selected it.
    node = run([node, '-p', 'process.execPath'])
    alien = tool(str(ROOT / 'build/alien'), 'ALIEN_BIN')
    src = (HERE / 'kernels.py').read_text()
    headers = {
        'c': '#define _POSIX_C_SOURCE 200809L\n#include <stdbool.h>\n#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>\n#include <string.h>\n#include <time.h>\n',
        'go': 'package main\nimport ("encoding/binary"; "fmt"; "math"; "os"; "time")\n',
        'rs': '', 'js': "'use strict';\n",
    }
    mains = dict(c=C_MAIN, go=GO_MAIN, rs=RUST_MAIN, js=JS_MAIN)
    for ext in mains:
        (work / f'arm.{ext}').write_text(headers[ext] + Renderer(src, ext).render() + mains[ext])
    run([cc, *C_FLAGS, work/'arm.c', '-o', work/'c'])
    sancc = os.environ.get('ALIEN_SANITIZER_CC') or tool('gcc', 'SAN_CC')
    probe_c = work/'san_probe.c'
    probe_c.write_text('int main(void) { return 0; }\n')
    probe_call = subprocess.run(
        [sancc, '-std=c11', '-O1', '-fsanitize=address,undefined', '-fno-sanitize-recover=all',
         '-no-pie', probe_c, '-o', work/'san_probe'],
        capture_output=True, text=True)
    has_san = probe_call.returncode == 0
    san_ver = clean_ver(run([sancc, '--version']).splitlines()[0]) if has_san else ""
    if has_san:
        run([sancc, '-std=c11', '-Wall', '-Wextra', '-Werror', '-O1', '-g', '-fno-omit-frame-pointer',
             '-fsanitize=address,undefined', '-fno-sanitize-recover=all', '-no-pie', work/'arm.c', '-o', work/'san'])
    else:
        print('[SKIP] C ASan+UBSan+LSan check: no compiler links -fsanitize=address,undefined', flush=True)
    run([rust, *RUST_FLAGS, work/'arm.rs', '-o', work/'rust'])
    go_env = dict(os.environ, GO111MODULE='off', GOAMD64='v3', CGO_ENABLED='0')
    run([go, 'build', '-p', '4', '-o', work/'go', work/'arm.go'], env=go_env)
    run([alien, '-O2', '--strict-types', '--caps', 'io,fs-ro', '--lib-dir', ROOT/'lib',
         '--file', HERE/'alien_arm.aln', '--bin', work/'alien'], cwd=ROOT)
    arms = {'Alien': [work/'alien'], 'C': [work/'c'], 'Rust': [work/'rust'], 'Go': [work/'go'],
            'Node': [node, work/'arm.js'], 'Python': [sys.executable, '-B', __file__, '--arm']}
    versions = {'Alien': 'native compiler sha256 ' + hashlib.sha256(Path(alien).read_bytes()).hexdigest(),
                'C': clean_ver(run([cc, '--version']).splitlines()[0]),
                'Rust': clean_ver(run([rust, '--version'])),
                'Go': clean_ver(run([go, 'version'])), 'Node': clean_ver(run([node, '--version'])),
                'Python': sys.version.split()[0].split('+')[0], 'NumPy': np.__version__.split('+')[0]}
    if has_san:
        versions['C_sanitizer'] = san_ver
    return arms, versions, has_san, san_ver


def sample(argv, mode, work, taskset, core, **options):
    res = run([taskset, '-c', core, *argv, mode, work/mode], **options).split()
    if len(res) != 3 or res[0] != 'RESULT' or int(res[1]) <= 0:
        raise ValueError(f'invalid result {res}')
    return int(res[1]), int(res[2])


def compare(work, repeats):
    digests, rs_expected = fixtures(work)
    arms, versions, has_san, san_ver = build(work)
    uptime = tool('uptime')
    taskset = tool('taskset')
    core = os.environ.get('ECC_BENCH_CPU', str(min(os.sched_getaffinity(0))))
    env = dict(os.environ, ASAN_OPTIONS='detect_leaks=1:halt_on_error=1', UBSAN_OPTIONS='halt_on_error=1')
    ref_bin = work/'san' if has_san else work/'c'
    checked = {m: sample([ref_bin], m, work, taskset, core, env=env)[1] for m in SHAPES}
    if checked['rs'] != rs_expected:
        raise ValueError('RS did not reproduce the fixture messages')
    start = run([uptime])
    results = {}
    for mode, (frames, width) in SHAPES.items():
        times = {arm: [] for arm in arms}
        for rep in range(repeats):
            names = list(arms)
            for name in names[rep:] + names[:rep]:
                ns, checksum = sample(arms[name], mode, work, taskset, core)
                if checksum != checked[mode]:
                    raise ValueError(f'{mode} {name}: checksum {checksum} != {checked[mode]}')
                times[name].append(ns)
                print(f'{mode:8} {name:8} {ns/1e6:9.3f} ms checksum={checksum}', flush=True)
        results[mode] = {"frames": frames, "input_lanes": width, "checksum": checked[mode], "fixture_sha256": digests[mode],
                         "samples_ns": times, "median_ns": {a: int(statistics.median(t)) for a, t in times.items()}}
    san_status = (f"passed all three complete fixtures ({san_ver})" if has_san
                  else "[SKIP] no compiler links -fsanitize=address,undefined")
    return {"versions": versions, "flags": {"C": C_FLAGS, "Rust": RUST_FLAGS, "Go": "GOAMD64=v3 CGO_ENABLED=0", "Alien": "-O2 --strict-types"},
            "pinned_cpu": int(core), "warmup_frames": [16, 16], "uptime_before": start, "uptime_after": run([uptime]),
            "C_ASan_UBSan_LSan": san_status, "workloads": results}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--arm', nargs=2, metavar=('MODE','FIXTURE'), help=argparse.SUPPRESS)
    p.add_argument('--repeats', type=int, default=3)
    p.add_argument('--out-json', type=Path, default=HERE/'results.json')
    a = p.parse_args()
    try:
        import numpy
    except ImportError:
        p.exit(2, '[SKIP] ECC benchmark: NumPy not found in the selected Python interpreter\n')
    if sys.byteorder != 'little':
        p.exit(2, '[SKIP] ECC benchmark: a little-endian host is required\n')
    if a.arm:
        python_arm(*a.arm)
        return
    if a.repeats < 1:
        p.error('--repeats must be positive')
    with tempfile.TemporaryDirectory(prefix='alien-ecc-') as work:
        results = compare(Path(work), a.repeats)
    a.out_json.write_text(json.dumps(results, indent=2) + '\n')


if __name__ == '__main__':
    main()
