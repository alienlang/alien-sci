"""Emit C, Rust, Go and Node from the shared SPH/XPBD reference, or time Python/NumPy."""
import ast
import importlib.util
from pathlib import Path
import sys
import time

import numpy as np
import sph_reference as ref

HERE = Path(__file__).resolve().parent
MVG = HERE.parent / "mvg"
sys.path.insert(0, str(MVG))
spec = importlib.util.spec_from_file_location("sph_native", MVG / "emit.py")
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)
sys.path.pop(0)
native.TREE = [f for f in ast.parse((HERE / "sph_reference.py").read_text()).body
               if isinstance(f, ast.FunctionDef) and f.returns is not None]
native.FUNCTIONS = {f.name: f for f in native.TREE}
native.MUTABLE = native.written_arguments()

FLUID_LANES = 2048
CLOTH_LANES = 1728
WEIGHTS = 576
CONSTRAINTS = 3192
TOTAL = FLUID_LANES + CLOTH_LANES + WEIGHTS + CONSTRAINTS * 7


def fixture(path):
    """Store the exact common binary64 fixture and explicitly ordered hinge/edge rows."""
    fluid = [v for i in range(1024) for v in (0.04 + 0.04 * (i % 32), 0.005 + 0.04 * (i // 32))]
    cloth = [v for i in range(576) for v in (0.05 * (i % 24), 0.85, 0.05 * (i // 24))]
    mass = [0.0 if i in (0, 23) else 1.0 for i in range(576)]
    cs = []

    def distance(a, b, length):
        cs.extend((0, a, b, -1, -1, length, 1e-7))

    def hinge(a, b, c, d):
        cs.extend((1, a, b, c, d, 0.0, 2e-5))

    diagonal = 0.05 * np.sqrt(2.0)
    for y in range(24):
        for x in range(23):
            a = 24 * y + x
            distance(a, a + 1, 0.05)
    for y in range(23):
        for x in range(24):
            a = 24 * y + x
            distance(a, a + 24, 0.05)
    for y in range(23):
        for x in range(23):
            a = 24 * y + x
            distance(a + 1, a + 24, diagonal)
            hinge(a + 1, a + 24, a, a + 25)
    for y in range(1, 23):
        for x in range(23):
            a = 24 * y + x
            hinge(a, a + 1, a - 23, a + 24)
    for y in range(23):
        for x in range(1, 23):
            a = 24 * y + x
            hinge(a, a + 24, a + 23, a + 1)
    for a in range(18):
        distance(a, a + 25, diagonal)
    assert len(cs) == 7 * CONSTRAINTS
    np.asarray(fluid + cloth + mass + cs, dtype="<f8").tofile(path)


def headers(lang):
    text = native.HEADER[lang].replace("MVG", "SPH/XPBD")
    if lang == "c":
        text = "\n".join(s for s in text.splitlines() if " lcg(" not in s and " sample_index(" not in s) + "\n"
    return text


def harness(lang):
    if lang == "c":
        return f'''
int main(int argc, char **argv) {{
    if (argc != 2) fail();
    FILE *f = fopen(argv[1], "rb"); if (!f) fail();
    double x[{TOTAL}]; if (fread(x, sizeof *x, {TOTAL}, f) != {TOTAL} || fgetc(f) != EOF) fail();
    if (fclose(f)) fail();
    double a[4096], b[4096], c[3456];
    uint64_t s = ns(); fluid(x,1024,40,false,a); uint64_t t = ns();
    fluid(x,1024,30,true,b); uint64_t u = ns();
    cloth(x+2048,x+3776,x+4352,576,3192,60,c); uint64_t v = ns();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\\n",
           t-s,u-t,v-u,hash(a,4096),hash(b,4096),hash(c,3456));
    return 0;
}}
'''
    if lang == "rs":
        return f'''
fn main() {{
    let raw=fs::read(std::env::args().nth(1).unwrap()).unwrap(); assert_eq!(raw.len(),{TOTAL}*8);
    let x:Vec<f64>=raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
    let (mut a,mut b,mut c)=([0.0;4096],[0.0;4096],[0.0;3456]);
    let s=Instant::now(); fluid(&x[..2048],1024,40,false,&mut a); let t=Instant::now();
    fluid(&x[..2048],1024,30,true,&mut b); let u=Instant::now();
    cloth(&x[2048..3776],&x[3776..4352],&x[4352..],576,3192,60,&mut c); let v=Instant::now();
    println!("{{}} {{}} {{}} {{}} {{}} {{}}", (t-s).as_nanos(),(u-t).as_nanos(),(v-u).as_nanos(),hash(&a),hash(&b),hash(&c));
}}
'''
    if lang == "go":
        return f'''
func main() {{
    raw,err:=os.ReadFile(os.Args[1]); if err!=nil || len(raw)!={TOTAL}*8 {{ panic("invalid SPH/XPBD fixture") }}
    x:=make([]float64,{TOTAL}); for i:=range x {{ x[i]=math.Float64frombits(binary.LittleEndian.Uint64(raw[i*8:])) }}
    a,b,c:=make([]float64,4096),make([]float64,4096),make([]float64,3456)
    s:=time.Now(); fluid(x[:2048],1024,40,false,a); t:=time.Now()
    fluid(x[:2048],1024,30,true,b); u:=time.Now()
    cloth(x[2048:3776],x[3776:4352],x[4352:],576,3192,60,c); v:=time.Now()
    fmt.Println(t.Sub(s).Nanoseconds(),u.Sub(t).Nanoseconds(),v.Sub(u).Nanoseconds(),hash(a),hash(b),hash(c))
}}
'''
    return f'''
const raw = fs.readFileSync(process.argv[2]);
if (raw.length !== {TOTAL}*8) throw Error("invalid SPH/XPBD fixture");
const x = new Float64Array({TOTAL}); for (let i=0;i<x.length;++i) x[i]=raw.readDoubleLE(8*i);
const p=x.subarray(0,2048), q=x.subarray(2048,3776), m=x.subarray(3776,4352), k=x.subarray(4352);
const a=new Float64Array(4096), b=new Float64Array(4096), c=new Float64Array(3456);
for (let i=0;i<512;++i) {{ fluid(p,32,1,false,a); fluid(p,32,1,true,b); cloth(q,m,k,576,3192,1,c); }}
for (let i=0;i<2;++i) {{ fluid(p,1024,40,false,a); fluid(p,1024,30,true,b); cloth(q,m,k,576,3192,60,c); }}
const s=performance.now(); fluid(p,1024,40,false,a); const t=performance.now();
fluid(p,1024,30,true,b); const u=performance.now();
cloth(q,m,k,576,3192,60,c); const v=performance.now();
console.log(Math.round(1e6*(t-s)),Math.round(1e6*(u-t)),Math.round(1e6*(v-u)),hash(a),hash(b),hash(c));
'''


def emit(root):
    fixture(root / "fixture.bin")
    for lang in ("c", "rs", "go", "js"):
        emitter = native.Native(lang)
        program = headers(lang) + "\n".join(emitter.function(f) for f in native.TREE) + harness(lang)
        (root / ("arm." + lang)).write_text(program)


def python_arm(path):
    x = np.fromfile(path, "<f8")
    assert x.size == TOTAL
    p, q, w, k = map(memoryview, (x[:2048], x[2048:3776], x[3776:4352], x[4352:]))
    a, b, c = ref.zeros(4096), ref.zeros(4096), ref.zeros(3456)
    s = time.perf_counter_ns()
    ref.fluid(p, 1024, 40, False, a)
    t = time.perf_counter_ns()
    ref.fluid(p, 1024, 30, True, b)
    u = time.perf_counter_ns()
    ref.cloth(q, w, k, 576, 3192, 60, c)
    v = time.perf_counter_ns()
    print(t-s, u-t, v-u, native.checksum(a), native.checksum(b), native.checksum(c))


if __name__ == "__main__":
    mode, path = sys.argv[1:]
    if mode == "emit":
        emit(Path(path))
    elif mode == "python":
        python_arm(Path(path))
    else:
        raise SystemExit("usage: emit.py {emit DIRECTORY | python FIXTURE}")
