// Standalone Go trial driver. Kernels are emitted above this driver.
func laneHash(h uint32, x, scale float64) uint32 {
    if !(math.Abs(x) * scale < 2147483647.0) { panic("invalid output lane") }
    q := uint32(math.Abs(x) * scale + 0.5)
    if x < 0.0 { q = -q }
    return (h ^ q) * 16777619
}
func labBatch(a []float64) []T3 {
    out := make([]T3, len(a)/3)
    for i := range out { j := 3*i; out[i] = rgb_lab(a[j], a[j+1], a[j+2]) }
    return out
}
func main() {
    data, err := os.ReadFile(os.Args[1])
    if err != nil || len(data) != 29600000 { panic("bad fixture") }
    a := make([]float64, len(data)/8)
    for i := range a { a[i] = math.Float64frombits(binary.LittleEndian.Uint64(data[8*i:])) }
    b, xyz, uv := a[1500000:3000000], a[3000000:3600000], a[3600000:]
    t0 := time.Now()
    p, q := labBatch(a[:1500000]), labBatch(b)
    d := make([]float64, len(p))
    for i := range d { d[i] = de(p[i], q[i]) }
    t1 := time.Now()
    ctx := context()
    app, back := make([]T3, len(xyz)/3), make([]T3, len(xyz)/3)
    for i := range app { j := 3*i; app[i] = xyz_ucs(xyz[j], xyz[j+1], xyz[j+2], ctx) }
    for i := range back { back[i] = ucs_xyz(app[i], ctx) }
    t2 := time.Now()
    k := make([]T2, len(uv)/2)
    for i := range k { k[i] = cct(uv[2*i], uv[2*i+1]) }
    t3 := time.Now()
    var h1, h2, h3, h4 uint32 = 2166136261, 2166136261, 2166136261, 2166136261
    for _, x := range d { h1 = laneHash(h1, x, 16384.0) }
    for i := range app { for j, x := range app[i] { h2 = laneHash(h2, x, 4096.0); h3 = laneHash(h3, back[i][j], 1048576.0) } }
    for _, x := range k {
        if !(x[0] >= 1000.0 && x[0] <= 40000.0) { panic("invalid CCT") }
        h4 = laneHash(laneHash(h4, x[0], 128.0), x[1], 1048576.0)
    }
    fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), h1, h2, h3, h4)
}
