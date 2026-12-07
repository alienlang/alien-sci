// Scalar binary64 comparison arm for the plasma workloads.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type Grid [401]Row

func hash_value(h int, x float64) int {
	return int(uint32((h ^ int(x*1000000.0+0.25)) * 16777619))
}
func fail()                   { panic("nonphysical benchmark state or unconverged root") }
func isfinite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }

type Row [7]float64
type State [6]float64
type Cx [2]float64
type Jet [4]float64

var COEFF = [48]float64{
	-3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17,
	4.336469876763116e-17, 2.10357809007448e-17, 7.068313479639792e-20,
	3.859105048166247e-16, 7.253797548522926e-16, -1.8792328220691556e-15,
	-5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
	-3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14,
	2.2154187772000165e-12, 3.4253340904418414e-12, -1.1935451266839411e-11,
	-4.386586767527037e-11, 2.162200234796574e-11, 3.8794220773032034e-10,
	5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
	-6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07,
	1.949433746724146e-07, -1.9445657790098968e-06, -9.475638240450828e-06,
	-1.905446161911202e-05, 1.7506316371117585e-05, 0.0003078691364088904,
	0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
	0.03586136998337668, 0.07895589553470005, 0.1578633044338047,
	0.2897998907960481, 0.49225702391399057, 0.7780624191484228,
	1.149220464539778, 1.5913084691178003, 2.0707599716742915,
	2.5370484874446904, 2.9304498956237564, 3.194064589395071,
}

func choose[T any](cond bool, a, b T) T {
	if cond {
		return a
	}
	return b
}

func zero_row() Row {
	return Row{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
}

func dot(x float64, y float64, z float64, a float64, b float64, c float64) float64 {
	return (((x * a) + (y * b)) + (z * c))
}

func encode(q Row) Row {
	var d float64 = q[0]
	var e float64 = ((q[6] + ((0.5 * d) * dot(q[1], q[2], q[3], q[1], q[2], q[3]))) + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])))
	return Row{d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], e}
}

func decode(q Row) Row {
	var d float64 = q[0]
	var u float64 = (q[1] / d)
	var v float64 = (q[2] / d)
	var w float64 = (q[3] / d)
	var p float64 = ((q[6] - (0.5 * dot(u, v, w, q[1], q[2], q[3]))) - (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])))
	if !((d > 0.0) && (p > 0.0) && isfinite(p)) {
		fail()
	}
	return Row{d, u, v, w, q[4], q[5], p}
}

func fast(q Row) float64 {
	var d float64 = math.Sqrt(q[0])
	var x float64 = (0.75 / d)
	var y float64 = (q[4] / d)
	var z float64 = (q[5] / d)
	var aa float64 = (2.0 * (q[6] / q[0]))
	var bt float64 = ((y * y) + (z * z))
	var bb float64 = ((x * x) + bt)
	var scale float64 = math.Max(aa, bb)
	var a float64 = (aa / scale)
	var b float64 = (bb / scale)
	var diff float64 = (a - b)
	var disc float64 = math.Sqrt(((diff * diff) + (4.0 * (a * (bt / scale)))))
	return math.Max(math.Abs(x), (math.Sqrt(scale) * math.Sqrt((0.5 * ((a + b) + disc)))))
}

func pt(q Row) float64 {
	return (q[6] + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])))
}

func flux(q Row, c Row, p float64) Row {
	var u float64 = q[1]
	return Row{c[1], ((u * c[1]) + (p - 0.5625)), ((u * c[2]) - (0.75 * q[4])), ((u * c[3]) - (0.75 * q[5])), ((u * q[4]) - (0.75 * q[2])), ((u * q[5]) - (0.75 * q[3])), ((u * (c[6] + p)) - (0.75 * dot(u, q[2], q[3], 0.75, q[4], q[5])))}
}

func star(q Row, e float64, p float64, s float64, rm float64, sm float64, ps float64) Row {
	var u float64 = q[1]
	var gap float64 = (s - sm)
	var d float64 = (rm / gap)
	var mg float64 = (rm * gap)
	var den float64 = (mg - 0.5625)
	var fv float64 = 0.0
	var fb float64 = 1.0
	if (den != 0.0) && (math.Abs(den) >= (1e-12 * math.Max(math.Abs(mg), 0.5625))) {
		fv = ((0.75 * (sm - u)) / den)
		fb = (1.0 + ((rm * (sm - u)) / den))
	}
	var v float64 = (q[2] - (q[4] * fv))
	var w float64 = (q[3] - (q[5] * fv))
	var y float64 = (q[4] * fb)
	var z float64 = (q[5] * fb)
	var es float64 = ((((((s - u) * e) - (p * u)) + (ps * sm)) + (0.75 * (dot(u, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z)))) / gap)
	return Row{d, sm, v, w, y, z, es}
}

func inner(l Row, r Row, left bool, a float64, b float64) Row {
	var sm float64 = l[1]
	var q Row = choose(left, l, r)
	var m float64 = choose(left, a, (-b))
	var den float64 = (a + b)
	var v float64 = ((((a * l[2]) + (b * r[2])) + (r[4] - l[4])) / den)
	var w float64 = ((((a * l[3]) + (b * r[3])) + (r[5] - l[5])) / den)
	var y float64 = ((((a * r[4]) + (b * l[4])) + ((a * b) * (r[2] - l[2]))) / den)
	var z float64 = ((((a * r[5]) + (b * l[5])) + ((a * b) * (r[3] - l[3]))) / den)
	var e float64 = (q[6] - (m * (dot(sm, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z))))
	var d float64 = q[0]
	return Row{d, (d * sm), (d * v), (d * w), y, z, e}
}

func fan_con(q Row) Row {
	var d float64 = q[0]
	return Row{d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], q[6]}
}

func jump(f Row, a Row, q Row, s float64) Row {
	var out Row = zero_row()
	for j := 0; j < 7; j++ {
		out[j] = (f[j] + (s * (q[j] - a[j])))
	}
	return out
}

func same_row(a Row, b Row) bool {
	for j := 0; j < 7; j++ {
		if a[j] != b[j] {
			return false
		}
	}
	return true
}

func hlld(l Row, r Row) Row {
	var ul Row = encode(l)
	var p0 float64 = pt(l)
	var p1 float64 = pt(r)
	if same_row(l, r) {
		return flux(l, ul, p0)
	}
	var ur Row = encode(r)
	var c float64 = math.Max(fast(l), fast(r))
	var u float64 = l[1]
	var v float64 = r[1]
	var sl float64 = (math.Min(u, v) - c)
	var sr float64 = (math.Max(u, v) + c)
	var fl Row = flux(l, ul, p0)
	var fr Row = flux(r, ur, p1)
	if sl >= 0.0 {
		return fl
	}
	if sr <= 0.0 {
		return fr
	}
	var ml float64 = (l[0] * (sl - u))
	var mr float64 = (r[0] * (sr - v))
	var sm float64 = ((((mr * v) - (ml * u)) + (p0 - p1)) / (mr - ml))
	var ps float64 = (p0 + (ml * (sm - u)))
	var ql Row = star(l, ul[6], p0, sl, ml, sm, ps)
	var qr Row = star(r, ur[6], p1, sr, mr, sm, ps)
	if !((ql[0] > 0.0) && (qr[0] > 0.0)) {
		var out Row = zero_row()
		var sa float64 = (sr / (sr - sl))
		var sb float64 = (sl / (sr - sl))
		for j := 0; j < 7; j++ {
			out[j] = (((sa * fl[j]) - (sb * fr[j])) + ((sa * sl) * (ur[j] - ul[j])))
		}
		return out
	}
	var a float64 = math.Sqrt(ql[0])
	var b float64 = math.Sqrt(qr[0])
	var left bool = (sm >= 0.0)
	var si float64 = func() float64 {
		if left {
			return (sm - (0.75 / a))
		}
		return (sm + (0.75 / b))
	}()
	var q Row = fan_con(choose(left, ql, qr))
	var f1 Row = jump(choose(left, fl, fr), choose(left, ul, ur), q, choose(left, sl, sr))
	if (left && (si >= 0.0)) || ((!left) && (si <= 0.0)) {
		return f1
	}
	return jump(f1, q, inner(ql, qr, left, a, b), si)
}

func limited(l float64, c float64, r float64, sign float64) float64 {
	var a float64 = (c - l)
	var b float64 = (r - c)
	if (a > 0.0) && (b > 0.0) {
		return (c + (sign * math.Min(math.Min(a, b), (0.25*(a+b)))))
	}
	if (a < 0.0) && (b < 0.0) {
		return (c + (sign * math.Max(math.Max(a, b), (0.25*(a+b)))))
	}
	return (c + 0.0)
}

func clamp_cell(i int) int {
	if i < 0 {
		return 0
	}
	if i >= 400 {
		return 399
	}
	return i
}

func recon(g *Grid, i int, sign float64) Row {
	var j int = clamp_cell(i)
	var a int = clamp_cell((i - 1))
	var b int = clamp_cell((i + 1))
	var q Row = zero_row()
	for k := 0; k < 7; k++ {
		q[k] = limited(g[a][k], g[j][k], g[b][k], sign)
	}
	if (q[0] <= 0.0) || (q[6] <= 0.0) {
		return g[j]
	}
	return q
}

func prepare(u *Grid, out *Grid) {
	for i := 0; i < 400; i++ {
		out[i] = decode(u[i])
	}
}

func faces(q *Grid, out *Grid) {
	for i := 0; i < 401; i++ {
		out[i] = hlld(recon(q, (i-1), 1.0), recon(q, i, (-1.0)))
	}
}

func brio() int {
	var u Grid
	var q Grid
	var mid Grid
	var f Grid
	var l Row = Row{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0}
	var r Row = Row{0.125, 0.0, 0.0, 0.0, (-1.0), 0.0, 0.1}
	for i := 0; i < 400; i++ {
		u[i] = encode(choose((i < 200), l, r))
	}
	var lam float64 = (0.00025 / 0.0025)
	for _step := 0; _step < 250; _step++ {
		prepare(&u, &q)
		faces(&q, &f)
		for i := 0; i < 400; i++ {
			for j := 0; j < 7; j++ {
				mid[i][j] = (u[i][j] + (lam * (f[i][j] - f[(i + 1)][j])))
			}
		}
		prepare(&mid, &q)
		faces(&q, &f)
		for i := 0; i < 400; i++ {
			for j := 0; j < 7; j++ {
				var e float64 = (mid[i][j] + (lam * (f[i][j] - f[(i + 1)][j])))
				u[i][j] = ((0.5 * u[i][j]) + (0.5 * e))
			}
			decode(u[i])
		}
	}
	var s int = 2166136261
	for i := 0; i < 400; i++ {
		for j := 0; j < 7; j++ {
			s = hash_value(s, u[i][j])
		}
	}
	return s
}

func cross(a float64, b float64, y float64, z float64) float64 {
	return ((a * z) - (b * y))
}

func vay(s State) State {
	var x float64 = s[3]
	var y float64 = s[4]
	var z float64 = s[5]
	var g float64 = math.Sqrt((1.0 + dot(x, y, z, x, y, z)))
	var vx float64 = (x / g)
	var vy float64 = (y / g)
	var vz float64 = (z / g)
	var grad float64 = (0.015 * s[2])
	var bx float64 = (s[0] * (-grad))
	var by float64 = (s[1] * (-grad))
	var bz float64 = (1.0 + (grad * s[2]))
	var ax float64 = cross(vy, vz, by, bz)
	var ay float64 = cross(vz, vx, bz, bx)
	var az float64 = cross(vx, vy, bx, by)
	var k float64 = 0.00625
	ax = (x + (k * (0.012 + (0.012 + ax))))
	ay = (y + (k * ((-0.008) + ((-0.008) + ay))))
	az = (z + (k * (0.005 + (0.005 + az))))
	var a float64 = (k * bx)
	var b float64 = (k * by)
	var c float64 = (k * bz)
	var b2 float64 = dot(a, b, c, a, b, c)
	var sigma float64 = (0.5 * ((1.0 + dot(ax, ay, az, ax, ay, az)) - b2))
	var d float64 = dot(ax, ay, az, a, b, c)
	var det float64 = (b2 + (d * d))
	var root float64 = math.Sqrt(((sigma * sigma) + det))
	g = math.Sqrt(func() float64 {
		if sigma < 0.0 {
			return (det / (root - sigma))
		}
		return (root + sigma)
	}())
	a = (a / g)
	b = (b / g)
	c = (c / g)
	d = dot(ax, ay, az, a, b, c)
	var scale float64 = (1.0 / (1.0 + dot(a, b, c, a, b, c)))
	x = (scale * ((ax + cross(ay, az, b, c)) + (a * d)))
	y = (scale * ((ay + cross(az, ax, c, a)) + (b * d)))
	z = (scale * ((az + cross(ax, ay, a, b)) + (c * d)))
	g = (1.0 / math.Sqrt((1.0 + dot(x, y, z, x, y, z))))
	return State{(s[0] + (0.0125 * (x * g))), (s[1] + (0.0125 * (y * g))), (s[2] + (0.0125 * (z * g))), x, y, z}
}

func particle(i int) State {
	return State{(float64(((i % 17) - 8)) / 32.0), (float64(((i % 19) - 9)) / 32.0), (float64(((i % 23) - 11)) / 16.0), (0.2 + (float64((i % 31)) / 32.0)), (float64(((i % 29) - 14)) / 32.0), (0.3 + (float64((i % 37)) / 32.0))}
}

func ensemble() int {
	var h int = 2166136261
	for i := 0; i < 1000; i++ {
		var s State = particle(i)
		for _step := 0; _step < 500; _step++ {
			s = vay(s)
		}
		for j := 0; j < 6; j++ {
			h = hash_value(h, s[j])
		}
	}
	return h
}

func cdiv(x float64, y float64, a float64, b float64) Cx {
	if math.Abs(a) < math.Abs(b) {
		var r float64 = (a / b)
		var u float64 = (x / b)
		var v float64 = (y / b)
		var s float64 = (1.0 + (r * r))
		return Cx{(((u * r) + v) / s), (((v * r) - u) / s)}
	}
	var r0 float64 = (b / a)
	var u0 float64 = (x / a)
	var v0 float64 = (y / a)
	var s0 float64 = (1.0 + (r0 * r0))
	return Cx{((u0 + (v0 * r0)) / s0), ((v0 - (u0 * r0)) / s0)}
}

func upper(x float64, y float64) Cx {
	var d Cx = cdiv(1.0, 0.0, (5.825901260487881 + y), (-x))
	var a float64 = d[0]
	var b float64 = d[1]
	var u float64 = ((11.651802520975762 * a) - 1.0)
	var v float64 = (11.651802520975762 * b)
	var p float64 = 0.0
	var q float64 = 0.0
	for i := 0; i < 48; i++ {
		var nr float64 = (((u * p) - (v * q)) + COEFF[i])
		q = ((v * p) + (u * q))
		p = nr
	}
	var s float64 = ((a * a) - (b * b))
	var t float64 = (2.0 * (a * b))
	var wr float64 = ((p * s) - (q * t))
	var wi float64 = ((p * t) + (q * s))
	return Cx{((-b) - (3.544907701811032 * wi)), (a + (3.544907701811032 * wr))}
}

func zeta(x float64, y float64) Cx {
	if (math.Abs(x) < 8.0) && (math.Abs(y) < 0.00390625) {
		var a float64 = upper(x, 0.0)[0]
		var b float64 = (1.772453850905516 * math.Exp(((-x) * x)))
		var tr float64 = ((2.0 * y) * (x * b))
		var ti float64 = (((-2.0) * y) * (1.0 + (x * a)))
		var sr float64 = (a + tr)
		var si float64 = (b + ti)
		var pr float64 = a
		var pi float64 = b
		for n := 1; n < 11; n++ {
			var scale float64 = ((2.0 * y) / float64((n + 1)))
			var ar float64 = (scale * ((x * ti) + (y * pr)))
			var ai float64 = (scale * ((y * pi) - (x * tr)))
			pr = tr
			pi = ti
			tr = ar
			ti = ai
			sr = (sr + ar)
			si = (si + ai)
		}
		return Cx{sr, si}
	}
	var d Cx = upper(x, math.Abs(y))
	if y == 0.0 {
		return Cx{d[0], (1.772453850905516 * math.Exp(((-x) * x)))}
	}
	if y < 0.0 {
		var ex float64 = ((math.Abs(y) - math.Abs(x)) * (math.Abs(y) + math.Abs(x)))
		var angle float64 = ((-2.0) * (x * y))
		var amp float64 = (3.544907701811032 * math.Exp(ex))
		return Cx{(d[0] + (amp * (-math.Sin(angle)))), ((amp * math.Cos(angle)) - d[1])}
	}
	return d
}

func jet(x float64, y float64) Jet {
	var z Cx = zeta(x, y)
	var r float64 = (1.0 + ((x * z[0]) - (y * z[1])))
	var i float64 = ((x * z[1]) + (y * z[0]))
	return Jet{r, i, (z[0] - (2.0 * ((x * r) - (y * i)))), (z[1] - (2.0 * ((x * i) + (y * r))))}
}

func root(k float64) Cx {
	var k2 float64 = (k * k)
	var a float64 = (0.7071067811865475 / k)
	var x float64 = math.Sqrt((1.0 + (3.0 * k2)))
	var y float64 = ((-0.85) * k2)
	for _step := 0; _step < 49; _step++ {
		var f Jet = jet((x * a), (y * a))
		var r float64 = (k2 + f[0])
		var i float64 = f[1]
		var dx Cx = cdiv(r, i, (a * f[2]), (a * f[3]))
		if (y <= 0.0) && ((math.Abs(r) + math.Abs(i)) < (9e-14 * k2)) && (math.Abs(dx[0]) < (x * 2e-13)) {
			if (dx[1] == 0.0) || (math.Abs(dx[1]) < (1e-09 * math.Abs(y))) || ((y < (-1e-12)) && (math.Abs(dx[1]) < 1e-15)) {
				return Cx{x, y}
			}
		}
		var drift float64 = (math.Abs(dx[0]) + math.Abs(dx[1]))
		var radius float64 = (0.5 * x)
		var s float64 = func() float64 {
			if drift > radius {
				return (radius / drift)
			}
			return 1.0
		}()
		x = (x - (dx[0] * s))
		y = (y - (dx[1] * s))
	}
	fail()
	return Cx{0.0, 0.0}
}

func dispersion() int {
	var h int = 2166136261
	for i := 0; i < 20000; i++ {
		var x float64 = (float64(((i % 257) - 128)) / 32.0)
		var y float64 = (float64((((i / 257) % 47) - 20)) / 10.0)
		var z Cx = zeta(x, y)
		h = hash_value(hash_value(h, z[0]), z[1])
	}
	for i := 0; i < 200; i++ {
		var w Cx = root((0.16 + (float64(i) * 0.004)))
		h = hash_value(hash_value(h, w[0]), w[1])
	}
	return h
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	work := map[string]func() int{"brio": brio, "vay": ensemble, "disp": dispersion}[os.Args[1]]
	if work == nil {
		os.Exit(2)
	}
	start := time.Now()
	digest := work()
	elapsed := time.Since(start)
	fmt.Printf("%.9f %d\n", float64(elapsed.Nanoseconds())/1e6, digest)
}
