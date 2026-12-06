// Scalar Go reference for the rational CAD benchmark.
package main

import (
	"fmt"
	"math"
	"time"
)

const N = 4096
const EVALS = 16384
const MASK = 4294967295
const SEED = 2166136261

var BEZIER = []float64{0, 0, 0, 0, 1, 1, 1, 1}
var DU = []int{0, 1, 0, 2, 1, 0}
var DV = []int{0, 0, 1, 0, 1, 2}

func finite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }
func min(a, b int) int {
	if a < b {
		return a
	}
	return b
}
func max(a, b int) int {
	if a > b {
		return a
	}
	return b
}

func term(x float64, a float64, d float64) float64 {
	var choice1 float64
	if (d == 0.0) || (a == 0.0) {
		choice1 = 0.0
	} else {
		choice1 = ((x / d) * a)
	}
	return choice1
}

func basis(k []float64, n int, u float64, order int, out []float64) int {
	var lo int = 3
	var hi int = n
	for (hi - lo) > 1 {
		var mid int = ((lo + hi) / 2)
		var choice2 bool
		if u == k[n] {
			choice2 = (k[mid] < u)
		} else {
			choice2 = (k[mid] <= u)
		}
		if choice2 {
			lo = mid
		} else {
			hi = mid
		}
	}
	var first int = (lo - 3)
	for i := 0; i < (4 * (order + 1)); i++ {
		out[i] = 0.0
	}
	out[3] = 1.0
	for d := 1; d < 4; d++ {
		for j := min(d, order); j > -(1); j-- {
			var choice3 int
			if j == 0 {
				choice3 = 0
			} else {
				choice3 = (j - 1)
			}
			var src int = (4 * choice3)
			for t := (3 - d); t < 4; t++ {
				var i int = (first + t)
				var choice4 float64
				if t == (3 - d) {
					choice4 = 0.0
				} else {
					choice4 = out[(src + t)]
				}
				var left float64 = choice4
				var choice5 float64
				if t == 3 {
					choice5 = 0.0
				} else {
					choice5 = out[((src + t) + 1)]
				}
				var right float64 = choice5
				var x float64 = k[i]
				var y float64 = k[(i + 1)]
				var a float64 = k[(i + d)]
				var z float64 = k[((i + d) + 1)]
				var choice6 float64
				if j == 0 {
					choice6 = (term((u-x), left, (a-x)) + term((z-u), right, (z-y)))
				} else {
					choice6 = (term(float64(d), left, (a-x)) - term(float64(d), right, (z-y)))
				}
				var val float64 = choice6
				out[((4 * j) + t)] = val
			}
		}
	}
	return first
}

func contract(b []float64, h []float64, row int, lane int, step int) float64 {
	if row != 0 {
		var x float64 = h[lane]
		if (x == h[(lane+step)]) && (x == h[(lane+(2*step))]) && (x == h[(lane+(3*step))]) {
			return 0.0
		}
	}
	var total float64 = 0.0
	for i := 0; i < 4; i++ {
		var a float64 = b[((4 * row) + i)]
		if a != 0.0 {
			total = (total + (a * h[(lane+(i*step))]))
		}
	}
	return total
}

func surface(h []float64, u float64, v float64, order int, d []float64) {
	var bu [12]float64
	var bv [12]float64
	var mid [48]float64
	var jet [24]float64
	basis(BEZIER[:], 4, u, order, bu[:])
	basis(BEZIER[:], 4, v, order, bv[:])
	for b := 0; b < (order + 1); b++ {
		for j := 0; j < 16; j++ {
			mid[((16 * b) + j)] = contract(bv[:], h[:], b, ((16 * (j / 4)) + (j % 4)), 4)
		}
	}
	var choice7 int
	if order == 0 {
		choice7 = 1
	} else {
		choice7 = 6
	}
	var blocks int = choice7
	for i := 0; i < blocks; i++ {
		for c := 0; c < 4; c++ {
			jet[((4 * i) + c)] = contract(bu[:], mid[:], DU[i], ((16 * DV[i]) + c), 4)
		}
	}
	for i := 0; i < blocks; i++ {
		for c := 0; c < 3; c++ {
			var a float64 = jet[((4 * i) + c)]
			if i > 0 {
				a = (a - (jet[((4*i)+3)] * d[c]))
			}
			if i == 3 {
				a = (a - ((2.0 * jet[7]) * d[(3+c)]))
			}
			if i == 4 {
				a = (a - (jet[7] * d[(6+c)]))
				a = (a - (jet[11] * d[(3+c)]))
			}
			if i == 5 {
				a = (a - ((2.0 * jet[11]) * d[(6+c)]))
			}
			d[((3 * i) + c)] = (a / jet[3])
		}
	}
}

func dot(x float64, y float64, z float64, v []float64, i int) float64 {
	return (((x * v[i]) + (y * v[(i+1)])) + (z * v[(i+2)]))
}

func jetdot(d []float64, i int, j int) float64 {
	return dot(d[i], d[(i+1)], d[(i+2)], d[:], j)
}

func norm(x float64, y float64, z float64) float64 {
	return math.Sqrt((((x * x) + (y * y)) + (z * z)))
}

func distance(p []float64, a int, q []float64, b int) float64 {
	return norm((p[a] - q[b]), (p[(a+1)] - q[(b+1)]), (p[(a+2)] - q[(b+2)]))
}

func forms(d []float64, o []float64) {
	var lu float64 = norm(d[3], d[4], d[5])
	var lv float64 = norm(d[6], d[7], d[8])
	var x float64 = (d[3] / lu)
	var y float64 = (d[4] / lu)
	var z float64 = (d[5] / lu)
	var a float64 = (d[6] / lv)
	var b float64 = (d[7] / lv)
	var c float64 = (d[8] / lv)
	var nx float64 = ((y * c) - (z * b))
	var ny float64 = ((z * a) - (x * c))
	var nz float64 = ((x * b) - (y * a))
	var n float64 = norm(nx, ny, nz)
	nx = (nx / n)
	ny = (ny / n)
	nz = (nz / n)
	o[0] = nx
	o[1] = ny
	o[2] = nz
	o[3] = jetdot(d[:], 3, 3)
	o[4] = jetdot(d[:], 3, 6)
	o[5] = jetdot(d[:], 6, 6)
	o[6] = (0.0 - dot(nx, ny, nz, d[:], 9))
	o[7] = (0.0 - dot(nx, ny, nz, d[:], 12))
	o[8] = (0.0 - dot(nx, ny, nz, d[:], 15))
	var aa float64 = ((o[6] / lu) / lu)
	var bb float64 = ((o[7] / lu) / lv)
	var cc float64 = ((o[8] / lv) / lv)
	var co float64 = ((o[4] / lu) / lv)
	var den float64 = (n * n)
	o[9] = (((aa * cc) - (bb * bb)) / den)
	o[10] = ((0.5 * ((aa + cc) - (2.0 * (bb * co)))) / den)
}

func clamp(x float64) float64 {
	var choice8 float64
	if x < 0.0 {
		choice8 = 0.0
	} else {
		var choice9 float64
		if x > 1.0 {
			choice9 = 1.0
		} else {
			choice9 = x
		}
		choice8 = choice9
	}
	return choice8
}

func locked(x float64, g float64) bool {
	return (((x == 0.0) && (g > 0.0)) || ((x == 1.0) && (g < 0.0)))
}

func project_local(h []float64, q []float64, i int, start_distance float64, out []float64) {
	var u float64 = (float64((i / 5)) / 4.0)
	var v float64 = (float64((i % 5)) / 4.0)
	var best float64 = start_distance
	var p [3]float64
	var d [18]float64
	for _it := 0; _it < 32; _it++ {
		surface(h[:], u, v, 2, d[:])
		var x float64 = (d[0] - q[0])
		var y float64 = (d[1] - q[1])
		var z float64 = (d[2] - q[2])
		var gu float64 = dot(x, y, z, d[:], 3)
		var gv float64 = dot(x, y, z, d[:], 6)
		var e float64 = jetdot(d[:], 3, 3)
		var f float64 = jetdot(d[:], 3, 6)
		var g float64 = jetdot(d[:], 6, 6)
		var h0 float64 = (e + dot(x, y, z, d[:], 9))
		var h1 float64 = (f + dot(x, y, z, d[:], 12))
		var h2 float64 = (g + dot(x, y, z, d[:], 15))
		var lu bool = locked(u, gu)
		var lv bool = locked(v, gv)
		var good bool = ((h0 > 0.0) && (h2 > 0.0) && (((h0 * h2) - (h1 * h1)) > 0.0))
		var damp float64 = (1e-08 * (e + g))
		var choice10 float64
		if good {
			choice10 = h0
		} else {
			choice10 = (e + damp)
		}
		var aa float64 = choice10
		var choice11 float64
		if good {
			choice11 = h1
		} else {
			choice11 = f
		}
		var bb float64 = choice11
		var choice12 float64
		if good {
			choice12 = h2
		} else {
			choice12 = (g + damp)
		}
		var cc float64 = choice12
		var det float64 = ((aa * cc) - (bb * bb))
		var choice13 float64
		if lu {
			choice13 = 0.0
		} else {
			var choice14 float64
			if lv {
				choice14 = (gu / aa)
			} else {
				choice14 = (((cc * gu) - (bb * gv)) / det)
			}
			choice13 = choice14
		}
		var du float64 = choice13
		var choice15 float64
		if lv {
			choice15 = 0.0
		} else {
			var choice16 float64
			if lu {
				choice16 = (gv / cc)
			} else {
				choice16 = (((aa * gv) - (bb * gu)) / det)
			}
			choice15 = choice16
		}
		var dv float64 = choice15
		var eps float64 = 8.881784197001252e-16
		var resolved bool = ((du >= -(eps)) && (du <= eps) && (dv >= -(eps)) && (dv <= eps))
		if !(finite(du)) || !(finite(dv)) || resolved {
			break
		}
		var moved bool = false
		for _j := 0; _j < 16; _j++ {
			var nu float64 = clamp((u - du))
			var nv float64 = clamp((v - dv))
			if (nu == u) && (nv == v) {
				break
			}
			surface(h[:], nu, nv, 0, p[:])
			var err float64 = distance(p[:], 0, q[:], 0)
			if finite(err) && ((err - best) <= (eps * best)) {
				best = err
				u = nu
				v = nv
				moved = true
				break
			}
			du = (du * 0.5)
			dv = (dv * 0.5)
		}
		if !(moved) {
			break
		}
	}
	out[0] = u
	out[1] = v
	surface(h[:], u, v, 0, p[:])
	for i := 0; i < 3; i++ {
		out[(2 + i)] = p[i]
	}
	out[5] = best
}

func in_region(i int, group int) bool {
	var u int = (i / 5)
	var v int = (i % 5)
	if group == 1 {
		return ((u > 0) && (u < 4) && (v > 0) && (v < 4))
	}
	if group == 2 {
		return (u == 0)
	}
	if group == 3 {
		return (u == 4)
	}
	if group == 4 {
		return (v == 0)
	}
	return (v == 4)
}

func refine(h []float64, q []float64, i int, d float64, out []float64, scratch []float64) {
	project_local(h[:], q[:], i, d, scratch[:])
	if scratch[5] < out[5] {
		for j := 0; j < 6; j++ {
			out[j] = scratch[j]
		}
	}
}

func project(h []float64, q []float64, out []float64) {
	var distances [25]float64
	var seen [25]float64
	var p [3]float64
	var scratch [6]float64
	var scale float64 = 1e+100
	for i := 0; i < 25; i++ {
		var u float64 = (float64((i / 5)) / 4.0)
		var v float64 = (float64((i % 5)) / 4.0)
		surface(h[:], u, v, 0, p[:])
		var d float64 = distance(p[:], 0, q[:], 0)
		distances[i] = d
		if d < scale {
			scale = d
		}
	}
	out[5] = 1e+100
	for group := 1; group < 6; group++ {
		var chosen int = -(1)
		var lowest float64 = 1e+100
		for i := 0; i < 25; i++ {
			if in_region(i, group) && (distances[i] < lowest) {
				lowest = distances[i]
				chosen = i
			}
		}
		if (chosen >= 0) && (seen[chosen] == 0.0) {
			seen[chosen] = 1.0
			refine(h[:], q[:], chosen, lowest, out[:], scratch[:])
		}
	}
	for i := 0; i < 25; i++ {
		if (seen[i] == 0.0) && ((distances[i] - scale) <= (8.881784197001252e-16 * scale)) {
			refine(h[:], q[:], i, distances[i], out[:], scratch[:])
		}
	}
}

func slot(row int, col int) int {
	return ((7 * row) + ((col - row) + 3))
}

func interpolate(points []float64, knots []float64, out []float64) {
	var sites [N]float64
	var a [(7 * N)]float64
	var rhs [(3 * N)]float64
	var v [4]float64
	for i := 1; i < N; i++ {
		sites[i] = (sites[(i-1)] + distance(points[:], (3*i), points[:], (3*(i-1))))
	}
	var total float64 = sites[(N - 1)]
	for i := 1; i < N; i++ {
		sites[i] = (sites[i] / total)
	}
	for i := 0; i < (N + 4); i++ {
		var choice17 float64
		if i < 4 {
			choice17 = 0.0
		} else {
			var choice18 float64
			if i >= N {
				choice18 = 1.0
			} else {
				choice18 = (((sites[(i-3)] + sites[(i-2)]) + sites[(i-1)]) / 3.0)
			}
			choice17 = choice18
		}
		knots[i] = choice17
	}
	for i := 0; i < N; i++ {
		var first int = basis(knots[:], N, sites[i], 0, v[:])
		if !(((i - 3) <= first) && (first <= i)) {
			panic("benchmark invariant")
		}
		for j := 0; j < 4; j++ {
			a[slot(i, (first+j))] = v[j]
		}
		for c := 0; c < 3; c++ {
			rhs[((3 * i) + c)] = points[((3 * i) + c)]
		}
	}
	for k := 0; k < N; k++ {
		var pivot float64 = a[slot(k, k)]
		if !(finite(pivot) && (pivot != 0.0)) {
			panic("benchmark invariant")
		}
		for i := (k + 1); i < min(N, (k+4)); i++ {
			var m float64 = (a[slot(i, k)] / pivot)
			for j := (k + 1); j < min(N, (k+4)); j++ {
				a[slot(i, j)] = (a[slot(i, j)] - (m * a[slot(k, j)]))
			}
			for c := 0; c < 3; c++ {
				rhs[((3 * i) + c)] = (rhs[((3*i)+c)] - (m * rhs[((3*k)+c)]))
			}
		}
	}
	for k := (N - 1); k > -(1); k-- {
		for c := 0; c < 3; c++ {
			rhs[((3 * k) + c)] = (rhs[((3*k)+c)] / a[slot(k, k)])
		}
		for i := (k - 1); i > max(-(1), (k-4)); i-- {
			for c := 0; c < 3; c++ {
				rhs[((3 * i) + c)] = (rhs[((3*i)+c)] - (a[slot(i, k)] * rhs[((3*k)+c)]))
			}
		}
		for c := 0; c < 3; c++ {
			out[((4 * k) + c)] = rhs[((3 * k) + c)]
		}
		out[((4 * k) + 3)] = 1.0
	}
}

func quant(h int, x float64) int {
	if !(finite(x) && (x > -(1000.0)) && (x < 1000.0)) {
		panic("benchmark invariant")
	}
	return (((65599 * h) + int(math.Floor((0.5 + (100000.0 * x))))) & MASK)
}

func digest(h int, v []float64, lo int, hi int) int {
	var total int = h
	for i := lo; i < hi; i++ {
		total = quant(total, v[i])
	}
	return total
}

func eval_grid(patch []float64) int {
	var total int = SEED
	var p [3]float64
	var d [18]float64
	var f [11]float64
	for i := 0; i < 128; i++ {
		for j := 0; j < 128; j++ {
			var u float64 = (float64(i) / 127.0)
			var v float64 = (float64(j) / 127.0)
			surface(patch[:], u, v, 0, p[:])
			surface(patch[:], u, v, 2, d[:])
			forms(d[:], f[:])
			total = digest(digest(digest(total, p[:], 0, 3), f[:], 0, 3), f[:], 9, 11)
		}
	}
	return total
}

func interpolate_grid(points []float64) int {
	var total int = SEED
	var knots [(N + 4)]float64
	var h [(4 * N)]float64
	var b [4]float64
	var d [3]float64
	interpolate(points[:], knots[:], h[:])
	for i := 0; i < EVALS; i++ {
		var j int = (4 * basis(knots[:], N, (float64(i)/16383.0), 0, b[:]))
		var w float64 = contract(b[:], h[:], 0, (j + 3), 4)
		for c := 0; c < 3; c++ {
			d[c] = (contract(b[:], h[:], 0, (j+c), 4) / w)
		}
		total = digest(total, d[:], 0, 3)
	}
	return total
}

func project_grid(h []float64) int {
	var total int = SEED
	var q [3]float64
	var d [6]float64
	for i := 0; i < 1000; i++ {
		q[0] = (0.15 + (0.7 * (float64((i % 997)) / 997.0)))
		q[1] = (0.15 + (0.7 * (float64(((i * 67) % 991)) / 991.0)))
		q[2] = 0.55
		project(h[:], q[:], d[:])
		total = digest(total, d[:], 0, 6)
	}
	return total
}

func control_net() []float64 {
	var patch [64]float64
	for i := 0; i < 16; i++ {
		var x float64 = (float64((i / 4)) / 3.0)
		var y float64 = (float64((i % 4)) / 3.0)
		var z float64 = (0.2 * ((x * x) + (y * y)))
		var w float64 = (1.0 + (0.05 * float64((i % 5))))
		patch[(4 * i)] = (w * x)
		patch[((4 * i) + 1)] = (w * y)
		patch[((4 * i) + 2)] = (w * z)
		patch[((4 * i) + 3)] = w
	}
	return patch[:]
}

func interpolation_input() []float64 {
	var points [(3 * N)]float64
	for i := 0; i < N; i++ {
		var x float64 = (float64(i) / 4095.0)
		var y float64 = (x * x)
		points[(3 * i)] = x
		points[((3 * i) + 1)] = y
		points[((3 * i) + 2)] = (x * y)
	}
	return points[:]
}

func main() {
	patch, points := control_net(), interpolation_input()
	t0 := time.Now()
	a := eval_grid(patch)
	t1 := time.Now()
	b := interpolate_grid(points)
	t2 := time.Now()
	c := project_grid(patch)
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c)
}
