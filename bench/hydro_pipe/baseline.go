// Reference arm: dense GGA, subdivided GL8, and modified Picard/Thomas in float64.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func require(ok bool) {
	if !ok {
		panic("hydrology reference did not converge")
	}
}

func finite(x float64) bool { return !math.IsInf(x, 0) && !math.IsNaN(x) }

func mix(h int, x float64) int {
	return (((h * 65599) + int((0.5 + (1000000.0 * (x + 1000.0))))) % 1000000007)
}

func lanes(h int, a []float64, n int) int {
	v := int(h)
	for i := 0; i < n; i++ {
		v = mix(v, a[i])
	}
	return v
}

func nodes(d []float64, step int) {
	hour := int(step)
	if step >= 25 {
		hour = (49 - step)
	}
	for i := 1; i < 63; i++ {
		d[i] = ((0.001 + (2e-05 * float64((i % 9)))) * (0.85 + (0.02 * float64(hour))))
	}
}

func edge_setup(ends []int, geom []float64) {
	k := int(0)
	for i := 0; i < 64; i++ {
		if (i % 8) < 7 {
			ends[(2 * k)] = i
			ends[((2 * k) + 1)] = (i + 1)
			geom[(2 * k)] = 150.0
			geom[((2 * k) + 1)] = 0.2
			k = (k + 1)
		}
		if i < 56 {
			ends[(2 * k)] = i
			ends[((2 * k) + 1)] = (i + 8)
			geom[(2 * k)] = 180.0
			geom[((2 * k) + 1)] = 0.18
			k = (k + 1)
		}
	}
}

func hazen_g(geom []float64, k int, q float64) float64 {
	return (((10.67 * geom[(2*k)]) / (math.Pow(130.0, 1.852) * math.Pow(geom[((2*k)+1)], 4.871))) * math.Pow(math.Abs(q), 0.852))
}

func audit(ends []int, geom []float64, demand []float64, h []float64, q []float64, err []float64) {
	accum := make([]float64, 64)
	err[0] = 0.0
	err[1] = 0.0
	for k := 0; k < 112; k++ {
		i := int(ends[(2 * k)])
		j := int(ends[((2 * k) + 1)])
		flow := q[k]
		e := math.Abs(((hazen_g(geom, k, flow) * flow) - (h[i] - h[j])))
		require(finite(e))
		if e > err[1] {
			err[1] = e
		}
		accum[i] = (accum[i] + flow)
		accum[j] = (accum[j] - flow)
	}
	for i := 1; i < 63; i++ {
		e := math.Abs((accum[i] + demand[i]))
		require(finite(e))
		if e > err[0] {
			err[0] = e
		}
	}
}

func root(parent []int, start int) int {
	i := int(start)
	for parent[i] != i {
		i = parent[i]
	}
	return i
}

func certify(ends []int) {
	parent := make([]int, 65)
	for i := 1; i < 63; i++ {
		parent[i] = i
	}
	parent[0] = 64
	parent[63] = 64
	parent[64] = 64
	for k := 0; k < 112; k++ {
		a := int(root(parent, ends[(2*k)]))
		b := int(root(parent, ends[((2*k)+1)]))
		if a < b {
			parent[a] = b
		} else {
			parent[b] = a
		}
	}
	for i := 0; i < 64; i++ {
		require((root(parent, i) == 64))
	}
}

func stamp(ends []int, geom []float64, demand []float64, h []float64, q []float64, a []float64) {
	a[0] = 1.0
	a[((63 * 65) + 63)] = 1.0
	for i := 1; i < 63; i++ {
		a[((i * 65) + 64)] = (-demand[i])
	}
	for k := 0; k < 112; k++ {
		i := int(ends[(2 * k)])
		j := int(ends[((2 * k) + 1)])
		flow := q[k]
		g := hazen_g(geom, k, flow)
		slope := (1.852 * g)
		if slope < 1e-10 {
			slope = 1e-10
		}
		w := (1.0 / slope)
		v := (flow - (w * ((g * flow) - (h[i] - h[j]))))
		a[(4160 + (2 * k))] = w
		a[(4161 + (2 * k))] = v
		if (i != 0) && (i != 63) {
			a[((i * 65) + i)] = (a[((i*65)+i)] + w)
			a[((i * 65) + 64)] = (a[((i*65)+64)] - v)
		}
		if (j != 0) && (j != 63) {
			a[((j * 65) + j)] = (a[((j*65)+j)] + w)
			a[((j * 65) + 64)] = (a[((j*65)+64)] + v)
		}
		if (i != 0) && (i != 63) && (j != 0) && (j != 63) {
			a[((i * 65) + j)] = (a[((i*65)+j)] - w)
			a[((j * 65) + i)] = (a[((j*65)+i)] - w)
		}
	}
}

func subrow(a []float64, dst int, src int, n int, f float64) {
	for i := 0; i < n; i++ {
		a[dst+i] -= f * a[src+i]
	}
}

func schur(a []float64, dh []float64) {
	for k := 0; k < 64; k++ {
		off := int(((k * 65) + k))
		p := a[off]
		require(((p > 0.0) && finite(p)))
		for row := (k + 1); row < 64; row++ {
			dst := int(((row * 65) + k))
			f := (a[dst] / p)
			if f != 0.0 {
				subrow(a, (dst + 1), (off + 1), (64 - k), f)
			}
		}
	}
	i := int(63)
	for i >= 0 {
		off := int((i * 65))
		v := a[(off + 64)]
		for j := (i + 1); j < 64; j++ {
			v = (v - (a[(off+j)] * dh[j]))
		}
		dh[i] = (v / a[(off+i)])
		i = (i - 1)
	}
}

func pipe_step(ends []int, geom []float64, d []float64, h []float64, q []float64) {
	nh := make([]float64, 64)
	nq := make([]float64, 112)
	err := make([]float64, 2)
	for i := 0; i < 64; i++ {
		h[i] = 60.0
	}
	h[0] = 61.0
	h[63] = 58.0
	for k := 0; k < 112; k++ {
		q[k] = 0.001
	}
	audit(ends, geom, d, h, q, err)
	for it := 0; it < 201; it++ {
		a := make([]float64, 4384)
		stamp(ends, geom, d, h, q, a)
		certify(ends)
		if (err[0] < 2e-13) && (err[1] < 2e-13) {
			return
		}
		require((it < 200))
		dh := make([]float64, 64)
		schur(a, dh)
		scale := 1.0
		prev := (err[0] + err[1])
		for trial := 0; trial < 25; trial++ {
			require((trial < 24))
			for i := 0; i < 64; i++ {
				nh[i] = (h[i] + (scale * dh[i]))
			}
			for k := 0; k < 112; k++ {
				i := int(ends[(2 * k)])
				j := int(ends[((2 * k) + 1)])
				fresh := (a[(4161+(2*k))] + (a[(4160+(2*k))] * (dh[i] - dh[j])))
				nq[k] = (q[k] + (scale * (fresh - q[k])))
			}
			audit(ends, geom, d, nh, nq, err)
			if (err[0] + err[1]) < prev {
				for i := 0; i < 64; i++ {
					h[i] = nh[i]
				}
				for k := 0; k < 112; k++ {
					q[k] = nq[k]
				}
				break
			}
			scale = (scale * 0.5)
		}
	}
	require(false)
}

func pipe() int {
	ends := make([]int, 224)
	geom := make([]float64, 224)
	edge_setup(ends, geom)
	a := make([]float64, 64)
	b := make([]float64, 112)
	d := make([]float64, 64)
	ck := int(0)
	for i := 0; i < 50; i++ {
		nodes(d, i)
		pipe_step(ends, geom, d, a, b)
		ck = lanes(lanes(ck, a, 64), b, 112)
	}
	return ck
}

func exp_offset(s float64) float64 {
	if math.Abs(s) < 0.015625 {
		return (s * (1.0 + (s * (0.5 + (s * (0.16666666666666666 + (s * (0.041666666666666664 + (s * (0.008333333333333333 + (s * (0.001388888888888889 + (s * 0.0001984126984126984)))))))))))))
	}
	return (math.Exp(s) - 1.0)
}

func density(g []float64, s float64) float64 {
	delta := 0.0
	if math.Abs(s) < 1.0 {
		v := exp_offset(s)
		delta = (v * ((g[0] - g[1]) + (g[1] * (v / (1.0 + v)))))
	} else {
		delta = ((math.Exp((g[2] + s)) + math.Exp((g[3] - s))) - g[4])
	}
	return math.Exp((-delta))
}

func quad_pair(g []float64, c float64, h float64, x float64, w float64) float64 {
	d := (h * x)
	return (w * (density(g, (c-d)) + density(g, (c+d))))
}

func gauss8(g []float64, a float64, b float64) float64 {
	c := (0.5 * (a + b))
	v := (0.5 * (b - a))
	return (v * (((quad_pair(g, c, v, 0.1834346424956498, 0.362683783378362) + quad_pair(g, c, v, 0.525532409916329, 0.3137066458778873)) + quad_pair(g, c, v, 0.7966664774136267, 0.2223810344533745)) + quad_pair(g, c, v, 0.9602898564975363, 0.1012285362903763)))
}

func adaptive(g []float64, lo float64, hi float64, whole float64, tol float64, depth int) float64 {
	mid := (0.5 * (lo + hi))
	p := gauss8(g, lo, mid)
	q := gauss8(g, mid, hi)
	two := (p + q)
	if math.Abs((two - whole)) <= (tol + (4e-15 * math.Abs(two))) {
		return two
	}
	require((depth > 0))
	return (adaptive(g, lo, mid, p, (0.5*tol), (depth-1)) + adaptive(g, mid, hi, q, (0.5*tol), (depth-1)))
}

func hantush(u float64, rho float64) float64 {
	half := (rho * 0.5)
	a := half
	b := half
	if u > half {
		a = u
		b = (half * (half / a))
	}
	peak := (a + b)
	if peak > 745.1332191019412 {
		return 0.0
	}
	lh := (math.Log(rho) - 0.6931471805599453)
	la := lh
	lb := lh
	if u > half {
		la = math.Log(u)
		lb = ((2.0 * lh) - la)
	}
	g := []float64{a, b, la, lb, peak}
	cut := (peak + 42.0)
	lhi := math.Log((0.5 * (cut + math.Sqrt(((cut - rho) * (cut + rho))))))
	lo := (lb - lhi)
	hi := (lhi - la)
	if u > 0.0 {
		start := (math.Log(u) - la)
		if start > lo {
			lo = start
		}
	}
	acc := 0.0
	err := 0.0
	for lo < hi {
		right := (lo + 2.0)
		if right > hi {
			right = hi
		}
		y := (adaptive(g, lo, right, gauss8(g, lo, right), 2e-17, 14) - err)
		sum_next := (acc + y)
		err = ((sum_next - acc) - y)
		acc = sum_next
		lo = right
	}
	if peak > 700.0 {
		return math.Exp((math.Log(acc) - peak))
	}
	return (math.Exp((-peak)) * acc)
}

func well() int {
	rows := []float64{55.0, 130.0, 0.004, 0.0, (-80.0), (-30.0), 0.006, 15.0, 110.0, 220.0, 0.005, 30.0}
	ck := int(0)
	for i := 0; i < 5000; i++ {
		x := (0.25 + (2.0 * float64((i % 100))))
		y := (0.75 + (2.0 * float64((i / 100))))
		total := 0.0
		err := 0.0
		for j := 0; j < 3; j++ {
			off := int((4 * j))
			dx := (x - rows[off])
			dy := (y - rows[(off+1)])
			d2 := ((dx * dx) + (dy * dy))
			u := ((d2 / (1200.0 - rows[(off+3)])) * ((0.25 * 0.0015) / 0.02))
			v := ((((rows[(off+2)] / 0.02) * 0.07957747154594767) * hantush(u, (0.007*math.Sqrt(d2)))) - err)
			nxt := (total + v)
			err = ((nxt - total) - v)
			total = nxt
		}
		ck = mix(ck, total)
	}
	return ck
}

func log1p_small(x float64) float64 {
	y := (1.0 + x)
	if y == 1.0 {
		return x
	}
	return (math.Log(y) * (x / (y - 1.0)))
}

func minus_exp(x float64) float64 {
	if x < 0.001 {
		return (x * (1.0 - (x * (0.5 - (x * (0.16666666666666666 - (x * (0.041666666666666664 - (x * (0.008333333333333333 - (x * 0.001388888888888889)))))))))))
	}
	return (1.0 - math.Exp((-x)))
}

func retention(psi float64, p []float64, i int) {
	if psi >= 0.0 {
		p[i] = 0.41
		p[(i + 1)] = 1e-05
		p[(i + 2)] = 0.0
		return
	}
	n := 2.2
	m := ((n - 1.0) / n)
	lp := math.Log((-psi))
	u := (n * (math.Log(2.4) + lp))
	z := log1p_small(math.Exp((-math.Abs(u))))
	wet := z
	dry := z
	if u > 0.0 {
		wet = (u + z)
	}
	if u < 0.0 {
		dry = (z - u)
	}
	lse := ((-m) * wet)
	se := math.Exp(lse)
	d := (0.41 - 0.065)
	shape := minus_exp((m * dry))
	p[i] = (0.065 + (d * se))
	p[(i + 1)] = ((1e-05 * math.Sqrt(se)) * (shape * shape))
	p[(i + 2)] = (d * math.Exp(((math.Log((n - 1.0)) + lse) - (dry + lp))))
}

func face(ka float64, kb float64, a float64, b float64, dz float64, f []float64, i int) {
	g := (((0.5 * ka) + (0.5 * kb)) / dz)
	f[i] = ((-g) * ((b - a) + dz))
	f[(i + 1)] = g
}

func richards_step(x []float64, flux []float64) {
	base := make([]float64, 300)
	prop := make([]float64, 300)
	f := make([]float64, 202)
	tri := make([]float64, 200)
	boundary := make([]float64, 3)
	for k := 0; k < 100; k++ {
		retention(x[k], base, (k * 3))
	}
	for it := 0; it < 201; it++ {
		for k := 0; k < 100; k++ {
			retention(x[k], prop, (k * 3))
		}
		for i := 1; i < 100; i++ {
			face(prop[((3*i)-2)], prop[((3*i)+1)], x[(i-1)], x[i], 0.02, f, (2 * i))
		}
		retention((-0.2), boundary, 0)
		face(prop[298], boundary[1], x[99], (-0.2), 0.01, f, 200)
		stored := 0.0
		err := 0.0
		local := 0.0
		for i := 0; i < 100; i++ {
			dv := ((prop[(3*i)] - base[(3*i)]) * 0.02)
			e := math.Abs((dv - (2.0 * (f[(2*i)] - f[((2*i)+2)]))))
			if e > local {
				local = e
			}
			y := (dv - err)
			nxt := (stored + y)
			err = ((nxt - stored) - y)
			stored = nxt
		}
		if (math.Abs((stored - (2.0 * (f[0] - f[200])))) < 1e-13) && (local < 1e-13) {
			for i := 0; i < 101; i++ {
				flux[i] = f[(2 * i)]
			}
			return
		}
		require((it < 200))
		prev_g := 0.0
		prev_x := 0.0
		for i := 0; i < 100; i++ {
			j := int((2 * i))
			k := int((3 * i))
			gl := f[(j + 1)]
			gu := f[(j + 3)]
			rhs := ((f[j] - f[(j+2)]) - (0.01 * (prop[k] - base[k])))
			diag := (((0.01 * prop[(k+2)]) + gu) + (gl * (1.0 - prev_g)))
			require(((diag > 0.0) && finite(diag)))
			prev_x = ((rhs + (gl * prev_x)) / diag)
			prev_g = (gu / diag)
			if i == 99 {
				prev_g = 0.0
			}
			tri[j] = prev_g
			tri[(j + 1)] = prev_x
		}
		i := int(99)
		nxt := 0.0
		for i >= 0 {
			nxt = (tri[((2*i)+1)] + (tri[(2*i)] * nxt))
			x[i] = (x[i] + nxt)
			i = (i - 1)
		}
	}
	require(false)
}

func richards() int {
	p := make([]float64, 100)
	q := make([]float64, 101)
	for i := 0; i < 100; i++ {
		p[i] = (-0.5)
	}
	ck := int(0)
	for _i := 0; _i < 500; _i++ {
		richards_step(p, q)
		ck = lanes(lanes(ck, p, 100), q, 101)
	}
	return ck
}

func main() {
	name := os.Args[1]
	work := map[string]func() int{"pipe": pipe, "well": well, "richards": richards}[name]
	warm := work()
	start := time.Now()
	check := work()
	elapsed := time.Since(start).Nanoseconds()
	require(check == warm)
	fmt.Println(name, elapsed, check)
}
