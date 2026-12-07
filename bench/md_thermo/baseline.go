// Fixed-size scalar reference kernels, shared algorithm with baseline.py.
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"time"
)

func b_require(x bool) {
	if !x {
		panic("benchmark fixture invariant failed")
	}
}
func b_clamp(x, l, h float64) float64 { return max(l, min(h, x)) }

func b_wrap(x float64) float64 {
	if (0.0 <= x) && (x < 11.0) {
		return x
	}
	var y float64 = (x - (11.0 * math.Floor((x / 11.0))))
	if y < 0.0 {
		var r float64 = (y + 11.0)
		if r < 11.0 {
			return r
		}
		return 0.0
	}
	if y >= 11.0 {
		return 0.0
	}
	return y
}

func b_image(d float64) float64 {
	if d > 5.5 {
		return (d - 11.0)
	}
	if d < (-5.5) {
		return (d + 11.0)
	}
	return d
}

func b_center(q []float64, o int) int {
	var x int = min(3, int(((q[o] / 11.0) * 4.0)))
	var y int = min(3, int(((q[(o+1)] / 11.0) * 4.0)))
	var z int = min(3, int(((q[(o+2)] / 11.0) * 4.0)))
	return (x + (4 * (y + (4 * z))))
}

func b_neighbor(c int, d int) int {
	if d == 0 {
		return c
	}
	if d == 1 {
		return ((c + 1) & 3)
	}
	return ((c + 3) & 3)
}

func b_accum(out []float64, i int, x float64) {
	var y float64 = (x - out[(i+10)])
	var old float64 = out[i]
	var s float64 = (old + y)
	out[i] = s
	out[(i + 10)] = ((s - old) - y)
}

func b_pair(q []float64, i int, j int, wc float64, fc float64, out []float64) {
	var x float64 = b_image((q[i] - q[j]))
	var y float64 = b_image((q[(i+1)] - q[(j+1)]))
	var z float64 = b_image((q[(i+2)] - q[(j+2)]))
	var d2 float64 = (((x * x) + (y * y)) + (z * z))
	if d2 >= 6.25 {
		return
	}
	var rr float64 = math.Sqrt(d2)
	var ir float64 = (1.0 / rr)
	var p float64 = (1.0 / d2)
	var s float64 = ((p * p) * p)
	var d float64 = ((24.0 * ir) * (s * ((2.0 * s) - 1.0)))
	var a float64 = (ir * (d - fc))
	var fx float64 = (a * x)
	var fy float64 = (a * y)
	var fz float64 = (a * z)
	out[i] += fx
	out[(i + 1)] += fy
	out[(i + 2)] += fz
	out[j] -= fx
	out[(j + 1)] -= fy
	out[(j + 2)] -= fz
	b_accum(out, 1500, ((((4.0 * s) * (s - 1.0)) - wc) + ((rr - 2.5) * fc)))
	b_accum(out, 1501, (x * fx))
	b_accum(out, 1502, (x * fy))
	b_accum(out, 1503, (x * fz))
	b_accum(out, 1504, (y * fx))
	b_accum(out, 1505, (y * fy))
	b_accum(out, 1506, (y * fz))
	b_accum(out, 1507, (z * fx))
	b_accum(out, 1508, (z * fy))
	b_accum(out, 1509, (z * fz))
}

func b_forces(q []float64, w []float64, links []int32, out []float64) {
	for i := 0; i < 1520; i++ {
		out[i] = 0.0
	}
	for i := 0; i < 64; i++ {
		links[i] = int32((-1))
	}
	for i := 0; i < 1500; i++ {
		w[i] = b_wrap(q[i])
	}
	for i := 0; i < 500; i++ {
		var a int = (499 - i)
		var cell int = b_center(w, (3 * a))
		links[(64 + a)] = int32(int(links[cell]))
		links[cell] = int32(a)
	}
	var sc float64 = ((0.16 * 0.16) * 0.16)
	var wc float64 = ((4.0 * sc) * (sc - 1.0))
	var fc float64 = ((24.0 * 0.4) * (sc * ((2.0 * sc) - 1.0)))
	for i := 0; i < 500; i++ {
		var home int = b_center(w, (3 * i))
		for dz := 0; dz < 3; dz++ {
			var cz int = b_neighbor((home / 16), dz)
			for dy := 0; dy < 3; dy++ {
				var cy int = b_neighbor(((home / 4) & 3), dy)
				for dx := 0; dx < 3; dx++ {
					var cx int = b_neighbor((home & 3), dx)
					var j int = int(links[(cx + (4 * (cy + (4 * cz))))])
					for j >= 0 {
						if i < j {
							b_pair(w, (3 * i), (3 * j), wc, fc, out)
						}
						j = int(links[(64 + j)])
					}
				}
			}
		}
	}
}

func b_next_seed(seed int) int {
	return ((48271 * seed) % 2147483647)
}

func b_kinetic(v []float64) float64 {
	var k float64 = 0.0
	for i := 0; i < 500; i++ {
		var o int = (3 * i)
		k += (((v[o] * v[o]) + (v[(o+1)] * v[(o+1)])) + (v[(o+2)] * v[(o+2)]))
	}
	return (0.5 * k)
}

func b_trajectory(q0 []float64, v0 []float64, steps int, stochastic bool, out []float64) {
	q := make([]float64, 1500)
	v := make([]float64, 1500)
	w := make([]float64, 1500)
	f := make([]float64, 1520)
	links := make([]int32, 564)
	for i := 0; i < 1500; i++ {
		q[i] = q0[i]
		v[i] = v0[i]
	}
	var seed int = 16271
	var dt float64 = 0.002
	var h float64 = 0.001
	var decay float64 = math.Exp(((-0.8) * dt))
	var sd float64 = math.Sqrt((0.7 * (1.0 - math.Exp(((-1.6) * dt)))))
	b_forces(q, w, links, f)
	var e0 float64 = (b_kinetic(v) + f[1500])
	var drift float64 = 0.0
	var km float64 = 0.0
	var um float64 = 0.0
	for step := 0; step < steps; step++ {
		for i := 0; i < 1500; i++ {
			v[i] += (h * f[i])
		}
		if stochastic {
			for i := 0; i < 1500; i++ {
				q[i] += (h * v[i])
			}
			for i := 0; i < 750; i++ {
				seed = b_next_seed(seed)
				var rr float64 = math.Sqrt(((-2.0) * math.Log((float64(seed) * 4.656612875245797e-10))))
				seed = b_next_seed(seed)
				var a float64 = (float64(seed) * 2.9258361598967697e-09)
				v[(2 * i)] = ((decay * v[(2*i)]) + (sd * (rr * math.Cos(a))))
				v[((2 * i) + 1)] = ((decay * v[((2*i)+1)]) + (sd * (rr * math.Sin(a))))
			}
			for i := 0; i < 1500; i++ {
				q[i] += (h * v[i])
			}
		} else {
			for i := 0; i < 1500; i++ {
				q[i] += (dt * v[i])
			}
		}
		b_forces(q, w, links, f)
		for i := 0; i < 1500; i++ {
			v[i] += (h * f[i])
		}
		var ke float64 = b_kinetic(v)
		var u float64 = f[1500]
		drift = max(drift, math.Abs(((ke + u) - e0)))
		km += ((ke - km) / float64((step + 1)))
		um += ((u - um) / float64((step + 1)))
	}
	out[4510] = e0
	out[4511] = drift
	out[4512] = km
	out[4513] = um
	for i := 0; i < 1500; i++ {
		out[i] = q[i]
		out[(1500 + i)] = v[i]
	}
	for i := 0; i < 1510; i++ {
		out[(3000 + i)] = f[i]
	}
}

func b_row(dot []float64, x []float64, o int) float64 {
	var r float64 = 0.0
	for j := 0; j < 6; j++ {
		r += (dot[(o+j)] * x[j])
	}
	return r
}

func b_polynomial(z float64, b float64, c float64, d float64) float64 {
	return ((z * ((z * (z + b)) + c)) + d)
}

func b_polish(z0 float64, b float64, c float64, d float64) float64 {
	var z float64 = z0
	for i := 0; i < 3; i++ {
		var der float64 = ((z * ((3.0 * z) + (2.0 * b))) + c)
		if der != 0.0 {
			var step float64 = (b_polynomial(z, b, c, d) / der)
			if math.Abs(step) < (1e-08 + (0.25 * math.Abs(z))) {
				z -= step
			}
		}
	}
	return z
}

func b_cbrt(x float64) float64 {
	if x == 0.0 {
		return 0.0
	}
	var a float64 = math.Abs(x)
	var y float64 = math.Exp((math.Log(a) / 3.0))
	var u float64 = (((2.0 * y) + (a / (y * y))) / 3.0)
	if x < 0.0 {
		return (-u)
	}
	return u
}

func b_attraction(a float64, b float64, z float64) float64 {
	var den float64 = (z - (0.41421356237309503 * b))
	var x float64 = ((2.82842712474619 * b) / den)
	if x < 1e-08 {
		return ((a / den) * (1.0 - (0.5 * x)))
	}
	return ((a / den) * (math.Log1p(x) / x))
}

func b_gibbs(a float64, b float64, z float64) float64 {
	return (((z - 1.0) - math.Log((z - b))) - b_attraction(a, b, z))
}

func b_eos_root(a float64, b float64, phase int) float64 {
	var c2 float64 = ((2.0 * b) - (1.0 + b))
	var c1 float64 = (a + ((-(b * b)) - ((2.0 * b) * (1.0 + b))))
	var c0 float64 = (-(((-(b * b)) * (1.0 + b)) + (a * b)))
	var t float64 = (c2 / 3.0)
	var p float64 = ((c1 - (c2 * t)) / 3.0)
	var q float64 = ((-0.5) * (c0 + (t * ((2.0 * (t * t)) - c1))))
	var disc float64 = ((q * q) + (p * (p * p)))
	if (p < 0.0) && (disc <= 0.0) {
		var rad float64 = (2.0 * math.Sqrt((-p)))
		var t0 float64 = (math.Atan2(math.Sqrt(max(0.0, (-disc))), q) / 3.0)
		var z0 float64 = b_polish(((rad * math.Cos((t0 + 2.0943951023931957))) - t), c2, c1, c0)
		var z1 float64 = b_polish(((rad * math.Cos((t0 - 2.0943951023931957))) - t), c2, c1, c0)
		var z2 float64 = b_polish(((rad * math.Cos(t0)) - t), c2, c1, c0)
		var l float64 = z0
		if l <= b {
			l = z1
		}
		if l <= b {
			l = z2
		}
		if phase < 0 {
			return l
		}
		if (phase == 0) && (b_gibbs(a, b, l) < b_gibbs(a, b, z2)) {
			return l
		}
		return z2
	}
	var s float64 = math.Sqrt(max(0.0, disc))
	if q < 0.0 {
		s = (-s)
	}
	var u float64 = b_cbrt((q + s))
	var v float64 = 0.0
	if u != 0.0 {
		v = ((-p) / u)
	}
	return b_polish(((u + v) - t), c2, c1, c0)
}

func b_phase_state(aa []float64, bb []float64, dd []float64, rt float64, x []float64, phase int, phi []float64) float64 {
	ab := make([]float64, 6)
	var a float64 = 0.0
	var b float64 = 0.0
	var d float64 = 0.0
	for i := 0; i < 6; i++ {
		ab[i] = b_row(aa, x, (6 * i))
		a += (x[i] * ab[i])
		b += (x[i] * bb[i])
		d += (x[i] * b_row(dd, x, (6*i)))
	}
	var z float64 = b_eos_root(a, b, phase)
	b_require((z > b))
	var lg float64 = math.Log((z - b))
	var l float64 = b_attraction(a, b, z)
	for i := 0; i < 6; i++ {
		var bi float64 = (bb[i] / b)
		phi[i] = (((bi * (z - 1.0)) - lg) - (l * ((2.0 * (ab[i] / a)) - bi)))
	}
	var dl float64 = ((d / a) * l)
	phi[6] = (rt * (((z - 1.0) - l) + dl))
	phi[7] = (8.31446261815324 * (lg + dl))
	return z
}

func b_weights(z []float64, w []float64, f []float64, sign float64, out []float64) {
	var s float64 = 0.0
	for i := 0; i < 6; i++ {
		out[i] = (z[i] * math.Exp(b_clamp((sign*(w[i]-f[i])), (-500.0), 500.0)))
		s += out[i]
	}
	for i := 0; i < 6; i++ {
		out[i] /= s
	}
}

func b_tangent_gap(z []float64, trial []float64, lf []float64, phi []float64) float64 {
	var tpd float64 = 0.0
	for i := 0; i < 6; i++ {
		tpd += (trial[i] * ((math.Log(trial[i]) - math.Log(z[i])) + (phi[i] - lf[i])))
	}
	return tpd
}

func b_unstable(aa []float64, bb []float64, dd []float64, rt float64, z []float64, lf []float64, wilson []float64, phase int) bool {
	old := make([]float64, 6)
	new := make([]float64, 6)
	phi := make([]float64, 8)
	zero := make([]float64, 6)
	b_weights(z, wilson, zero, float64(phase), old)
	for k := 0; k < 140; k++ {
		b_phase_state(aa, bb, dd, rt, old, 0, phi)
		if b_tangent_gap(z, old, lf, phi) < (-1e-10) {
			return true
		}
		b_weights(z, lf, phi, 1.0, new)
		var d float64 = 0.0
		var dz float64 = 0.0
		for i := 0; i < 6; i++ {
			d = max(d, math.Abs((old[i] - new[i])))
			dz = max(dz, math.Abs((z[i] - new[i])))
			old[i] = new[i]
		}
		if (d < 1e-09) || (dz < 1e-09) {
			return false
		}
	}
	b_require(false)
	return false
}

func b_rr(z []float64, k []float64, b float64) float64 {
	var f float64 = 0.0
	for i := 0; i < 6; i++ {
		f += (z[i] * ((k[i] - 1.0) / ((1.0 - b) + (b * k[i]))))
	}
	return f
}

func b_rr_beta(z []float64, k []float64) float64 {
	var l float64 = 0.0
	var h float64 = 1.0
	var b float64 = 0.5
	for step := 0; step < 80; step++ {
		var f float64 = 0.0
		var d float64 = 0.0
		for i := 0; i < 6; i++ {
			var r float64 = ((k[i] - 1.0) / ((1.0 - b) + (b * k[i])))
			var v float64 = (z[i] * r)
			f += v
			d -= (v * r)
		}
		if math.Abs(f) < 1e-16 {
			return b
		}
		if f > 0.0 {
			l = b
		}
		if f < 0.0 {
			h = b
		}
		var mid float64 = (0.5 * (l + h))
		if (mid == l) || (mid == h) {
			return mid
		}
		var v0 float64 = (b - (f / d))
		b = mid
		if (v0 > l) && (v0 < h) {
			b = v0
		}
	}
	return b
}

func b_flash(c []float64, z []float64, temp float64, pres float64, o int, out []float64) {
	a := make([]float64, 6)
	bb := make([]float64, 6)
	aa := make([]float64, 36)
	dd := make([]float64, 36)
	slope := make([]float64, 6)
	var rt float64 = (8.31446261815324 * temp)
	w := make([]float64, 6)
	k := make([]float64, 6)
	x := make([]float64, 6)
	y := make([]float64, 6)
	l := make([]float64, 8)
	v := make([]float64, 8)
	for i := 0; i < 6; i++ {
		var tr float64 = (temp / c[(3*i)])
		var pc float64 = c[((3 * i) + 1)]
		var om float64 = c[((3 * i) + 2)]
		var kap float64 = (0.37464 + (om * (1.54226 - (0.26992 * om))))
		var s float64 = (1.0 + (kap * (1.0 - math.Sqrt(tr))))
		var p float64 = (pres / pc)
		var base float64 = (math.Sqrt((0.4572355289213822 * p)) / tr)
		a[i] = (base * math.Abs(s))
		var sign float64 = (-0.5)
		if s < 0.0 {
			sign = 0.5
		}
		slope[i] = (sign * (base * (kap * math.Sqrt(tr))))
		bb[i] = (0.07779607390388846 * (p / tr))
		w[i] = b_clamp(((math.Log(pc) - math.Log(pres)) + ((5.373 * (1.0 + om)) * (1.0 - (c[(3*i)] / temp)))), (-40.0), 40.0)
	}
	for i := 0; i < 6; i++ {
		for j := 0; j < 6; j++ {
			aa[((6 * i) + j)] = (a[i] * a[j])
			dd[((6 * i) + j)] = ((a[i] * slope[j]) + (a[j] * slope[i]))
		}
	}
	lf := make([]float64, 8)
	b_phase_state(aa, bb, dd, rt, z, 0, lf)
	var uv bool = b_unstable(aa, bb, dd, rt, z, lf, w, 1)
	if !uv {
		uv = b_unstable(aa, bb, dd, rt, z, lf, w, (-1))
	}
	b_require(uv)
	for t := 0; t < 140; t++ {
		for i := 0; i < 6; i++ {
			k[i] = math.Exp(b_clamp(w[i], (-60.0), 60.0))
		}
		b_require(((b_rr(z, k, 0.0) > 0.0) && (b_rr(z, k, 1.0) < 0.0)))
		var beta float64 = b_rr_beta(z, k)
		for i := 0; i < 6; i++ {
			x[i] = (z[i] / ((1.0 - beta) + (beta * k[i])))
			y[i] = (k[i] * x[i])
		}
		var lz float64 = b_phase_state(aa, bb, dd, rt, x, 0, l)
		var vz float64 = b_phase_state(aa, bb, dd, rt, y, 0, v)
		var err float64 = 0.0
		var sep float64 = 0.0
		for i := 0; i < 6; i++ {
			var eq float64 = (l[i] - v[i])
			err = max(err, math.Abs((w[i] - eq)))
			sep = max(sep, math.Abs((x[i] - y[i])))
			w[i] = eq
		}
		b_require((sep >= 1e-08))
		if err < 2e-12 {
			var dg float64 = (((1.0 - beta) * b_tangent_gap(z, x, lf, l)) + (beta * b_tangent_gap(z, y, lf, v)))
			b_require(((dg < 0.0) && (lz <= vz)))
			out[o] = beta
			out[(o + 1)] = lz
			out[(o + 2)] = vz
			for i := 0; i < 6; i++ {
				out[((o + 3) + i)] = x[i]
				out[((o + 9) + i)] = y[i]
			}
			out[(o + 15)] = l[6]
			out[(o + 16)] = l[7]
			out[(o + 17)] = v[6]
			out[(o + 18)] = v[7]
			return
		}
	}
	b_require(false)
}

func b_flash_batch(c []float64, z []float64, n int, out []float64) {
	for i := 0; i < n; i++ {
		var temp float64 = (276.0 + (float64((i % 32)) * 0.25))
		var press float64 = (1590000.0 + (float64(((i / 32) % 64)) * 5000.0))
		b_flash(c, z, temp, press, (19 * i), out)
	}
}

func b_digest(a []float64, n int, scale float64) int {
	var h int = 2166136261
	for i := 0; i < n; i++ {
		var q int = int((a[i] * scale))
		h = (((h ^ (q & 4294967295)) * 16777619) & 4294967295)
	}
	return h
}

func main() {
	bytes, err := os.ReadFile(os.Args[1])
	b_require(err == nil && len(bytes) == 3024*8)
	d := make([]float64, 3024)
	for i := range d {
		d[i] = math.Float64frombits(binary.LittleEndian.Uint64(bytes[8*i:]))
		b_require(!math.IsNaN(d[i]) && !math.IsInf(d[i], 0))
	}
	q, v, c, z := d[:1500], d[1500:3000], d[3000:3018], d[3018:]
	a, b, batch := make([]float64, 4514), make([]float64, 4514), make([]float64, 38000)
	b_trajectory(q, v, 1, false, a)
	b_trajectory(q, v, 1, true, b)
	b_flash_batch(c, z, 1, batch)
	t0 := time.Now()
	b_trajectory(q, v, 100, false, a)
	t1 := time.Now()
	b_trajectory(q, v, 80, true, b)
	t2 := time.Now()
	b_flash_batch(c, z, 2000, batch)
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(),
		b_digest(a, 4514, 1e5), b_digest(b, 4514, 1e5), b_digest(batch, 38000, 1e6))
}
