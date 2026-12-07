// Scalar packed baseline: Householder SR-UKF/URTS, bootstrap PF and Joseph EKF IMM.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func require(ok bool) {
	if !ok {
		panic("loss of positive definiteness or invalid mode")
	}
}
func advance_rng(z uint64) uint64 { return z + 0x9e3779b97f4a7c15 }
func uniform(z uint64) float64 {
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return float64((z^(z>>31))>>11) / 9007199254740992.0
}

func copy_span(a []float64, i int, b []float64, j int, n int) {
	for k := 0; k < n; k++ {
		b[(j + k)] = a[(i + k)]
	}
}

func mm(a []float64, b []float64, out []float64, m int, n int, p int, transpose int) {
	for i := 0; i < m; i++ {
		for j := 0; j < p; j++ {
			var s float64 = 0.0
			for k := 0; k < n; k++ {
				var index int = ((k * p) + j)
				if transpose == 1 {
					index = ((j * n) + k)
				}
				s += (a[((i*n)+k)] * b[index])
			}
			out[((i * p) + j)] = s
		}
	}
}

func ident(out []float64, n int, variance float64) {
	for i := 0; i < n; i++ {
		out[(i * (n + 1))] = variance
	}
}

func sym(a []float64, n int) {
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			var v float64 = ((0.5 * a[((i*n)+j)]) + (0.5 * a[((j*n)+i)]))
			a[((i * n) + j)] = v
			a[((j * n) + i)] = v
		}
	}
}

func chol(a []float64, l []float64, n int) {
	for i := 0; i < n; i++ {
		for j := 0; j < (i + 1); j++ {
			var v float64 = a[((i * n) + j)]
			for k := 0; k < j; k++ {
				v -= (l[((i*n)+k)] * l[((j*n)+k)])
			}
			if i == j {
				require(v > 0.0)
				l[((i * n) + j)] = math.Sqrt(v)
			} else {
				l[((i * n) + j)] = (v / l[((j*n)+j)])
			}
		}
	}
}

func solve(b []float64, l []float64, x []float64, rows int, n int) {
	for i := 0; i < rows; i++ {
		for j := 0; j < n; j++ {
			var v float64 = b[((i * n) + j)]
			for k := 0; k < j; k++ {
				v -= (l[((j*n)+k)] * x[((i*n)+k)])
			}
			x[((i * n) + j)] = (v / l[((j*n)+j)])
		}
		for z := 0; z < n; z++ {
			var j int = ((n - 1) - z)
			var v float64 = x[((i * n) + j)]
			for k := (j + 1); k < n; k++ {
				v -= (l[((k*n)+j)] * x[((i*n)+k)])
			}
			x[((i * n) + j)] = (v / l[((j*n)+j)])
		}
	}
}

func likelihood(d []float64, l []float64, n int) float64 {
	u := make([]float64, n)
	var ds float64 = 0.0
	var s float64 = 0.0
	for i := 0; i < n; i++ {
		var v float64 = d[i]
		for j := 0; j < i; j++ {
			v -= (l[((i*n)+j)] * u[j])
		}
		u[i] = (v / l[((i*n)+i)])
		ds += (u[i] * u[i])
		s += math.Log(l[((i * n) + i)])
	}
	return ((-0.5) * ((float64(n) * 1.8378770664093453) + ((2.0 * s) + ds)))
}

func noise(t int, j int) float64 {
	return (float64((((73 * t) + (j * 31)) % 91)) - 45.0)
}

func wrap(x float64) float64 {
	if x >= 3.141592653589793 {
		return (x - 6.283185307179586)
	}
	if x < (-3.141592653589793) {
		return (x + 6.283185307179586)
	}
	return x
}

func radar_f(x []float64, y []float64) {
	y[0] = (((0.997 * x[0]) + (0.1 * x[3])) + 0.12)
	y[1] = (((0.997 * x[1]) + (0.1 * x[4])) + 0.04)
	y[2] = (((0.997 * x[2]) + (0.1 * x[5])) + 0.025)
	for i := 3; i < 6; i++ {
		y[i] = (0.96 * x[i])
	}
}

func radar_h(x []float64, y []float64) {
	var xy float64 = ((x[0] * x[0]) + (x[1] * x[1]))
	y[0] = math.Sqrt((xy + (x[2] * x[2])))
	y[1] = math.Atan2(x[1], x[0])
	y[2] = math.Atan2(x[2], math.Sqrt(xy))
}

func radar_fixture(ys []float64) {
	x := []float64{30.0, 11.0, 7.0, 0.28, (-0.12), 0.06}
	tmp := make([]float64, 6)
	obs := make([]float64, 3)
	for t := 0; t < 2000; t++ {
		radar_f(x, tmp)
		copy_span(tmp, 0, x, 0, 6)
		radar_h(x, obs)
		ys[(3 * t)] = (obs[0] + (0.001 * noise(t, 0)))
		ys[((3 * t) + 1)] = (obs[1] + (6e-05 * noise(t, 1)))
		ys[((3 * t) + 2)] = (obs[2] + (6e-05 * noise(t, 2)))
	}
}

func rank(l []float64, x []float64, n int, sign float64) {
	for j := 0; j < n; j++ {
		var a float64 = x[j]
		if a != 0.0 {
			var d float64 = l[((j * n) + j)]
			var q float64 = math.Hypot(d, a)
			if sign < 0.0 {
				var mag float64 = math.Abs(a)
				require(mag < d)
				q = (math.Sqrt((d - mag)) * (math.Sqrt(d) * math.Sqrt((1.0 + (mag / d)))))
			}
			var c float64 = (d / q)
			var s float64 = (a / q)
			l[((j * n) + j)] = q
			for i := (j + 1); i < n; i++ {
				var e float64 = l[((i * n) + j)]
				l[((i * n) + j)] = ((c * e) + ((sign * s) * x[i]))
				x[i] = ((c * x[i]) - (s * e))
			}
		}
	}
}

func qr(d []float64, rn []float64, l []float64, n int, p int, w float64, w0 float64) {
	var rows int = (p + (2 * n))
	a := make([]float64, (rows * p))
	for i := 0; i < p; i++ {
		for j := 0; j < p; j++ {
			a[((i * p) + j)] = rn[((j * p) + i)]
		}
	}
	var wt float64 = math.Sqrt(w)
	for i := 0; i < ((2 * n) * p); i++ {
		a[((p * p) + i)] = (wt * d[(p+i)])
	}
	v := make([]float64, rows)
	for j := 0; j < p; j++ {
		var h float64 = 0.0
		for i := j; i < rows; i++ {
			h = math.Hypot(h, a[((i*p)+j)])
		}
		var s float64 = 1.0
		var u float64 = a[((j * p) + j)]
		if u < 0.0 {
			s = (-1.0)
		}
		for i := j; i < rows; i++ {
			v[i] = (a[((i*p)+j)] / h)
		}
		v[j] += s
		var tau float64 = (1.0 / (1.0 + (math.Abs(u) / h)))
		for k := (j + 1); k < p; k++ {
			var dot float64 = 0.0
			for i := j; i < rows; i++ {
				dot += (a[((i*p)+k)] * v[i])
			}
			for i := j; i < rows; i++ {
				a[((i * p) + k)] -= ((tau * dot) * v[i])
			}
		}
		a[((j * p) + j)] = ((-s) * h)
	}
	cv := make([]float64, p)
	for i := 0; i < p; i++ {
		for j := 0; j < (i + 1); j++ {
			var sign float64 = 1.0
			if a[((j*p)+j)] < 0.0 {
				sign = (-1.0)
			}
			l[((i * p) + j)] = (sign * a[((j*p)+i)])
		}
		cv[i] = (math.Sqrt(math.Abs(w0)) * d[i])
	}
	var sign0 float64 = 1.0
	if w0 < 0.0 {
		sign0 = (-1.0)
	}
	rank(l, cv, p, sign0)
}

func udiff(a float64, b float64, mode int, j int) float64 {
	var d float64 = (a - b)
	if mode == 1 && j > 0 {
		return wrap(d)
	}
	return d
}

func transform(mode int, x []float64, l []float64, rn []float64, mean []float64, root []float64, cross []float64, n int, p int) {
	var scale float64 = (0.25 * float64(n))
	var gamma float64 = math.Sqrt(scale)
	var w float64 = (0.5 / scale)
	var w0 float64 = (-0.25)
	a := make([]float64, (((2 * n) + 1) * n))
	b := make([]float64, (((2 * n) + 1) * p))
	cur := make([]float64, n)
	cy := make([]float64, p)
	for i := 0; i < ((2 * n) + 1); i++ {
		if i == 0 {
			copy_span(x, 0, cur, 0, n)
		} else {
			var sign float64 = gamma
			if (i % 2) == 0 {
				sign = (-gamma)
			}
			for j := 0; j < n; j++ {
				cur[j] = (x[j] + (sign * l[((j*n)+((i-1)/2))]))
			}
		}
		if mode == 0 {
			radar_f(cur, cy)
		} else {
			radar_h(cur, cy)
		}
		for j := 0; j < n; j++ {
			a[((i * n) + j)] = (cur[j] - x[j])
		}
		copy_span(cy, 0, b, (i * p), p)
	}
	for j := 0; j < p; j++ {
		var z float64 = 0.0
		for k := 0; k < n; k++ {
			var i int = (1 + (2 * k))
			z += (udiff(b[((i*p)+j)], b[j], mode, j) + udiff(b[(((i+1)*p)+j)], b[j], mode, j))
		}
		mean[j] = (b[j] + (w * z))
	}
	for i := 0; i < ((2 * n) + 1); i++ {
		for j := 0; j < p; j++ {
			b[((i * p) + j)] = udiff(b[((i*p)+j)], mean[j], mode, j)
		}
	}
	qr(b, rn, root, n, p, w, w0)
	for i := 0; i < n; i++ {
		for j := 0; j < p; j++ {
			var s float64 = 0.0
			for k := 1; k < ((2 * n) + 1); k++ {
				s += (a[((k*n)+i)] * b[((k*p)+j)])
			}
			cross[((i * p) + j)] = ((w * s) + (w0 * (a[i] * b[j])))
		}
	}
}

func radar_work(ys []float64, out []float64) {
	x := []float64{30.25, 11.0, 7.0, 0.28, (-0.12), 0.06}
	l := make([]float64, 36)
	ident(l, 6, math.Sqrt(0.2))
	q := make([]float64, 36)
	r := make([]float64, 9)
	ident(q, 6, 0.02)
	r[0] = 0.125
	r[4] = 0.005
	r[8] = 0.005
	tx := make([]float64, (2000 * 6))
	tl := make([]float64, (2000 * 36))
	tp := make([]float64, (2000 * 6))
	tr := make([]float64, (2000 * 36))
	tc := make([]float64, (2000 * 36))
	var ll float64 = 0.0
	var c float64 = 0.0
	for t := 0; t < 2000; t++ {
		xp := make([]float64, 6)
		lp := make([]float64, 36)
		cp := make([]float64, 36)
		y := make([]float64, 3)
		sy := make([]float64, 9)
		cross := make([]float64, 18)
		d := make([]float64, 3)
		gain := make([]float64, 18)
		u := make([]float64, 18)
		col := make([]float64, 6)
		shift := make([]float64, 6)
		transform(0, x, l, q, xp, lp, cp, 6, 6)
		transform(1, xp, lp, r, y, sy, cross, 6, 3)
		for j := 0; j < 3; j++ {
			d[j] = udiff(ys[((3*t)+j)], y[j], 1, j)
		}
		solve(cross, sy, gain, 6, 3)
		mm(gain, d, shift, 6, 3, 1, 0)
		mm(gain, sy, u, 6, 3, 3, 0)
		for i := 0; i < 6; i++ {
			x[i] = (xp[i] + shift[i])
		}
		copy_span(lp, 0, l, 0, 36)
		for j := 0; j < 3; j++ {
			for i := 0; i < 6; i++ {
				col[i] = u[((i * 3) + j)]
			}
			rank(l, col, 6, (-1.0))
		}
		copy_span(xp, 0, tp, (6 * t), 6)
		copy_span(lp, 0, tr, (36 * t), 36)
		copy_span(cp, 0, tc, (36 * t), 36)
		copy_span(x, 0, tx, (6 * t), 6)
		copy_span(l, 0, tl, (36 * t), 36)
		var llinc float64 = (likelihood(d, sy, 3) - c)
		var s float64 = (ll + llinc)
		c = ((s - ll) - llinc)
		ll = s
		out[0] += x[0]
		out[1] += (l[0] * l[0])
	}
	out[2] = ll
	smooth := make([]float64, (2000 * 6))
	copy_span(x, 0, smooth, (1999 * 6), 6)
	for i := 0; i < 1999; i++ {
		var t int = (1998 - i)
		xp := make([]float64, 6)
		lp := make([]float64, 36)
		cp := make([]float64, 36)
		lf := make([]float64, 36)
		dx := make([]float64, 6)
		shift := make([]float64, 6)
		gain := make([]float64, 36)
		pp := make([]float64, 36)
		ps := make([]float64, 36)
		pf := make([]float64, 36)
		tmp := make([]float64, 36)
		nc := make([]float64, 36)
		copy_span(tp, ((t + 1) * 6), xp, 0, 6)
		copy_span(tr, ((t + 1) * 36), lp, 0, 36)
		copy_span(tc, ((t + 1) * 36), cp, 0, 36)
		copy_span(tl, (t * 36), lf, 0, 36)
		for j := 0; j < 6; j++ {
			dx[j] = (x[j] - xp[j])
		}
		solve(cp, lp, gain, 6, 6)
		mm(gain, dx, shift, 6, 6, 1, 0)
		mm(lp, lp, pp, 6, 6, 6, 1)
		mm(l, l, ps, 6, 6, 6, 1)
		mm(lf, lf, pf, 6, 6, 6, 1)
		for j := 0; j < 36; j++ {
			ps[j] -= pp[j]
		}
		mm(gain, ps, tmp, 6, 6, 6, 0)
		mm(tmp, gain, nc, 6, 6, 6, 1)
		for j := 0; j < 36; j++ {
			nc[j] += pf[j]
		}
		sym(nc, 6)
		chol(nc, l, 6)
		for j := 0; j < 6; j++ {
			x[j] = (tx[((t*6)+j)] + shift[j])
		}
		copy_span(x, 0, smooth, (t * 6), 6)
	}
	for t := 0; t < 2000; t++ {
		out[3] += smooth[((t * 6) + 2)]
	}
}

func pf_f(x []float64, z []float64, dst []float64) {
	dst[0] = ((x[0] + (0.25 * x[2])) + (0.045 * z[0]))
	dst[1] = ((x[1] + (0.25 * x[3])) + (0.045 * z[1]))
	dst[2] = ((0.98 * x[2]) + (0.025 * z[2]))
	dst[3] = ((0.98 * x[3]) + (0.025 * z[3]))
}

func pf_h(x []float64, y []float64) {
	y[0] = math.Atan2(x[1], x[0])
	y[1] = math.Atan2((x[1] - 3.0), (x[0] - 24.0))
}

func pf_fixture(ys []float64, flat []float64) {
	x := []float64{12.0, (-4.0), 0.12, 0.18}
	for i := 0; i < 8000; i++ {
		for j := 0; j < 4; j++ {
			flat[((4 * i) + j)] = (x[j] + (0.01 * (float64((((29 * i) + (31 * j)) % 101)) - 50.0)))
		}
	}
	z := make([]float64, 4)
	next := make([]float64, 4)
	out := make([]float64, 2)
	for t := 0; t < 100; t++ {
		pf_f(x, z, next)
		copy_span(next, 0, x, 0, 4)
		pf_h(x, out)
		for j := 0; j < 2; j++ {
			ys[((t * 2) + j)] = (out[j] + (0.0005 * noise(t, j)))
		}
	}
}

func pf_work(ys []float64, flat []float64, out []float64) {
	var n int = 8000
	bank := make([]float64, (n * 4))
	nxt := make([]float64, (n * 4))
	lw := make([]float64, n)
	w := make([]float64, n)
	obs_log := make([]float64, n)
	z := make([]float64, 4)
	x := make([]float64, 4)
	y := make([]float64, 2)
	dst := make([]float64, 4)
	var state uint64 = 7654
	var uni float64 = (-math.Log(float64(n)))
	copy_span(flat, 0, bank, 0, (n * 4))
	for i := 0; i < n; i++ {
		lw[i] = uni
	}
	for t := 0; t < 100; t++ {
		var peak float64 = (-1e+300)
		var anchor float64 = (-1e+300)
		for i := 0; i < n; i++ {
			for j := 0; j < 4; j++ {
				state = advance_rng(state)
				var u float64 = (1.0 - uniform(state))
				state = advance_rng(state)
				var v float64 = (1.0 - uniform(state))
				z[j] = (math.Sqrt(((-2.0) * math.Log(u))) * math.Cos((6.283185307179586 * v)))
			}
			copy_span(bank, (i * 4), x, 0, 4)
			pf_f(x, z, dst)
			copy_span(dst, 0, nxt, (4 * i), 4)
			pf_h(dst, y)
			var e0 float64 = wrap((ys[(2*t)] - y[0]))
			var e1 float64 = wrap((ys[((2*t)+1)] - y[1]))
			var d float64 = (4.153587480698636 - (200.0 * ((e0 * e0) + (e1 * e1))))
			obs_log[i] = d
			if d > anchor {
				anchor = d
			}
		}
		for i := 0; i < n; i++ {
			lw[i] += (obs_log[i] - anchor)
			if lw[i] > peak {
				peak = lw[i]
			}
		}
		var total float64 = 0.0
		var ss float64 = 0.0
		var c float64 = 0.0
		var cc float64 = 0.0
		for j := 0; j < n; j++ {
			var i int = ((n - 1) - j)
			var d float64 = math.Exp((lw[i] - peak))
			var a float64 = (d - c)
			var aa float64 = ((d * d) - cc)
			var v float64 = (total + a)
			var vv float64 = (ss + aa)
			c = ((v - total) - a)
			cc = ((vv - ss) - aa)
			total = v
			ss = vv
		}
		var lm float64 = math.Log(total)
		var ess float64 = ((total * total) / ss)
		mean := make([]float64, 4)
		cov := make([]float64, 16)
		var mass float64 = 0.0
		var cm float64 = 0.0
		for i := 0; i < n; i++ {
			lw[i] = ((lw[i] - peak) - lm)
			var v float64 = math.Exp(lw[i])
			w[i] = v
			var a float64 = (v - cm)
			var s float64 = (mass + a)
			cm = ((s - mass) - a)
			mass = s
			for j := 0; j < 4; j++ {
				mean[j] += (v * nxt[((4*i)+j)])
			}
		}
		for i := 0; i < n; i++ {
			for j := 0; j < 4; j++ {
				var u float64 = (w[i] * (nxt[((4*i)+j)] - mean[j]))
				for k := 0; k < (j + 1); k++ {
					cov[((j * 4) + k)] += (u * (nxt[((4*i)+k)] - mean[k]))
					cov[((k * 4) + j)] = cov[((j * 4) + k)]
				}
			}
		}
		out[0] += mean[0]
		out[1] += cov[0]
		out[2] += (anchor + (peak + lm))
		out[3] += (ess / float64(n))
		if ess < (0.65 * float64(n)) {
			state = advance_rng(state)
			var u float64 = uniform(state)
			var pick int = 0
			var edge float64 = w[0]
			for i := 0; i < n; i++ {
				var pos float64 = (mass * ((float64(i) + u) / float64(n)))
				for (pick+1) < n && pos >= edge {
					pick += 1
					edge += w[pick]
				}
				copy_span(nxt, (4 * pick), bank, (4 * i), 4)
				lw[i] = uni
			}
		} else {
			copy_span(nxt, 0, bank, 0, (n * 4))
		}
	}
}

func imm_matrix(kind int, f []float64) {
	for i := 0; i < 25; i++ {
		f[i] = 0.0
	}
	var a float64 = 0.25
	var b float64 = 0.0
	var s float64 = 0.0
	var c float64 = 1.0
	if kind == 2 {
		s = math.Sin(0.045)
		c = math.Cos(0.045)
		a = (s / 0.18)
		b = ((1.0 - c) / 0.18)
	}
	f[0] = 1.0
	f[6] = 1.0
	f[2] = a
	f[3] = (-b)
	f[7] = b
	f[8] = a
	f[12] = c
	f[13] = (-s)
	f[17] = s
	f[18] = c
	f[24] = 0.98
	if kind == 1 {
		f[4] = 0.03125
		f[9] = 0.015625
		f[14] = 0.25
		f[19] = 0.125
		f[24] = 0.998
	}
}

func imm_fixture(ys []float64, mats []float64) {
	f := make([]float64, 25)
	for i := 0; i < 3; i++ {
		imm_matrix(i, f)
		copy_span(f, 0, mats, (i * 25), 25)
	}
	x := []float64{12.0, (-4.0), 0.8, 0.35, 0.08}
	q := make([]float64, 5)
	for t := 0; t < 2000; t++ {
		var j int = ((t % 180) / 60)
		copy_span(mats, (j * 25), f, 0, 25)
		mm(f, x, q, 5, 5, 1, 0)
		copy_span(q, 0, x, 0, 5)
		for i := 0; i < 2; i++ {
			ys[((2 * t) + i)] = (x[i] + (0.002 * noise(t, i)))
		}
	}
}

func ekf(f []float64, x []float64, p []float64, ll []float64, y []float64, post []float64, cov []float64) {
	xp := make([]float64, 5)
	w := make([]float64, 25)
	pp := make([]float64, 25)
	cm := make([]float64, 10)
	s := make([]float64, 4)
	sl := make([]float64, 4)
	j := make([]float64, 10)
	d := make([]float64, 2)
	v := make([]float64, 5)
	a := make([]float64, 25)
	mm(f, x, xp, 5, 5, 1, 0)
	mm(f, p, w, 5, 5, 5, 0)
	mm(w, f, pp, 5, 5, 5, 1)
	for i := 0; i < 5; i++ {
		pp[(i * 6)] += 0.0004
	}
	sym(pp, 5)
	for i := 0; i < 5; i++ {
		for k := 0; k < 2; k++ {
			cm[((i * 2) + k)] = pp[((i * 5) + k)]
		}
	}
	s[0] = (pp[0] + 0.04)
	s[1] = pp[1]
	s[2] = pp[5]
	s[3] = (pp[6] + 0.04)
	chol(s, sl, 2)
	d[0] = (y[0] - xp[0])
	d[1] = (y[1] - xp[1])
	solve(cm, sl, j, 5, 2)
	mm(j, d, v, 5, 2, 1, 0)
	for i := 0; i < 5; i++ {
		post[i] = (xp[i] + v[i])
		a[(i * 5)] = (-j[(i * 2)])
		a[((i * 5) + 1)] = (-j[((i * 2) + 1)])
		a[(i * 6)] += 1.0
		cm[(i * 2)] = (j[(i*2)] * 0.04)
		cm[((i * 2) + 1)] = (j[((i*2)+1)] * 0.04)
	}
	mm(a, pp, w, 5, 5, 5, 0)
	mm(w, a, cov, 5, 5, 5, 1)
	mm(cm, j, w, 5, 2, 5, 1)
	for i := 0; i < 25; i++ {
		cov[i] += w[i]
	}
	sym(cov, 5)
	ll[0] = likelihood(d, sl, 2)
}

func mix(xs []float64, ps []float64, w []float64, x []float64, p []float64) {
	for j := 0; j < 5; j++ {
		var s float64 = 0.0
		for i := 0; i < 3; i++ {
			s += (w[i] * xs[((i*5)+j)])
		}
		x[j] = s
	}
	for j := 0; j < 5; j++ {
		for k := 0; k < (j + 1); k++ {
			var v float64 = 0.0
			for i := 0; i < 3; i++ {
				var dx float64 = (xs[((i*5)+j)] - x[j])
				var dy float64 = (xs[((i*5)+k)] - x[k])
				v += ((w[i] * ps[(((i*25)+(j*5))+k)]) + ((w[i] * dx) * dy))
			}
			p[((j * 5) + k)] = v
			p[((k * 5) + j)] = v
		}
	}
}

func lse(a []float64, out []float64, n int) float64 {
	var peak float64 = a[0]
	for i := 1; i < n; i++ {
		if a[i] > peak {
			peak = a[i]
		}
	}
	var s float64 = 0.0
	for i := 0; i < n; i++ {
		s += math.Exp((a[i] - peak))
	}
	var z float64 = math.Log(s)
	for i := 0; i < n; i++ {
		out[i] = ((a[i] - peak) - z)
	}
	return (peak + z)
}

func imm_work(ys []float64, mats []float64, out []float64) {
	x := []float64{12.0, (-4.0), 0.8, 0.35, 0.08}
	states := make([]float64, 15)
	covs := make([]float64, 75)
	logmu := make([]float64, 3)
	markov := make([]float64, 9)
	for i := 0; i < 3; i++ {
		copy_span(x, 0, states, (5 * i), 5)
		logmu[i] = math.Log((1.0 / 3.0))
		for j := 0; j < 5; j++ {
			covs[((25 * i) + (6 * j))] = 0.1
		}
		for j := 0; j < 3; j++ {
			var v float64 = 0.004
			if i == j {
				v = 0.992
			}
			markov[((i * 3) + j)] = math.Log(v)
		}
	}
	for t := 0; t < 2000; t++ {
		projected := make([]float64, 3)
		ll := make([]float64, 3)
		post := make([]float64, 15)
		cv := make([]float64, 75)
		input := make([]float64, 3)
		ln := make([]float64, 3)
		w := make([]float64, 3)
		f := make([]float64, 25)
		y := make([]float64, 2)
		pm := make([]float64, 25)
		px := make([]float64, 5)
		upd := make([]float64, 5)
		pc := make([]float64, 25)
		one := make([]float64, 1)
		copy_span(ys, (2 * t), y, 0, 2)
		var top float64 = (-1e+300)
		for k := 0; k < 3; k++ {
			for j := 0; j < 3; j++ {
				input[j] = (logmu[j] + markov[((j*3)+k)])
			}
			projected[k] = lse(input, ln, 3)
			for j := 0; j < 3; j++ {
				w[j] = math.Exp(ln[j])
			}
			mix(states, covs, w, px, pm)
			copy_span(mats, (25 * k), f, 0, 25)
			ekf(f, px, pm, one, y, upd, pc)
			copy_span(upd, 0, post, (5 * k), 5)
			copy_span(pc, 0, cv, (25 * k), 25)
			ll[k] = one[0]
			if ll[k] > top {
				top = ll[k]
			}
		}
		for i := 0; i < 3; i++ {
			input[i] = (projected[i] + (ll[i] - top))
		}
		out[2] += (top + lse(input, logmu, 3))
		for i := 0; i < 3; i++ {
			w[i] = math.Exp(logmu[i])
		}
		mix(post, cv, w, px, pm)
		copy_span(post, 0, states, 0, 15)
		copy_span(cv, 0, covs, 0, 75)
		out[0] += px[0]
		out[1] += pm[0]
		out[3] += w[2]
	}
}

func main() {
	require(len(os.Args) == 2)
	mode := os.Args[1]
	data, config := make([]float64, 6000), make([]float64, 32000)
	switch mode {
	case "ukf":
		radar_fixture(data)
	case "pf":
		pf_fixture(data, config)
	case "imm":
		imm_fixture(data, config)
	default:
		panic("expected ukf, pf or imm")
	}
	run := func(v []float64) {
		switch mode {
		case "ukf":
			radar_work(data, v)
		case "pf":
			pf_work(data, config, v)
		default:
			imm_work(data, config, v)
		}
	}
	warm, result := make([]float64, 4), make([]float64, 4)
	run(warm)
	start := time.Now()
	run(result)
	elapsed := float64(time.Since(start)) / 1e6
	var q [4]int64
	for i := range q {
		q[i] = int64(math.Round(result[i] * 100000.0))
		require(q[i] == int64(math.Round(warm[i]*100000.0)))
	}
	fmt.Printf("CHECK %d:%d:%d:%d %.9f\n", q[0], q[1], q[2], q[3], elapsed)
}
