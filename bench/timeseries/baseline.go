// Independent Go reference for the four pinned time-series workloads.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func mix(h int64, x float64) int64 {
	if math.IsNaN(x) || math.IsInf(x, 0) || math.Abs(x) > 1e12 {
		panic("non-finite checksum lane")
	}
	h = (1009*h + int64(math.Round(x*1e5))) % 2147483647
	if h < 0 {
		h += 2147483647
	}
	return h
}

func checksum(h int64, a ...[]float64) int64 {
	for _, v := range a {
		for _, x := range v {
			h = mix(h, x)
		}
	}
	return h
}

func signal(kind string, i int) float64 {
	z := 13*i + 7
	switch kind {
	case "pelt":
		return float64(i/1819*8) + float64(z%31-15)/64
	case "seasonal":
		return (20 + float64(i)/256) + (float64(i%24-12)/8 + float64(z%19-9)/256)
	}
	return float64(z%113-56) / 16
}

type matrix [36]float64
type state struct{ x, p matrix }
type row struct{ pr, po, sm state }

func product(a, b matrix, n, inner, m int, trans bool) (out matrix) {
	for i := 0; i < n; i++ {
		for j := 0; j < m; j++ {
			off, stride := j, m
			if trans {
				off, stride = j*inner, 1
			}
			s := 0.0
			for k := 0; k < inner; k++ {
				s += a[i*inner+k] * b[off+k*stride]
			}
			out[i*m+j] = s
		}
	}
	return
}

func add(a, b matrix, n int, sub bool) matrix {
	for i := 0; i < n; i++ {
		if sub {
			a[i] -= b[i]
		} else {
			a[i] += b[i]
		}
	}
	return a
}

func congruence(a, p matrix, n, m int) matrix {
	return product(product(a, p, n, m, m, false), a, n, m, n, true)
}

func sym(a matrix, n int) matrix {
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			v := 0.5*a[i*n+j] + 0.5*a[j*n+i]
			a[i*n+j], a[j*n+i] = v, v
		}
	}
	return a
}

func chol(a matrix, n int) (l matrix) {
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			d := a[i*n+j]
			for k := 0; k < j; k++ {
				d -= l[i*n+k] * l[j*n+k]
			}
			if i == j {
				l[i*n+j] = math.Sqrt(d)
			} else {
				l[i*n+j] = d / l[j*n+j]
			}
		}
	}
	return
}

func solve(b, l matrix, rows, m int) matrix {
	for i := 0; i < rows; i++ {
		o := i * m
		for j := 0; j < m; j++ {
			for k := 0; k < j; k++ {
				b[o+j] -= l[j*m+k] * b[o+k]
			}
			b[o+j] /= l[j*m+j]
		}
		for j := m - 1; j >= 0; j-- {
			for k := m - 1; k > j; k-- {
				b[o+j] -= l[k*m+j] * b[o+k]
			}
			b[o+j] /= l[j*m+j]
		}
	}
	return b
}

func filtered(pr state, h, r, y matrix, ll *float64) state {
	cross := product(pr.p, h, 6, 6, 3, true)
	l := chol(sym(add(product(h, cross, 3, 6, 3, false), r, 9, false), 3), 3)
	g, v := solve(cross, l, 6, 3), add(y, product(h, pr.x, 3, 6, 1, false), 3, true)
	a, wh := product(g, h, 6, 3, 6, false), solve(v, l, 1, 3)
	for i := range a {
		a[i] = -a[i]
		if i%7 == 0 {
			a[i] += 1
		}
	}
	quad, logdet := 0.0, 0.0
	for i := 0; i < 3; i++ {
		quad += v[i] * wh[i]
		logdet += math.Log(l[i*4])
	}
	*ll -= 0.5 * (3*1.8378770664093454836 + (2*logdet + quad))
	return state{add(pr.x, product(g, v, 6, 3, 1, false), 6, false),
		sym(add(congruence(a, pr.p, 6, 6), congruence(g, r, 6, 3), 36, false), 6)}
}

func kalman(y []float64) (int64, time.Duration) {
	const n = 20000
	var f, h, q, r matrix
	var pos state
	for i := 0; i < 6; i++ {
		f[i*7], pos.p[i*7], q[i*7] = 1, 1, 0.0625
		if i < 3 {
			f[i*7+3], h[i*7], q[i*7] = 0.125, 1, 0.125
			q[i*7+3], q[(i+3)*6+i] = 0.015625, 0.015625
		}
	}
	for j := 0; j < 9; j++ {
		r[j] = 0.0625
		if j%4 == 0 {
			r[j] = 0.75
		}
	}
	start := time.Now()
	rows := make([]row, n)
	ll := 0.0
	for i := range rows {
		pr := state{product(f, pos.x, 6, 6, 1, false), sym(add(congruence(f, pos.p, 6, 6), q, 36, false), 6)}
		pos = filtered(pr, h, r, matrix{y[3*i], y[3*i+1], y[3*i+2]}, &ll)
		rows[i].pr, rows[i].po = pr, pos
	}
	rows[n-1].sm = rows[n-1].po
	for i := n - 2; i >= 0; i-- {
		a, b, c := rows[i].po, rows[i+1].pr, rows[i+1].sm
		g := solve(product(a.p, f, 6, 6, 6, true), chol(b.p, 6), 6, 6)
		rows[i].sm = state{add(a.x, product(g, add(c.x, b.x, 6, true), 6, 6, 1, false), 6, false),
			sym(add(a.p, congruence(g, add(c.p, b.p, 36, true), 6, 6), 36, false), 6)}
	}
	ns := time.Since(start)
	hs := mix(0, ll)
	for _, r := range rows {
		for _, s := range [3]state{r.pr, r.po, r.sm} {
			hs = checksum(hs, s.x[:6], s.p[:])
		}
	}
	return hs, ns
}

func pelt(x []float64) (int64, time.Duration) {
	start, n := time.Now(), len(x)
	s, q, d := make([]float64, n+1), make([]float64, n+1), make([]float64, n+1)
	prev, active := make([]int, n+1), make([]int, n+1)
	raws := make([]float64, n+1)
	for i, v := range x {
		z := v - x[0]
		s[i+1], q[i+1] = s[i]+z, q[i]+z*z
	}
	d[0] = -16
	slack := 1e-12 * (float64(n) + math.Max(1, q[n]) + float64(16*n))
	for b, count := 1, 1; b <= n; b++ {
		best, at, keep := math.Inf(1), 0, 0
		for j := 0; j < count; j++ {
			a := active[j]
			z, loss := s[b]-s[a], 0.0
			if b-a > 1 {
				loss = math.Max(0, q[b]-q[a]-(z/float64(b-a))*z)
			}
			raw := d[a] + loss
			if raw+16 < best {
				best, at = raw+16, a
			}
			raws[j] = raw
		}
		threshold := best + slack
		for j := 0; j < count; j++ {
			if raws[j] <= threshold {
				active[keep] = active[j]
				keep++
			}
		}
		active[keep], count, d[b], prev[b] = b, keep+1, best, at
	}
	cuts, i := [10]float64{}, 10
	for a := prev[n]; a != 0; a = prev[a] {
		i--
		cuts[i] = float64(a)
	}
	if i != 0 {
		panic("expected ten changes")
	}
	ns := time.Since(start)
	return checksum(mix(0, d[n]), cuts[:]), ns
}

func rolling(x []float64, w int, std bool) ([]float64, []float64) {
	n := len(x) - w + 1
	mean := make([]float64, n)
	var dev []float64
	if std {
		dev = make([]float64, n)
	}
	mu, m2 := 0.0, 0.0
	for i := 0; i < n; i++ {
		if i%w == 0 {
			mu, m2 = x[i], 0
			for j := 1; j < w; j++ {
				d := x[i+j] - mu
				mu += d / float64(j+1)
				if std {
					m2 += d * (x[i+j] - mu)
				}
			}
		} else {
			a, b := x[i-1], x[i+w-1]
			d := b - a
			m := mu + d/float64(w)
			if std {
				m2 += d * ((b - m) + (a - mu))
			}
			mu = m
		}
		mean[i] = mu
		if std {
			dev[i] = math.Sqrt(math.Max(0, m2) / float64(w-1))
		}
	}
	return mean, dev
}

func lowpass(x []float64, p int) []float64 {
	ma, _ := rolling(x, p, false)
	half := p / 2
	center := func(i int) float64 {
		j := i - half
		if p%2 == 0 {
			return ma[j] + 0.5*(ma[j+1]-ma[j])
		}
		return ma[j]
	}
	out := make([]float64, len(x))
	lo, hi := half, len(x)-1-half
	a, b := center(lo), center(hi)
	ld, rd := center(lo+1)-a, b-center(hi-1)
	for i := range out {
		if i < lo {
			out[i] = a + float64(i-lo)*ld
		} else if i > hi {
			out[i] = b + float64(i-hi)*rd
		} else {
			out[i] = center(i)
		}
	}
	return out
}

func minus(x, y []float64) []float64 {
	out := make([]float64, len(x))
	for i := range out {
		out[i] = x[i] - y[i]
	}
	return out
}

func loess(x []float64, step, span int) []float64 {
	out := make([]float64, len(x))
	for i, y0 := range x {
		ph, at := i%step, i/step
		ct := 1 + (len(x)-1-ph)/step
		w := min(span, ct)
		lo := min(max(0, at-w/2), ct-w)
		rad := float64(1 + max(at-lo, lo+w-1-at))
		s, sx, sy, sxx, sxy := 0.0, 0.0, 0.0, 0.0, 0.0
		for j := lo; j < lo+w; j++ {
			u := float64(j-at) / rad
			a := math.Abs(u)
			t := 1 - a*(a*a)
			wt, v := t*(t*t), x[ph+j*step]-y0
			s += wt
			sx += wt * u
			sy += wt * v
			sxx += wt * (u * u)
			sxy += wt * u * v
		}
		d := s*sxx - sx*sx
		if d > 1e-14*(s*sxx) {
			out[i] = y0 + (sxx*sy-sx*sxy)/d
		} else if s > 0 {
			out[i] = y0 + sy/s
		} else {
			out[i] = y0
		}
	}
	return out
}

func hw(x []float64) ([48]float64, [48]float64, [48]float64, float64) {
	c0, c1 := 0.0, 0.0
	for i := 1; i < 24; i++ {
		c0 += (x[i] - x[0] - c0) / float64(i+1)
		c1 += (x[i+24] - x[24] - c1) / float64(i+1)
	}
	c0, c1 = c0+x[0], c1+x[24]
	b := (c1 - c0) / 24
	base := c0 - 11.5*b
	lv, sse := base-b, 0.0
	var season [24]float64
	for i := range season {
		season[i] = x[i] - (base + b*float64(i))
	}
	for i, x := range x {
		j := i % 24
		p := lv + b
		e := x - (p + season[j])
		d := 0.25 * e
		lv = p + d
		b += 0.125 * d
		sse += e * e
		season[j] += 0.375 * (e - d)
	}
	sigma, v := math.Sqrt(sse/float64(len(x))), 1.0
	var mid, lo, hi [48]float64
	for i := range mid {
		h := i + 1
		y := (lv + float64(h)*b) + season[(len(x)+i)%24]
		r := 1.96 * (math.Sqrt(v) * sigma)
		mid[i], lo[i], hi[i] = y, y-r, y+r
		a := 0.25 * (1 + 0.125*float64(h))
		if h%24 == 0 {
			a += 0.28125
		}
		v += a * a
	}
	return mid, lo, hi, sigma
}

func seasonal(x []float64) (int64, time.Duration) {
	start := time.Now()
	raw := loess(minus(x, lowpass(x, 24)), 24, 7)
	s := minus(raw, lowpass(raw, 24))
	a := minus(x, s)
	t := loess(a, 1, 35)
	r := minus(a, t)
	mid, lo, hi, sigma := hw(x)
	ns := time.Since(start)
	return mix(checksum(0, t, s, r, mid[:], lo[:], hi[:]), sigma), ns
}

func windows(x []float64) (int64, time.Duration) {
	start := time.Now()
	mean, dev := rolling(x, 63, true)
	mu, norm := 0.0, 0.0
	z, acf := make([]float64, len(x)), [65]float64{1}
	for i := 1; i < len(x); i++ {
		mu += (x[i] - x[0] - mu) / float64(i+1)
	}
	for i, v := range x {
		z[i] = v - x[0] - mu
		norm += z[i] * z[i]
	}
	for j := 1; j <= 64; j++ {
		d := 0.0
		for i := 0; i < len(z)-j; i++ {
			d += z[i] * z[i+j]
		}
		acf[j] = d / norm
	}
	ns := time.Since(start)
	return checksum(0, mean, dev, acf[:]), ns
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	w := os.Args[1]
	n, f := 20000, pelt
	switch w {
	case "pelt":
	case "kalman":
		n, f = 60000, kalman
	case "seasonal":
		f = seasonal
	case "rolling":
		n, f = 100000, windows
	default:
		os.Exit(2)
	}
	x := make([]float64, n)
	for i := range x {
		x[i] = signal(w, i)
	}
	h, ns := f(x)
	fmt.Printf("%d %d\n", h, ns.Nanoseconds())
}
