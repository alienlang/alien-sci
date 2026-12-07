package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type mat [64]float64
type model struct {
	f, h, q, r, p0 mat
	n              int
}
type filtered struct {
	ll   float64
	tape []float64
	a, p mat
}
type smoothed struct {
	ll                float64
	means, covs, lags []float64
}

func eye(n int, v float64) (a mat) {
	for i := 0; i < n; i++ {
		a[i*n+i] = v
	}
	return
}
func trans(a mat, m, n int) (b mat) {
	for i := 0; i < m; i++ {
		for j := 0; j < n; j++ {
			b[j*m+i] = a[i*n+j]
		}
	}
	return
}
func lin(a, b mat, n int, x float64) mat {
	for i := 0; i < n; i++ {
		a[i] += x * b[i]
	}
	return a
}
func scale(a mat, n int, x float64) mat {
	for i := 0; i < n; i++ {
		a[i] *= x
	}
	return a
}
func mm(a, b mat, m, k, n int) (c mat) {
	for i := 0; i < m; i++ {
		for j := 0; j < n; j++ {
			var s float64
			for h := 0; h < k; h++ {
				s += a[i*k+h] * b[h*n+j]
			}
			c[i*n+j] = s
		}
	}
	return
}
func sym(a mat, n int) mat {
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			x, y := a[i*n+j], a[j*n+i]
			if x != y {
				x = .5*x + .5*y
			}
			a[i*n+j], a[j*n+i] = x, x
		}
	}
	return a
}
func congr(a, b mat, m, n int) mat { return mm(mm(a, b, m, n, n), trans(a, m, n), m, n, m) }
func quad(a, b mat, m, n int) mat  { return mm(trans(a, m, n), mm(b, a, m, m, n), n, m, n) }
func chol(a mat, n int) (l mat) {
	var d [8]float64
	for i := 0; i < n; i++ {
		d[i] = math.Sqrt(a[i*n+i])
	}
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			var s float64
			for k := 0; k < j; k++ {
				s += l[i*n+k] * l[j*n+k]
			}
			if i == j {
				l[i*n+j] = math.Sqrt(1 - s)
			} else {
				l[i*n+j] = (a[i*n+j]/math.Max(d[i], d[j])/math.Min(d[i], d[j]) - s) / l[j*n+j]
			}
		}
	}
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			l[i*n+j] *= d[i]
		}
	}
	return
}
func solve(l, y mat, n, k int) (x mat) {
	for c := 0; c < k; c++ {
		for i := 0; i < n; i++ {
			var s float64
			for j := 0; j < i; j++ {
				s += l[i*n+j] * x[j*k+c]
			}
			x[i*k+c] = (y[i*k+c] - s) / l[i*n+i]
		}
		for i := n - 1; i >= 0; i-- {
			var s float64
			for j := i + 1; j < n; j++ {
				s += l[j*n+i] * x[j*k+c]
			}
			x[i*k+c] = (x[i*k+c] - s) / l[i*n+i]
		}
	}
	return
}
func fixture(n int) model {
	m := model{n: n, q: eye(n, .125), r: eye(4, .375), p0: eye(n, .5)}
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			if i == j {
				m.f[i*n+j] = .6875 - float64(i)/64
			} else {
				m.f[i*n+j] = float64((i*3+j*5)%7-3) / 128
			}
		}
	}
	for i := 0; i < 4; i++ {
		for j := 0; j < n; j++ {
			if i == j {
				m.h[i*n+j] = 1
			} else {
				m.h[i*n+j] = float64((i*5+j*3)%9-4) / 16
			}
		}
	}
	return m
}
func width(n int) int                             { return 7*n + 4*n*n + 20 }
func take(v []float64) (out mat)                  { copy(out[:], v); return }
func store(dst []float64, v mat, n int) []float64 { copy(dst[:n], v[:n]); return dst[n:] }
func filter(m model, y []float64, t int) filtered {
	n, p := m.n, 4
	nn := n * n
	tape := make([]float64, t*width(n))
	dst := tape
	var a mat
	v := m.p0
	var ll float64
	ht := trans(m.h, p, n)
	for i := 0; i < t; i++ {
		e := lin(take(y[i*p:(i+1)*p]), mm(m.h, a, p, n, 1), p, -1)
		ph := mm(v, ht, n, n, p)
		innovation := sym(lin(congr(m.h, v, p, n), m.r, p*p, 1), p)
		for row := 0; row < p; row++ {
			floor := 1e-14 * m.r[row*p+row]
			for j := 0; j < n; j++ {
				z := m.h[row*n+j] * (1e-7 * math.Sqrt(math.Max(v[j*n+j], 0.0)))
				floor += z * z
			}
			if !(innovation[row*p+row] > floor) {
				panic("singular innovation")
			}
		}
		l0 := chol(innovation, p)
		gain := trans(solve(l0, trans(ph, n, p), p, n), p, n)
		alpha, w := solve(l0, e, p, 1), solve(l0, eye(p, 1), p, p)
		g, u := mm(ht, alpha, n, p, 1), mm(ht, solve(l0, m.h, p, n), n, p, n)
		a0 := lin(eye(n, 1), mm(gain, m.h, n, p, n), nn, -1)
		l, b := mm(m.f, a0, n, n, n), lin(a, mm(gain, e, n, p, 1), n, 1)
		cov := sym(lin(congr(a0, v, n, n), congr(gain, m.r, n, p), nn, 1), n)
		var ld, z float64
		for j := 0; j < p; j++ {
			ld += math.Log(l0[j*p+j])
			z += e[j] * alpha[j]
		}
		ll -= .5 * (4*1.8378770664093453 + (2*ld + z))
		dst = store(dst, a, n)
		dst = store(dst, v, nn)
		dst = store(dst, b, n)
		dst = store(dst, cov, nn)
		dst = store(dst, l, nn)
		dst = store(dst, g, n)
		dst = store(dst, u, nn)
		dst = store(dst, gain, n*p)
		dst = store(dst, w, p*p)
		dst = store(dst, alpha, p)
		a, v = mm(m.f, b, n, n, 1), sym(lin(congr(m.f, cov, n, n), m.q, nn, 1), n)
	}
	return filtered{ll, tape, a, v}
}
func smooth(m model, y []float64, t int) smoothed {
	z := filter(m, y, t)
	n := m.n
	nn := n * n
	means, covs, lags := make([]float64, t*n), make([]float64, t*nn), make([]float64, (t-1)*nn)
	var score, info mat
	left := eye(n, 1)
	for i := t - 1; i >= 0; i-- {
		row := z.tape[i*width(n):]
		off := n
		get := func(k int) mat { v := take(row[off : off+k]); off += k; return v }
		p, b, v, l, g, u := get(nn), get(n), get(nn), get(nn), get(n), get(nn)
		r0, n0 := lin(g, mm(trans(l, n, n), score, n, n, 1), n, 1), sym(lin(u, quad(l, info, n, n), nn, 1), n)
		fv := mm(m.f, v, n, n, n)
		mean, cov := b, v
		if i < t-1 {
			mean, cov = lin(b, mm(trans(fv, n, n), score, n, n, 1), n, 1), sym(lin(v, quad(fv, info, n, n), nn, -1), n)
			store(lags[i*nn:], mm(left, fv, n, n, n), nn)
		}
		store(means[i*n:], mean, n)
		store(covs[i*nn:], cov, nn)
		score, info, left = r0, n0, lin(eye(n, 1), mm(p, n0, n, n, n), nn, -1)
	}
	return smoothed{z.ll, means, covs, lags}
}
func mstep(m model, s smoothed, y []float64, t int) model {
	n, p := m.n, 4
	nn := n * n
	var q, r, old, oldv mat
	for i := 0; i < t; i++ {
		x, v, yi := take(s.means[i*n:(i+1)*n]), take(s.covs[i*nn:(i+1)*nn]), take(y[i*p:(i+1)*p])
		if i > 0 {
			e := lin(x, mm(m.f, old, n, n, 1), n, -1)
			lf := mm(take(s.lags[(i-1)*nn:i*nn]), trans(m.f, n, n), n, n, n)
			cp := lin(lin(v, congr(m.f, oldv, n, n), nn, 1), lin(lf, trans(lf, n, n), nn, 1), nn, -1)
			q = lin(q, lin(cp, mm(e, e, n, 1, n), nn, 1), nn, 1)
		}
		ey := lin(yi, mm(m.h, x, p, n, 1), p, -1)
		r = lin(r, lin(congr(m.h, v, p, n), mm(ey, ey, p, 1, p), p*p, 1), p*p, 1)
		old, oldv = x, v
	}
	m.q, m.r = sym(scale(q, nn, 1/float64(t-1)), n), sym(scale(r, p*p, 1/float64(t)), p)
	return m
}
func check(v float64, h int64) int64 { return (h*65599 + int64(math.Round(v*1e6))) & 2147483647 }
func fold(a []float64, h int64) int64 {
	var s, v float64
	for i, x := range a {
		s += x
		v += x * float64(1+i%13)
	}
	return check(v, check(s, h))
}
func work(mode string, m model, y []float64, t int) int64 {
	n := m.n
	if mode == "filter" {
		z := filter(m, y, t)
		return fold(z.p[:n*n], fold(z.a[:n], fold(z.tape, check(z.ll, 0))))
	}
	z := smooth(m, y, t)
	if mode == "smooth" {
		return fold(z.lags, fold(z.covs, fold(z.means, check(z.ll, 0))))
	}
	var history [26]float64
	history[0] = z.ll
	for i := 1; i <= 25; i++ {
		m = mstep(m, z, y, t)
		z2 := smooth(m, y, t)
		if !(z2.ll >= z.ll) {
			panic("EM likelihood decreased")
		}
		z = z2
		history[i] = z.ll
	}
	return fold(m.r[:16], fold(m.q[:n*n], fold(history[:], int64(n))))
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	mode := os.Args[1]
	if mode != "filter" && mode != "smooth" && mode != "em" {
		os.Exit(2)
	}
	n, t := 8, 10000
	if mode == "em" {
		n, t = 6, 2000
	}
	y := make([]float64, t*4)
	m := fixture(n)
	for i := 0; i < t; i++ {
		for c := 0; c < 4; c++ {
			y[4*i+c] = float64((i*(11+c)+c*17)%113-56)/64 + float64((i*(19+c*2)+c*11)%67-33)/128
		}
	}
	warm := work(mode, m, y, t)
	begin := time.Now()
	h := work(mode, m, y, t)
	ms := float64(time.Since(begin)) / 1e6
	if h != warm {
		panic("warmup checksum mismatch")
	}
	fmt.Printf("CHECK %d %.8f\n", h, ms)
}
