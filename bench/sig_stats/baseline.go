// Scalar Go comparison, using fixed-size arrays and the same workspaces as the C reference.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const N, S, K, P, M, C = 65536, 1024, 7, 32, 8192, 8

func uniform(r *uint32) float64 {
	*r = *r*1664525 + 1013904223
	return float64(*r>>16)/32768 - 1
}

func fixture(x []float64, mixed bool) {
	var r uint32 = 141087
	if !mixed {
		for i := range x {
			q := uniform(&r)
			if i&63 < 32 {
				x[i] = q + 0.5
			} else {
				x[i] = q - 0.5
			}
		}
		return
	}
	r = 731128
	for i := 0; i < N; i += C {
		var y [C]float64
		sum := 0.0
		for j := range y {
			u := uniform(&r)
			switch j & 3 {
			case 0:
				y[j] = u
			case 1:
				y[j] = u * (u * u)
			case 2:
				if u < 0.1 {
					y[j] = -0.9
				} else {
					y[j] = 1.1
				}
			default:
				if u < -0.8 {
					y[j] = -1.4
				} else if u > 0.8 {
					y[j] = 1.4
				} else {
					y[j] = 0.1 * u
				}
			}
			sum += y[j]
		}
		for j := range y {
			x[i+j] = y[j] + (0.1+0.0078125*float64(j))*sum
		}
	}
}

func fold(h uint32, v, s float64) uint32 {
	if math.IsNaN(v) || math.IsInf(v, 0) {
		panic("nonfinite checksum input")
	}
	return h*1664525 ^ uint32(int64(math.Round(v*s)))
}
func hash(h uint32, a []float64, s float64) uint32 {
	for _, v := range a {
		h = fold(h, v, s)
	}
	return h
}
func maxabs(a []float64) float64 {
	s := 0.0
	for _, v := range a {
		s = math.Max(s, math.Abs(v))
	}
	return s
}
func dot(a, b []float64) float64 {
	s := 0.0
	for i, v := range a {
		s += v * b[i]
	}
	return s
}

func plan(c, s []float64) {
	for i := range c {
		p := (2 * math.Pi) * float64(i) / float64(2*len(c))
		s[i], c[i] = math.Sincos(p)
	}
}
func fft(r, u, c, s []float64, inv bool) {
	n, j := len(r), 0
	for i := 1; i < n; i++ {
		b := n / 2
		for j&b != 0 {
			j ^= b
			b >>= 1
		}
		j ^= b
		if i < j {
			r[i], r[j] = r[j], r[i]
			u[i], u[j] = u[j], u[i]
		}
	}
	for k := 1; k < n; k *= 2 {
		for i := 0; i < n; i += 2 * k {
			for j := 0; j < k; j++ {
				t, a, b := j*n/(2*k), i+j, i+j+k
				si := s[t]
				if !inv {
					si = -si
				}
				re, im := c[t]*r[b]-si*u[b], c[t]*u[b]+si*r[b]
				r[b], u[b] = r[a]-re, u[a]-im
				r[a], u[a] = r[a]+re, u[a]+im
			}
		}
	}
}
func welch(x, p []float64) {
	var w, r, u [S]float64
	var c, s [S / 2]float64
	plan(c[:], s[:])
	sc := maxabs(x)
	for i := range w {
		w[i] = 0.5 - 0.5*math.Cos(2*math.Pi*float64(i)/S)
	}
	norm := (N/(S/2) - 1) * dot(w[:], w[:])
	for k := 0; k+S <= N; k += S / 2 {
		mean := 0.0
		for j := range w {
			mean += x[k+j] / sc
		}
		mean /= S
		for j := range w {
			r[j], u[j] = w[j]*(x[k+j]/sc-mean), 0
		}
		fft(r[:], u[:], c[:], s[:], false)
		for j := range p {
			p[j] += r[j]*r[j] + u[j]*u[j]
		}
	}
	for j := range p {
		a := 1.0
		if j != 0 && j != S/2 {
			a = 2.0
		}
		p[j] = sc * ((p[j] * a / norm) * sc)
	}
}

func bisect(d, e []float64, rank int) float64 {
	lo, hi := -0.5, 0.5
	for b := 0; b < 62; b++ {
		m := (lo + hi) * 0.5
		if m == lo || m == hi {
			return m
		}
		count, q := 0, 1.0
		for i := range d {
			p := d[i] - m
			if i > 0 {
				p -= e[i-1] * e[i-1] / q
			}
			q = p
			if math.Abs(q) < 1e-100 {
				q = -1e-100
			}
			if q < 0 {
				count++
			}
		}
		if count > rank {
			hi = m
		} else {
			lo = m
		}
	}
	return (lo + hi) * 0.5
}
func dpss(out []float64) {
	var basis [K][S]float64
	var d, ker, ld, y [S]float64
	var e [S - 1]float64
	for i := range d {
		z := float64(S-1-2*i) / S
		d[i] = (z * z) * (0.25 * math.Cos(8*math.Pi/S))
		if i+1 < S {
			e[i] = 0.5 * (float64((i+1)*(S-1-i)) / (S * S))
		}
		if i == 0 {
			ker[i] = 8.0 / S
		} else {
			p := math.Pi * float64(i)
			ker[i] = 2 * math.Sin(p*(8.0/S)) / p
		}
	}
	for k := 0; k < K; k++ {
		mu, x := bisect(d[:], e[:], S-1-k)+2e-15, basis[k][:]
		for i := range x {
			q := d[i] - mu
			if i > 0 {
				q -= e[i-1] * e[i-1] / ld[i-1]
			}
			if math.Abs(q) < 1e-30 {
				q = math.Copysign(1e-30, q)
			}
			ld[i], x[i] = q, float64((i+1)*(k+257)%1009)/504-1
		}
		sg := 1.0
		if k&1 != 0 {
			sg = -1
		}
		for p := 0; p < 5; p++ {
			y[0] = x[0]
			for i := 1; i < S; i++ {
				y[i] = x[i] - e[i-1]*(y[i-1]/ld[i-1])
			}
			x[S-1] = y[S-1] / ld[S-1]
			for i := S - 2; i >= 0; i-- {
				x[i] = (y[i] - e[i]*x[i+1]) / ld[i]
			}
			for i := 0; i < S/2; i++ {
				j := S - 1 - i
				x[i] = .5 * (x[i] + sg*x[j])
				x[j] = sg * x[i]
			}
			for pass := 0; pass < 2; pass++ {
				for j := k & 1; j < k; j += 2 {
					h := dot(x, basis[j][:])
					for i := range x {
						x[i] -= h * basis[j][i]
					}
				}
			}
			scale := 1 / math.Sqrt(dot(x, x))
			for i := range x {
				x[i] *= scale
			}
		}
		sum, c := 0.0, 0.0
		for i := range ker {
			v := ker[i]*dot(x[:S-i], x[i:]) - c
			u := sum + v
			c, sum = (u-sum)-v, u
		}
		out[k] = math.Min(sum, 0.9999999999999999)
	}
}

func burg(x, a []float64) float64 {
	var f, b [N]float64
	var t [P]float64
	sc, mean := maxabs(x), 0.0
	for _, q := range x {
		mean += q / sc
	}
	mean /= N
	for i := range f {
		f[i] = x[i]/sc - mean
		b[i] = f[i]
	}
	v := dot(f[:], f[:]) / N
	for m := 0; m < P; m++ {
		cr, en := 0.0, 0.0
		for i := m + 1; i < N; i++ {
			cr += f[i] * b[i-1]
			en += f[i]*f[i] + b[i-1]*b[i-1]
		}
		k := -2 * cr / en
		v = (v * (1 - k)) * (1 + k)
		for i := 0; i < m; i++ {
			t[i] = a[i] + k*a[m-1-i]
		}
		copy(a[:m], t[:m])
		a[m] = k
		if m+1 < P {
			for i := N - 1; i > m; i-- {
				q, z := f[i], b[i-1]
				f[i], b[i] = q+k*z, z+k*q
			}
		}
	}
	return sc * (v * sc)
}
func envelope(x, r []float64) {
	var u [N]float64
	var c, s [N / 2]float64
	copy(r, x)
	plan(c[:], s[:])
	fft(r, u[:], c[:], s[:], false)
	for i := 1; i < N/2; i++ {
		r[i], u[i] = 2*r[i], 2*u[i]
	}
	for i := N/2 + 1; i < N; i++ {
		r[i], u[i] = 0, 0
	}
	fft(r, u[:], c[:], s[:], true)
	for i := range r {
		r[i] = math.Hypot(r[i]/N, u[i]/N)
	}
}

func jacobi(a, v, s []float64) {
	for i := range v {
		v[i] = 0
	}
	for i := 0; i < C; i++ {
		v[i*C+i] = 1
	}
	for p := 0; p < 60; p++ {
		changed := false
		for i := 0; i < C; i++ {
			for j := i + 1; j < C; j++ {
				aa, bb, ab := 0.0, 0.0, 0.0
				for k := 0; k < len(a); k += C {
					x, y := a[k+i], a[k+j]
					aa, bb, ab = aa+x*x, bb+y*y, ab+x*y
				}
				if math.Abs(ab) <= 1e-15*math.Sqrt(aa*bb) {
					continue
				}
				tau := (bb - aa) / (2 * ab)
				t := math.Copysign(1/(math.Abs(tau)+math.Hypot(1, tau)), tau)
				c := 1 / math.Sqrt(1+t*t)
				q := t * c
				for _, b := range [2][]float64{a, v} {
					for k := 0; k < len(b); k += C {
						x, y := b[k+i], b[k+j]
						b[k+i], b[k+j] = c*x-q*y, q*x+c*y
					}
				}
				changed = true
			}
		}
		if !changed {
			break
		}
	}
	for j := range s {
		z := 0.0
		for i := j; i < len(a); i += C {
			z += a[i] * a[i]
		}
		s[j] = math.Sqrt(z)
	}
}
func pca(x, k []float64) {
	var v [C * C]float64
	var s, mean [C]float64
	sc := maxabs(x)
	for i, a := range x {
		mean[i%C] += a / sc
	}
	for j := range mean {
		mean[j] /= M
	}
	for i := range x {
		x[i] = x[i]/sc - mean[i%C]
	}
	jacobi(x, v[:], s[:])
	for j := 0; j < C; j++ {
		p := j
		for i := j + 1; i < C; i++ {
			if s[i] > s[p] {
				p = i
			}
		}
		s[p], s[j] = s[j], s[p]
		h := math.Sqrt(M) / s[j]
		for i := 0; i < N; i += C {
			x[i+p], x[i+j] = x[i+j], x[i+p]*h
		}
		for i := 0; i < C; i++ {
			v[i*C+p], v[i*C+j] = v[i*C+j], v[i*C+p]
			k[j*C+i] = (v[i*C+j] * h) / sc
		}
	}
}
func ica(z, y, u []float64) {
	var w, k, v [C * C]float64
	var s [C]float64
	pca(z, k[:])
	for i := 0; i < C; i++ {
		for j := 0; j < C; j++ {
			if i == 0 {
				w[j] = math.Sqrt(1.0 / C)
			} else {
				w[i*C+j] = math.Sqrt(2.0/C) * math.Cos(math.Pi*float64(i)*(float64(j)+0.5)/C)
			}
		}
	}
	for it := 0; it < 25; it++ {
		for i := 0; i < C; i++ {
			var h [C]float64
			d := 0.0
			for j := 0; j < N; j += C {
				g := math.Tanh(dot(w[i*C:(i+1)*C], z[j:j+C]))
				d += 1 - g*g
				for q := range h {
					h[q] += g * z[j+q]
				}
			}
			for j := range h {
				u[i*C+j] = h[j]/M - (d/M)*w[i*C+j]
			}
		}
		jacobi(u, v[:], s[:])
		for i := 0; i < C; i++ {
			for j := 0; j < C; j++ {
				t := 0.0
				for q := 0; q < C; q++ {
					t += (u[i*C+q] / s[q]) * v[j*C+q]
				}
				w[i*C+j] = t
			}
		}
	}
	for i := 0; i < C; i++ {
		for j := 0; j < C; j++ {
			t := 0.0
			for q := 0; q < C; q++ {
				t += w[i*C+q] * k[q*C+j]
			}
			u[i*C+j] = t
		}
	}
	for i := 0; i < N; i += C {
		for j := 0; j < C; j++ {
			y[i+j] = dot(w[j*C:(j+1)*C], z[i:i+C])
		}
	}
}
func amari(g []float64) float64 {
	for i := 0; i < C; i++ {
		s := 0.0
		for j := 0; j < C; j++ {
			s += g[i*C+j] * (0.1 + 0.0078125*float64(j))
		}
		for j := 0; j < C; j++ {
			g[i*C+j] = math.Abs(g[i*C+j] + s)
		}
	}
	a := 0.0
	for i := 0; i < C; i++ {
		rm, cm, rs, cs := 0.0, 0.0, 0.0, 0.0
		for j := 0; j < C; j++ {
			rm, cm = math.Max(rm, g[i*C+j]), math.Max(cm, g[j*C+i])
		}
		for j := 0; j < C; j++ {
			rs, cs = rs+g[i*C+j]/rm, cs+g[j*C+i]/cm
		}
		a += (rs - 1) + (cs - 1)
	}
	return a / (2 * C * (C - 1))
}
func main() {
	kind := os.Args[1]
	var x, y [N]float64
	var h uint32
	var dt time.Duration
	fixture(x[:], kind == "ica")
	switch kind {
	case "spectral":
		var p [S/2 + 1]float64
		var d [K]float64
		t := time.Now()
		dpss(d[:])
		welch(x[:], p[:])
		dt = time.Since(t)
		h = hash(hash(1, d[:], 1e6), p[:], 1e6)
	case "ar":
		var a [P]float64
		t := time.Now()
		v := burg(x[:], a[:])
		envelope(x[:], y[:])
		dt = time.Since(t)
		h = hash(hash(fold(1, v, 1e6), a[:], 1e6), y[:], 1e5)
	case "ica":
		var u [C * C]float64
		t := time.Now()
		ica(x[:], y[:], u[:])
		dt = time.Since(t)
		if math.IsNaN(y[N-1]) || math.IsInf(y[N-1], 0) {
			panic("nonfinite ICA output")
		}
		h = fold(1, amari(u[:]), 1e5)
	default:
		panic("unknown workload")
	}
	fmt.Printf("CHECK %d %.6f\n", h, float64(dt)/1e6)
}
