// Standard-library-only Go baseline for the three periodic Fourier workloads.
package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"time"
)

const tau = 6.283185307179586

type plan struct {
	n, ny   int
	rev     []int
	roots   [2][]complex128
	scratch []complex128
}

func newPlan(n, ny int) plan {
	p := plan{n: n, ny: ny, rev: make([]int, n), roots: [2][]complex128{make([]complex128, n/2), make([]complex128, n/2)}}
	if ny > 1 {
		p.scratch = make([]complex128, n*ny)
	}
	for i := 1; i < n; i++ {
		p.rev[i] = p.rev[i/2]>>1 | (i&1)*(n/2)
	}
	for i := range p.roots[0] {
		p.roots[0][i] = cmplx.Exp(complex(0, -tau*float64(i)/float64(n)))
		p.roots[1][i] = cmplx.Conj(p.roots[0][i])
	}
	return p
}

// Run only unit-stride butterflies, with the direction and normalization chosen by the caller.
func axis(v []complex128, rev []int, roots []complex128, scale float64) {
	n := len(rev)
	for i, j := range rev {
		if j > i {
			v[i], v[j] = v[j], v[i]
		}
	}
	for m := 2; m <= n; m *= 2 {
		half, step := m/2, n/m
		for i := 0; i < n; i += m {
			for j := 0; j < half; j++ {
				lo, hi := i+j, i+j+half
				a, b := v[lo], roots[j*step]*v[hi]
				v[lo], v[hi] = a+b, a-b
			}
		}
	}
	if scale != 1 {
		for i := 0; i < n; i++ {
			v[i] *= complex(scale, 0)
		}
	}
}

// Reuse one cache-tiled transpose workspace for both 2D passes.
func transpose(out, in []complex128, n int) {
	const tile = 16
	for y := 0; y < n; y += tile {
		for x := 0; x < n; x += tile {
			for i := y; i < min(y+tile, n); i++ {
				for j := x; j < min(x+tile, n); j++ {
					out[j*n+i] = in[i*n+j]
				}
			}
		}
	}
}

func (p plan) fft(v []complex128, inverse bool) {
	dir, scale := 0, 1.0
	if inverse {
		dir, scale = 1, 1/float64(p.n)
	}
	roots := p.roots[dir]
	for i := 0; i < p.ny; i++ {
		axis(v[i*p.n:(i+1)*p.n], p.rev, roots, scale)
	}
	if p.ny > 1 {
		transpose(p.scratch, v, p.n)
		for i := 0; i < p.n; i++ {
			axis(p.scratch[i*p.n:(i+1)*p.n], p.rev, roots, scale)
		}
		transpose(v, p.scratch, p.n)
	}
}

type weights struct{ e, eh, q, f1, f2, f3 float64 }

func contour(z, h float64, roots []complex128) weights {
	w := weights{e: math.Exp(z), eh: math.Exp(0.5 * z)}
	if z == 0 {
		w.q, w.f1, w.f2, w.f3 = h/2, h/6, h/6, h/6
		return w
	}
	for _, root := range roots {
		x := complex(z, 0) + root
		inv := 1 / x
		p1 := (cmplx.Exp(x) - 1) * inv
		p2 := (p1 - 1) * inv
		p3 := (p2 - 0.5) * inv
		w.q += real((cmplx.Exp(x/2) - 1) * inv)
		w.f1 += real(p1 - 3*p2 + 4*p3)
		w.f2 += real(p2 - 2*p3)
		w.f3 += real(4*p3 - p2)
	}
	s := h / float64(len(roots))
	w.q, w.f1, w.f2, w.f3 = s*w.q, s*w.f1, s*w.f2, s*w.f3
	return w
}

type mode struct {
	x, y, px, py, k2 float64
	keep             bool
	w                weights
}

func rhs(out, v, scratch []complex128, m []mode, p plan) {
	if p.ny == 1 {
		copy(out, v)
		p.fft(out, true)
		for i, z := range out {
			out[i] = complex(real(z)*real(z), 0)
		}
		p.fft(out, false)
		for i := range out {
			if m[i].keep {
				out[i] *= complex(0, -0.5*m[i].x)
			} else {
				out[i] = 0
			}
		}
	} else {
		for i, z := range v {
			out[i] = complex(-m[i].y, m[i].x) * z
			scratch[i] = complex(-m[i].py, m[i].px) * z
		}
		p.fft(out, true)
		p.fft(scratch, true)
		for i, z := range out {
			x := scratch[i]
			out[i] = complex(real(x)*imag(z)-imag(x)*real(z), 0)
		}
		p.fft(out, false)
		out[0] = 0
		for i := 1; i < len(out); i++ {
			if !m[i].keep {
				out[i] = 0
			}
		}
	}
}

func etd(v []complex128, m []mode, p plan, steps int) {
	n := len(v)
	buf := make([]complex128, 8*n)
	a, b, c := buf[:n], buf[n:2*n], buf[2*n:3*n]
	nv, na, nb, nc, tmp := buf[3*n:4*n], buf[4*n:5*n], buf[5*n:6*n], buf[6*n:7*n], buf[7*n:]
	p.fft(v, false)
	for i := range v {
		if !m[i].keep {
			v[i] = 0
		}
	}
	for t := 0; t < steps; t++ {
		rhs(nv, v, tmp, m, p)
		for i, x := range m {
			a[i] = complex(x.w.eh, 0)*v[i] + complex(x.w.q, 0)*nv[i]
		}
		rhs(na, a, tmp, m, p)
		for i, x := range m {
			b[i] = complex(x.w.eh, 0)*v[i] + complex(x.w.q, 0)*na[i]
		}
		rhs(nb, b, tmp, m, p)
		for i, x := range m {
			c[i] = complex(x.w.eh, 0)*a[i] + complex(x.w.q, 0)*(2*nb[i]-nv[i])
		}
		rhs(nc, c, tmp, m, p)
		for i, x := range m {
			w := x.w
			v[i] = (complex(w.e, 0)*v[i] + complex(w.f1, 0)*nv[i]) +
				(complex(w.f2, 0)*(2*(na[i]+nb[i])) + complex(w.f3, 0)*nc[i])
		}
	}
	p.fft(v, true)
}

func norm2(z complex128) float64 { return real(z)*real(z) + imag(z)*imag(z) }

func nls(v []complex128, m []mode, p plan, dt float64, steps int) {
	h1, h0 := 1.3512071919596578*dt, -1.7024143839193153*dt
	a, b := make([]complex128, p.n), make([]complex128, p.n)
	for i, x := range m {
		a[i] = cmplx.Exp(complex(0, -0.25*h1*x.k2))
		b[i] = cmplx.Exp(complex(0, -0.25*(h1+h0)*x.k2))
	}
	p.fft(v, false)
	for t := 0; t < steps; t++ {
		for _, k := range []struct {
			d []complex128
			h float64
		}{{a, h1}, {b, h0}, {b, h1}} {
			for i := range v {
				v[i] *= k.d[i]
			}
			p.fft(v, true)
			for i, z := range v {
				v[i] *= cmplx.Exp(complex(0, k.h*norm2(z)))
			}
			p.fft(v, false)
		}
		for i := range v {
			v[i] *= a[i]
		}
	}
	p.fft(v, true)
}

func wave(i, n int) float64 {
	if i >= n/2 {
		i -= n
	}
	return float64(i)
}

func sech(x float64) float64 { a := math.Exp(-math.Abs(x)); return 2 * a / (1 + a*a) }

func initial(p plan, kind string, length, dt float64) ([]complex128, []mode) {
	v, m := make([]complex128, p.n*p.ny), make([]mode, p.n*p.ny)
	roots := make([]complex128, 16)
	for i := range roots {
		roots[i] = cmplx.Exp(complex(0, tau*(float64(i)+0.5)/32))
	}
	for i := range v {
		j, k := i%p.n, i/p.n
		x, y := tau/length*wave(j, p.n), 0.0
		if p.ny > 1 {
			y = wave(k, p.ny)
		}
		k2 := x*x + y*y
		keep := 3*math.Abs(wave(j, p.n)) < float64(p.n) && 3*math.Abs(y) < float64(p.ny)
		m[i] = mode{x: x, y: y, k2: k2, keep: keep}
		if i > 0 {
			m[i].px, m[i].py = x/k2, y/k2
		}
		a, b := tau*float64(j)/float64(p.n), tau*float64(k)/float64(p.ny)
		switch kind {
		case "ns":
			v[i] = complex(0.1*(math.Cos(a+b)+math.Sin(2*a-b)), 0)
			if keep {
				m[i].w = contour(-0.01*k2*dt, dt, roots)
			} else {
				m[i].w = contour(0, dt, roots)
			}
		case "ks":
			v[i] = complex(math.Cos(a)+0.1*math.Sin(2*a), 0)
			z := 0.0
			if keep {
				z = k2 * (1 - k2) * dt
			}
			m[i].w = contour(z, dt, roots)
		case "nls":
			x := length * float64(j) / float64(p.n)
			v[i] = complex(sech(x-0.375*length), 0)*cmplx.Exp(complex(0, 4*x)) +
				complex(sech(x-0.625*length), 0)*cmplx.Exp(complex(0, -4*x))
		}
	}
	return v, m
}

func quantize(x float64) int64 {
	if math.IsNaN(x) || math.Abs(x) > 1e8 {
		panic("non-finite or oversized result")
	}
	return int64(math.Round(x * 1e6))
}

func report(v []complex128, m []mode, p plan, kind string, length, ms float64) {
	h, xs, ys := uint32(2166136261), 0.0, 0.0
	for i, z := range v {
		h = h*16777619 + uint32(quantize(real(z)))
		if kind == "nls" {
			h = h*16777619 + uint32(quantize(imag(z)))
			a := norm2(z)
			xs += a * a
		} else {
			xs += real(z) * real(z)
			v[i] = complex(real(z), 0)
		}
	}
	if kind != "ks" {
		p.fft(v, false)
		for i, z := range v {
			if kind == "nls" {
				ys += norm2(z) * m[i].k2
			} else if i > 0 {
				ys += norm2(z) / m[i].k2
			}
		}
	}
	n := float64(len(v))
	e := length / 2 * xs / n
	if kind == "ns" {
		e = length * tau / 2 * ys / (n * n)
	} else if kind == "nls" {
		e = length / 2 * (ys/(n*n) - xs/n)
	}
	fmt.Printf("%s %.9f %d %d\n", kind, ms, h, quantize(e))
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	kind := os.Args[1]
	n, ny, steps, length, dt := 1024, 1, 400, 32.0, 0.025
	switch kind {
	case "ns":
		n, ny, steps, length, dt = 128, 128, 150, tau, 0.01
	case "ks":
	case "nls":
		n, length, dt = 2048, 80, 0.0125
	default:
		os.Exit(2)
	}
	t0 := time.Now()
	p := newPlan(n, ny)
	v, m := initial(p, kind, length, dt)
	if kind == "nls" {
		nls(v, m, p, dt, steps)
	} else {
		etd(v, m, p, steps)
	}
	report(v, m, p, kind, length, float64(time.Since(t0).Nanoseconds())*1e-6)
}
