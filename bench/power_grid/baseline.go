// Go baseline for the same binary64 power-grid workloads and native-word checksums.
package main

import (
	"fmt"
	"math"
	"time"
)

const n, m, reduced = 64, 100, 63
const seed uint32 = 2166136261

type branch struct {
	f, t                 int
	r, x, bc, tap, shift float64
}

func mix(h, x uint32) uint32 { return (h ^ x) * 16777619 }
func hash1(h uint32, x float64) uint32 {
	q := x * 10000000
	if q < 0 {
		q -= .5
	} else {
		q += .5
	}
	return mix(h, uint32(int64(q)))
}
func hash(h uint32, x []float64) uint32 {
	for _, v := range x {
		h = hash1(h, v)
	}
	return h
}
func hashz(h uint32, x []complex128) uint32 {
	for _, v := range x {
		h = hash1(hash1(h, real(v)), imag(v))
	}
	return h
}
func fixture(skip int) []branch {
	out := make([]branch, 0, m)
	for i := 0; i < m; i++ {
		if i == skip {
			continue
		}
		f, d := i, 1
		if i >= n {
			f, d = i*7%n, 13+i%7
		}
		tap, shift := 1., 0.
		if i%19 == 0 {
			tap = 1.02
		}
		if i%23 == 0 {
			shift = .015
		}
		out = append(out, branch{f, (f + d) % n, .01 + .001*float64(i%5), .11 + .01*float64(i%7), .001 * float64(1+i%4), tap, shift})
	}
	return out
}
func ybus(edges []branch, grounded bool) []complex128 {
	y := make([]complex128, n*n)
	if grounded {
		for i := 0; i < n; i++ {
			y[i*n+i] = complex(.2, -.8)
		}
	}
	for _, a := range edges {
		s := math.Max(math.Abs(a.r), math.Abs(a.x))
		u, v := a.r/s, a.x/s
		d := u*u + v*v
		g, b := (u/d)/s, (-v/d)/s
		bt := b + .5*a.bc
		cs, sn := math.Cos(a.shift)/a.tap, math.Sin(a.shift)/a.tap
		gc, bc, gs, bs := g*cs, b*cs, g*sn, b*sn
		y[a.f*n+a.f] += complex((g/a.tap)/a.tap, (bt/a.tap)/a.tap)
		y[a.f*n+a.t] += complex(bs-gc, -(bc + gs))
		y[a.t*n+a.f] += complex(-(gc + bs), gs-bc)
		y[a.t*n+a.t] += complex(g, bt)
	}
	return y
}

// Partial-pivot Gaussian elimination on [A|B], including multi-column identity RHS.
func solve(a, b []float64, n, m int) []float64 {
	w := n + m
	u := make([]float64, n*w)
	x := make([]float64, n*m)
	for i := 0; i < n; i++ {
		copy(u[i*w:i*w+n], a[i*n:(i+1)*n])
		if b == nil {
			u[i*w+n+i] = 1
		} else {
			copy(u[i*w+n:(i+1)*w], b[i*m:(i+1)*m])
		}
	}
	for k := 0; k < n; k++ {
		p, scale := k, 0.
		for i := 0; i < n; i++ {
			scale = math.Max(scale, math.Abs(a[i*n+k]))
		}
		for i := k + 1; i < n; i++ {
			if math.Abs(u[i*w+k]) > math.Abs(u[p*w+k]) {
				p = i
			}
		}
		den := u[p*w+k]
		if !(math.Abs(den) > 1e-15*scale) || math.IsInf(den, 0) {
			panic("singular real matrix")
		}
		if p != k {
			for j := k; j < w; j++ {
				u[k*w+j], u[p*w+j] = u[p*w+j], u[k*w+j]
			}
		}
		for i := k + 1; i < n; i++ {
			s := u[i*w+k] / den
			if s != 0 {
				for j := k + 1; j < w; j++ {
					u[i*w+j] -= s * u[k*w+j]
				}
			}
		}
	}
	for i := n - 1; i >= 0; i-- {
		for j := 0; j < m; j++ {
			s := u[i*w+n+j]
			for k := i + 1; k < n; k++ {
				s -= u[i*w+k] * x[k*m+j]
			}
			x[i*m+j] = s / u[i*w+i]
		}
	}
	return x
}
func powers(y []complex128, v []float64, z []complex128, s []float64) {
	for i := 0; i < n; i++ {
		z[i] = complex(v[n+i]*math.Cos(v[i]), v[n+i]*math.Sin(v[i]))
	}
	for i := 0; i < n; i++ {
		c := 0i
		for j := 0; j < n; j++ {
			if g := y[i*n+j]; g != 0 {
				c += g * z[j]
			}
		}
		s[i] = real(z[i])*real(c) + imag(z[i])*imag(c)
		s[n+i] = imag(z[i])*real(c) - real(z[i])*imag(c)
	}
}
func mismatch(target, s []float64, idx []int, err []float64) float64 {
	a := 0.
	for i, j := range idx {
		err[i] = target[j] - s[j]
		a = math.Max(a, math.Abs(err[i]))
	}
	if math.IsNaN(a) || math.IsInf(a, 0) {
		panic("nonfinite mismatch")
	}
	return a
}
func jacLane(y complex128, z []complex128, v, s []float64, i, j int, qr, qc bool) float64 {
	g, b, vm := real(y), imag(y), v[n+i]
	if i == j {
		switch {
		case qr && qc:
			return s[n+i]/vm - b*vm
		case qr:
			return s[i] - g*(vm*vm)
		case qc:
			return s[i]/vm + g*vm
		default:
			return -s[n+i] - b*(vm*vm)
		}
	}
	if y == 0 {
		return 0.
	}
	a := real(z[i])*real(z[j]) + imag(z[i])*imag(z[j])
	d := imag(z[i])*real(z[j]) - real(z[i])*imag(z[j])
	p, q := a*g+d*b, d*g-a*b
	switch {
	case qr && qc:
		return q / v[n+j]
	case qr:
		return -p
	case qc:
		return p / v[n+j]
	default:
		return q
	}
}
func nrCase(h uint32, scenario int) uint32 {
	y := ybus(fixture(n+scenario), false)
	var v, target, s [2 * n]float64
	var z [n]complex128
	idx := make([]int, reduced, 2*reduced)
	for i := 0; i < n; i++ {
		p := .006 * float64(1+(i*7+scenario*3)%13)
		switch {
		case i == 0:
			v[n+i] = 1.03
		case i%13 == 0:
			v[n+i] = 1.01
			target[i] = .08
		default:
			v[n+i] = 1
			target[i], target[n+i] = -p, -.35*p
			idx = append(idx, n+i)
		}
		if i > 0 {
			idx[i-1] = i
		}
	}
	d := len(idx)
	a, err := make([]float64, d*d), make([]float64, d)
	for it := 0; it <= 24; it++ {
		powers(y, v[:], z[:], s[:])
		old := mismatch(target[:], s[:], idx, err)
		if old <= 7e-13 {
			return hash(hash(h, v[:]), s[:])
		}
		for i, row := range idx {
			for j, col := range idx {
				a[i*d+j] = jacLane(y[(row%n)*n+col%n], z[:], v[:], s[:], row%n, col%n, i >= reduced, j >= reduced)
			}
		}
		delta := solve(a, err, d, 1)
		scale, accepted := 1., false
		for t := 0; t < 14; t++ {
			w := v
			for i, j := range idx {
				w[j] += scale * delta[i]
			}
			physical := true
			for _, vm := range w[n:] {
				if !(vm > 1e-8) {
					physical = false
				}
			}
			if physical {
				powers(y, w[:], z[:], s[:])
				if mismatch(target[:], s[:], idx, err) < old {
					v = w
					accepted = true
					break
				}
			}
			scale *= .5
		}
		if !accepted {
			panic("Newton step failed")
		}
	}
	panic("Newton did not converge")
}
func acRun() uint32 {
	h := seed
	for s := 0; s < 20; s++ {
		h = nrCase(h, s)
	}
	return h
}

func root(p []int, i int) int {
	for i != p[i] {
		i = p[i]
	}
	return i
}
func connected(edges []branch, skip int) bool {
	var p [n]int
	left := n
	for i := range p {
		p[i] = i
	}
	for i, e := range edges {
		if i != skip {
			a, b := root(p[:], e.f), root(p[:], e.t)
			if a != b {
				if a < b {
					p[b] = a
				} else {
					p[a] = b
				}
				left--
				if left == 1 {
					return true
				}
			}
		}
	}
	return false
}
func stamp(a []float64, i, j int, x float64) {
	if i != 0 && j != 0 {
		a[(i-1)*reduced+j-1] += x
	}
}
func sens(a []float64, i, j int) float64 {
	if i != 0 && j != 0 {
		return a[(i-1)*reduced+j-1]
	}
	return 0.
}
func dcRun() uint32 {
	e := fixture(-1)
	a, h, l := make([]float64, reduced*reduced), make([]float64, m*n), make([]float64, m*m)
	var k [m]float64
	var flags [m]uint32
	for i, b := range e {
		c := (1 / b.x) / b.tap
		k[i] = c
		stamp(a, b.f, b.f, c)
		stamp(a, b.t, b.t, c)
		stamp(a, b.f, b.t, -c)
		stamp(a, b.t, b.f, -c)
	}
	inv := solve(a, nil, reduced, reduced)
	for i, b := range e {
		for j := 0; j < n; j++ {
			h[i*n+j] = k[i] * (sens(inv, b.f, j) - sens(inv, b.t, j))
		}
	}
	for j, b := range e {
		if !connected(e, j) {
			flags[j] = 1
			continue
		}
		d := 1 - (h[j*n+b.f] - h[j*n+b.t])
		if math.Abs(d) <= 1e-14 {
			panic("singular contingency")
		}
		for i := 0; i < m; i++ {
			if i == j {
				l[i*m+j] = -1
			} else {
				l[i*m+j] = (h[i*n+b.f] - h[i*n+b.t]) / d
			}
		}
	}
	q := hash(hash(seed, h), l)
	for _, v := range flags {
		q = mix(q, v)
	}
	return q
}

func absz(x complex128) float64 { return math.Max(math.Abs(real(x)), math.Abs(imag(x))) }
func divz(a, b complex128) complex128 {
	s := absz(b)
	u, v, x, y := real(b)/s, imag(b)/s, real(a)/s, imag(a)/s
	d := u*u + v*v
	return complex((x*u+y*v)/d, (y*u-x*v)/d)
}

// Complex Gauss-Jordan on [Y|I] with scaled partial pivoting.
func inverse(a []complex128, scale float64) []complex128 {
	const w = 2 * n
	u, out := make([]complex128, n*w), make([]complex128, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			u[i*w+j] = a[i*n+j] * complex(scale, 0)
		}
		u[i*w+n+i] = 1
	}
	for k := 0; k < n; k++ {
		p, mx := k, 0.
		for i := 0; i < n; i++ {
			mx = math.Max(mx, absz(a[i*n+k])*scale)
		}
		for i := k + 1; i < n; i++ {
			if absz(u[i*w+k]) > absz(u[p*w+k]) {
				p = i
			}
		}
		den := u[p*w+k]
		s := absz(den)
		if !(s > 1e-15*mx) || math.IsInf(s, 0) {
			panic("singular sequence system")
		}
		if p != k {
			for j := k; j < w; j++ {
				u[k*w+j], u[p*w+j] = u[p*w+j], u[k*w+j]
			}
		}
		for j := k + 1; j < w; j++ {
			u[k*w+j] = divz(u[k*w+j], den)
		}
		for i := 0; i < n; i++ {
			if i != k {
				v := u[i*w+k]
				if v != 0 {
					for j := k + 1; j < w; j++ {
						u[i*w+j] -= v * u[k*w+j]
					}
				}
			}
		}
	}
	for i := 0; i < n; i++ {
		copy(out[i*n:(i+1)*n], u[i*w+n:(i+1)*w])
	}
	return out
}
func phase(a, b, c complex128) [3]complex128 {
	bc, d := b+c, b-c
	h, j := a-.5*bc, -.86602540378443864676i*d
	return [3]complex128{a + bc, h + j, h - j}
}
func fault(h uint32, z0, z1, z2, p []complex128, k int, slg bool) uint32 {
	j := k*n + k
	const zf = .015 + .02i
	den := z1[j] + zf
	if slg {
		den = (z0[j] + z1[j]) + (z2[j] + 3*zf)
	}
	i1, i0 := divz(p[k], den), 0i
	if slg {
		i0 = i1
	}
	i2 := i0
	cur := phase(i0, i1, i2)
	var v [3 * n]complex128
	for i := 0; i < n; i++ {
		q := i*n + k
		x := phase(z0[q]*(-i0), p[i]-z1[q]*i1, z2[q]*(-i2))
		copy(v[3*i:3*i+3], x[:])
	}
	return hashz(hashz(h, cur[:]), v[:])
}
func scRun() uint32 {
	y := ybus(fixture(-1), true)
	z0, z1, z2 := inverse(y, .68), inverse(y, 1), inverse(y, .88)
	var p [n]complex128
	for i := range p {
		p[i] = complex(1+.0005*float64(i%9), .003*float64(i%5)-.005)
	}
	h := hashz(hashz(hashz(seed, z0), z1), z2)
	for k := 0; k < n; k++ {
		h = fault(h, z0, z1, z2, p[:], k, true)
		h = fault(h, z0, z1, z2, p[:], k, false)
	}
	return h
}
func main() {
	acRun()
	dcRun()
	scRun()
	t := time.Now()
	a := acRun()
	t1 := time.Since(t).Nanoseconds()
	b := dcRun()
	t2 := time.Since(t).Nanoseconds()
	c := scRun()
	t3 := time.Since(t).Nanoseconds()
	fmt.Printf("%d %d %d %d %d %d\n", t1, t2-t1, t3-t2, a, b, c)
}
