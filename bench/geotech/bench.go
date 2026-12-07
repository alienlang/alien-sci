// Native single-threaded binary64 baseline for the geotech comparison.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type slice struct{ s, c, w, u, cl, t, d float64 }
type pair struct{ f, m float64 }

const nslice = 30
const ncell = 128
const kh = 0.025

func sq(x float64) float64 { return x * x }
func ground(x float64) float64 {
	if x <= 0 {
		return 10
	}
	if x >= 20 {
		return 0
	}
	return 10 - 0.5*x
}
func build(a *[nslice]slice, x0, x1, sag float64) bool {
	y0, dx := ground(x0), x1-x0
	dy := ground(x1) - y0
	length := dx * math.Sqrt(1+sq(dy/dx))
	t := sag / length
	h := 0.125/t - 0.5*t
	rr := h + t
	r, ux, uy := length*rr, dx/length, dy/length
	c0, c1, cx := (h*ux+0.5*uy)/rr, (h*ux-0.5*uy)/rr, 0.5*dx-h*dy
	u0, width := -cx/r, dx/nslice
	bed := func(x float64) float64 {
		d := x - x0
		u := (d - cx) / r
		return y0 + d*((u0+u)/(c0+math.Sqrt((1-u)*(1+u))))
	}
	if !(c0 > 1e-8 && c1 > 1e-8 && math.Abs(u0) < 1 && 10 > bed(0) && 0 > bed(20)) {
		return false
	}
	tau := math.Tan(0.4487989505128276)
	for i := range a {
		x := x0 + width*(float64(i)+0.5)
		u := ((x - x0) - cx) / r
		c := math.Sqrt((1 - u) * (1 + u))
		ht := ground(x) - bed(x)
		w := (20 * ht) * width
		if !(c > 0 && w > 0) {
			return false
		}
		a[i] = slice{-u, c, w, 0.15 * (w / c), 10 * (width / c), tau, c - (0.5*ht)/r}
	}
	return true
}
func scalar(a *[nslice]slice, f float64) pair {
	var sum, der float64
	for _, x := range a {
		b := f*x.c + x.t*x.s
		if !(b > f*1e-14) {
			return pair{math.NaN(), math.NaN()}
		}
		net := x.w - x.u*x.c
		q, rate := x.cl/f, 1/f
		if f*net-x.cl*x.s > 0 {
			q, rate = (x.cl*x.c+net*x.t)/b, x.c/b
		}
		sum += q
		der += q * rate
	}
	return pair{sum, der}
}
func bishop(a *[nslice]slice) (float64, float64) {
	var w, d, ord, pole float64
	for _, x := range a {
		h := kh * x.w
		w += x.w
		d += x.w*x.s + h*x.d
		ord += x.cl + x.t*max(0, (x.w*x.c-h*x.s)-x.u)
		pole = max(pole, (-x.t*x.s)/(x.c-1e-13))
	}
	if !(d > 0) {
		return 0, w
	}
	seed := ord / d
	lo := max(1e-65, pole)
	hi := max(1, max(2*lo, seed))
	if !(scalar(a, lo).f > d) {
		return 0, w
	}
	for i := 0; scalar(a, hi).f > d && i < 64; i++ {
		hi *= 2
	}
	x := lo + 0.5*(hi-lo)
	if seed > lo && seed < hi {
		x = seed
	}
	for i := 0; i <= 72; i++ {
		q := scalar(a, x)
		f := d - q.f
		if math.Abs(f) <= d*2e-15 {
			return x, w
		}
		if f < 0 {
			lo = x
		} else {
			hi = x
		}
		y := x - f/q.m
		if !(q.m > 0 && y > lo && y < hi) {
			y = lo + 0.5*(hi-lo)
		}
		if y == x {
			break
		}
		x = y
	}
	return 0, w
}
func sweep(a *[nslice]slice, f, l, weight float64) pair {
	if !(f > 0 && !math.IsInf(f, 0) && math.Abs(l) <= 4) {
		return pair{math.NaN(), math.NaN()}
	}
	var e, m float64
	for _, x := range a {
		h := kh * x.w
		contact := (x.w + l*h) - (x.u*(x.c-l*x.s) + (x.cl/f)*(x.s+l*x.c))
		tp, k := 0.0, x.cl/f
		if contact > 0 {
			tp, k = x.t/f, (x.cl-x.u*x.t)/f
		}
		aa, b := x.s-tp*x.c, x.c+tp*x.s
		den := b - aa*l
		if !(den > 1e-14 && b > 1e-14) {
			return pair{math.NaN(), math.NaN()}
		}
		en := ((e*den + (b*h + aa*x.w)) - k) / den
		n := ((x.w - k*x.s) - e*l + en*l) / b
		m += (k + tp*n) - (x.w*x.s + h*x.d)
		e = en
	}
	return pair{e / weight, m / weight}
}
func norm(p pair) float64 { return max(math.Abs(p.f), math.Abs(p.m)) }
func mp(a *[nslice]slice, f, w float64) float64 {
	l := 0.0
	r := sweep(a, f, l, w)
	for i := 0; i <= 36; i++ {
		err := norm(r)
		if err <= 2e-14 {
			return f
		}
		hf, hl := 1e-5*f, 1e-5
		if l >= 0 {
			hl = -hl
		}
		s, t := sweep(a, f+hf, l, w), sweep(a, f, l+hl, w)
		aa, b, c, d := (s.f-r.f)/hf, (t.f-r.f)/hl, (s.m-r.m)/hf, (t.m-r.m)/hl
		det := aa*d - b*c
		df, dl := (b*r.m-d*r.f)/det, (c*r.f-aa*r.m)/det
		moved := false
		for z := 1.0; z >= 0x1p-14; z *= 0.5 {
			x, y := f+z*df, l+z*dl
			q := sweep(a, x, y, w)
			if norm(q) < err {
				f = x
				l = y
				r = q
				moved = true
				break
			}
		}
		if !moved {
			break
		}
	}
	return 0
}
func hash(h uint32, x, scale float64) uint32 { return h*257 + uint32(x*scale+0.5) }
func slope() uint32 {
	best := [2]float64{math.Inf(1), math.Inf(1)}
	for m := 0; m < 2; m++ {
		for i := 0; i < 500; i++ {
			s, t, u := float64(i%10)/9, float64((i/10)%10)/9, float64(i/100)/4
			var a [nslice]slice
			if !build(&a, (1-s)*-6+s*-2, (1-t)*22+t*26, (1-u)*4+u*6) {
				continue
			}
			f, w := bishop(&a)
			if m != 0 && f > 0 {
				f = mp(&a, f, w)
			}
			if f > 0 && f < best[m] {
				best[m] = f
			}
		}
	}
	if math.IsInf(best[0], 1) || math.IsInf(best[1], 1) {
		panic("no admissible circle")
	}
	return hash(hash(0, best[0], 1e8), best[1], 1e8)
}
func corner(a, b, z float64) float64 {
	if a == 0 || b == 0 {
		return 0
	}
	hi, lo := max(a, b), min(a, b)
	s := max(hi, z)
	x, y, w := hi/s, lo/s, z/s
	r := math.Sqrt(sq(x) + (sq(y) + sq(w)))
	d, e := x/r, y/r
	sl, sh := max(lo, z), max(hi, z)
	pl, ql, ph, qh := lo/sl, z/sl, hi/sh, z/sh
	t1, t2 := d*((pl*ql)/(sq(pl)+sq(ql))), e*((ph*qh)/(sq(ph)+sq(qh)))
	return 0.15915494309189535 * (math.Atan2(d*pl, ql) + (t1 + t2))
}
func orient(x, y float64) float64 {
	z := corner(math.Abs(x), math.Abs(y), 2.5)
	if (x < 0) == (y < 0) {
		return z
	}
	return -z
}
func stress() uint32 {
	var h uint32
	for i := 0; i < 4096; i++ {
		x, y := -2+float64(i%64)*0.15625, -2+float64(i/64)*0.15625
		var sum float64
		for j := 0; j < 16; j++ {
			a, b := 1.75*float64(j%4)-x, 1.5*float64(j/4)-y
			c, d := a+1.25, b+0.875
			sum += float64(40+j) * ((orient(c, d) - orient(c, b)) - (orient(a, d) - orient(a, b)))
		}
		h = hash(h, sum, 1e5)
	}
	return h
}
func load(i int) float64 { return 1 + 0.001*float64(min(i, 500-i)) }
func column() uint32 {
	var g [ncell + 1]float64
	var q, p, k, m, z, w [ncell]float64
	anchor, dt, dz := -1.0, 0.000125, 0.0078125
	fac := 0.5 * ((dt / dz) / dz)
	for i := range q {
		if i < 48 {
			p[i], k[i] = 1, 0.5
		} else if i < 96 {
			p[i], k[i] = 1.5, 0.875
		} else {
			p[i], k[i] = 0.75, 0.25
		}
	}
	g[0] = fac * (2 * k[0])
	for i := 1; i < ncell; i++ {
		l, h := min(k[i-1], k[i]), max(k[i-1], k[i])
		g[i] = fac * (l / (0.5 + 0.5*(l/h)))
	}
	for t := 1; t <= 500; t++ {
		src := (load(t-1) + anchor) - (load(t) - anchor)
		margin, last := 1.0, 0.0
		for i := range q {
			a, b := g[i]/p[i], g[i+1]/p[i]
			base := 1 + a*margin
			den := base + b
			last = ((src + 2*q[i]) + a*last) / den
			margin = base / den
			z[i] = last
			m[i] = b / den
		}
		last = 0
		for i := ncell - 1; i >= 0; i-- {
			last = z[i] + m[i]*last
			w[i] = last
		}
		accum, corr := 0.0, 0.0
		for i := range q {
			yy := p[i]*(w[i]-(src+2*q[i])) - corr
			s := accum + yy
			corr = (s - accum) - yy
			accum = s
			q[i] = w[i] - q[i]
		}
		flux := -g[0] * w[0]
		if math.Abs(accum-flux) > 1e-9*max(1, max(math.Abs(accum), math.Abs(flux))) {
			panic("consolidation balance")
		}
		anchor = -anchor
	}
	var h uint32
	for _, d := range q {
		h = hash(h, (load(500)+anchor)+d, 1e8)
	}
	return h
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var fn func() uint32
	var count, loops int
	switch os.Args[1] {
	case "slope":
		fn, count, loops = slope, 15000, 10
	case "stress":
		fn, count, loops = stress, 65536, 10
	case "column":
		fn, count, loops = column, 64000, 20
	default:
		os.Exit(2)
	}
	want := fn()
	start := time.Now()
	for i := 0; i < loops; i++ {
		if fn() != want {
			panic("unstable checksum")
		}
	}
	fmt.Printf("CHECK %d %d %d\n", want, count, time.Since(start).Nanoseconds()/int64(loops))
}
