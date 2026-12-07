// Scalar Go counterpart of the C11 kernels, on contiguous cell-major slices.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const g float64 = 1.4

// Use the rounded binary64 difference rather than Go's folded untyped constant.
var gm = func(g float64) float64 { return g - 1 }(g)

type flight [4]float64

func energy(q flight) float64 { return q[3]/gm + (0.5*q[0])*(q[1]*q[1]+q[2]*q[2]) }
func physical(q flight, e float64) flight {
	j := q[0] * q[1]
	return flight{j, j*q[1] + q[3], j * q[2], q[1] * (e + q[3])}
}
func correction(q flight, e, s, sm, d, es float64) flight {
	a := physical(q, e)
	m := s * (d - q[0])
	return flight{a[0] + m, a[1] + s*(d*sm-a[0]), a[2] + m*q[2], a[3] + s*(es-e)}
}
func hllc(l, r flight) flight {
	dl, ul, vl, pl := l[0], l[1], l[2], l[3]
	dr, ur, vr, pr := r[0], r[1], r[2], r[3]
	el, er := energy(l), energy(r)
	if ul == ur && pl == pr {
		if ul >= 0 {
			return physical(l, el)
		}
		return physical(r, er)
	}
	a, b := math.Sqrt(dl), math.Sqrt(dr)
	w, z := a/(a+b), b/(a+b)
	du, dv, u := ur-ul, vr-vl, w*ul+z*ur
	cl2, cr2 := g*(pl/dl), g*(pr/dr)
	cl, cr := math.Sqrt(cl2), math.Sqrt(cr2)
	c := math.Sqrt((w*cl2 + z*cr2) + (0.5*gm*(w*z))*(du*du+dv*dv))
	sl, sr := math.Min(math.Min(ul-cl, ur-cr), u-c), math.Max(math.Max(ul+cl, ur+cr), u+c)
	if sl >= 0 {
		return physical(l, el)
	}
	if sr <= 0 {
		return physical(r, er)
	}
	a, b = dl*(sl-ul), dr*(sr-ur)
	sm := ((pr - pl) + (a*ul - b*ur)) / (a - b)
	ps := pl + a*(sm-ul)
	if sm > sl && sm < sr {
		ds, dt := a/(sl-sm), b/(sr-sm)
		le, re := ((sl-ul)*el+(ps*sm-pl*ul))/(sl-sm), ((sr-ur)*er+(ps*sm-pr*ur))/(sr-sm)
		if ds > 0 && dt > 0 && le > (0.5*ds)*(sm*sm+vl*vl) && re > (0.5*dt)*(sm*sm+vr*vr) {
			if sm >= 0 {
				return correction(l, el, sl, sm, ds, le)
			}
			return correction(r, er, sr, sm, dt, re)
		}
	}
	fl, fr := physical(l, el), physical(r, er)
	dj := flight{dr - dl, fr[0] - fl[0], dr*vr - dl*vl, er - el}
	a, b = sr/(sr-sl), -sl/(sr-sl)
	var out flight
	for k := range out {
		out[k] = (a*fl[k] + b*fr[k]) + (a*sl)*dj[k]
	}
	return out
}
func finite(x float64) bool     { return !math.IsNaN(x) && !math.IsInf(x, 0) }
func good(q flight) bool        { return q[0] > 0 && q[3] > 0 && finite(q[3]) && finite(q[1]) && finite(q[2]) }
func p1(d, j, e float64) flight { u := j / d; return flight{d, u, 0, gm * (e - (0.5*u)*j)} }
func p2(q []float64, k int, vert bool) flight {
	d, j, h, e := q[k], q[k+1], q[k+2], q[k+3]
	u, v := j/d, h/d
	p := gm * (e - 0.5*(u*j+v*h))
	if vert {
		return flight{d, v, u, p}
	}
	return flight{d, u, v, p}
}
func weno(a, b, c, d, e float64) float64 {
	s := math.Max(math.Max(math.Abs(a), math.Abs(b)), math.Max(math.Abs(c), math.Max(math.Abs(d), math.Abs(e))))
	if s == 0 {
		return 0
	}
	if s != 1 {
		a /= s
		b /= s
		c /= s
		d /= s
		e /= s
	}
	ab, bc, cd, de := b-a, c-b, d-c, e-d
	p, q, r, x, y, z := bc-ab, cd-bc, de-cd, 3*bc-ab, bc+cd, de-3*cd
	b0 := 1e-6 + (1.0833333333333333*(p*p) + 0.25*(x*x))
	b1 := 1e-6 + (1.0833333333333333*(q*q) + 0.25*(y*y))
	b2 := 1e-6 + (1.0833333333333333*(r*r) + 0.25*(z*z))
	w0, w1, w2 := 0.1/(b0*b0), 0.6/(b1*b1), 0.3/(b2*b2)
	return s * (c + ((w0*((5*bc-2*ab)/6)+w1*((bc+2*cd)/6))+w2*((4*cd-de)/6))/((w0+w1)+w2))
}
func clamp(i, n int) int {
	if i < 0 {
		return 0
	}
	if i >= n {
		return n - 1
	}
	return i
}
func wrap(i, n int) int {
	if i < 0 {
		return i + n
	}
	if i >= n {
		return i - n
	}
	return i
}
func trace1(q []float64, n, i, dir int) flight {
	a, b, c, d, e := 3*clamp(i-2*dir, n), 3*clamp(i-dir, n), 3*clamp(i, n), 3*clamp(i+dir, n), 3*clamp(i+2*dir, n)
	p := p1(weno(q[a], q[b], q[c], q[d], q[e]), weno(q[a+1], q[b+1], q[c+1], q[d+1], q[e+1]), weno(q[a+2], q[b+2], q[c+2], q[d+2], q[e+2]))
	if good(p) {
		return p
	}
	return p1(q[c], q[c+1], q[c+2])
}
func face1(q []float64, n, i int) flight { return hllc(trace1(q, n, i-1, 1), trace1(q, n, i, -1)) }
func blend(b, e, w float64) float64 {
	if w == 1 {
		return e
	}
	return b + w*(e-b)
}
func stage1(b, q []float64, n int, dt, w float64, out []float64) bool {
	l := face1(q, n, 0)
	for i := 0; i < n; i++ {
		r := face1(q, n, i+1)
		j := 3 * i
		out[j] = blend(b[j], q[j]+dt*(l[0]-r[0]), w)
		out[j+1] = blend(b[j+1], q[j+1]+dt*(l[1]-r[1]), w)
		out[j+2] = blend(b[j+2], q[j+2]+dt*(l[3]-r[3]), w)
		if !good(p1(out[j], out[j+1], out[j+2])) {
			return false
		}
		l = r
	}
	return true
}
func sod(q, a, b, c []float64, n int) {
	dx := 1 / float64(n)
	for i := 0; i < n; i++ {
		d, p := 0.125, 0.1
		if i < n/2 {
			d, p = 1, 1
		}
		q[3*i], q[3*i+1], q[3*i+2] = d, 0, p/gm
	}
	for k := 0; k < 300; k++ {
		s := 0.0
		for i := 0; i < n; i++ {
			j := 3 * i
			p := p1(q[j], q[j+1], q[j+2])
			s = math.Max(s, math.Abs(p[1])+math.Sqrt(g*(p[3]/p[0])))
		}
		dt := dx * (0.45 / s)
		j := 0
		for ; j < 17; j++ {
			d := dt / dx
			if stage1(q, q, n, d, 1, a) && stage1(q, a, n, d, 0.25, b) && stage1(q, b, n, d, 2.0/3, c) {
				break
			}
			dt *= 0.5
		}
		if j == 17 {
			panic("invalid Sod stage")
		}
		copy(q, c)
	}
}
func extrap(l, c, r, s float64) float64 {
	a, b := c-l, r-c
	m := 0.0
	if a > 0 && b > 0 {
		m = math.Min(a, b)
	} else if a < 0 && b < 0 {
		m = math.Max(a, b)
	}
	if m == 0 {
		return c
	}
	o := a
	if m == a {
		o = b
	}
	return c + s*(m*(2/(1+m/o)))
}
func sample(q []float64, n, i, j int, v bool) flight {
	x := wrap(i, n)
	if v {
		return p2(q, 4*(j+n*x), true)
	}
	return p2(q, 4*(x+n*j), false)
}
func trace2(q []float64, n, i, j int, v bool, s float64) flight {
	l, c, r := sample(q, n, i-1, j, v), sample(q, n, i, j, v), sample(q, n, i+1, j, v)
	var p flight
	for k := range p {
		p[k] = extrap(l[k], c[k], r[k], s)
	}
	if good(p) {
		return p
	}
	return c
}
func face2(q []float64, n, i, j int, v bool) flight {
	i = wrap(i, n)
	return hllc(trace2(q, n, i-1, j, v, 0.5), trace2(q, n, i, j, v, -0.5))
}
func stage2(b, q []float64, n int, rx, ry, w float64, out []float64) bool {
	for y := 0; y < n; y++ {
		l := face2(q, n, 0, y, false)
		for x := 0; x < n; x++ {
			r, s, t := face2(q, n, x+1, y, false), face2(q, n, y, x, true), face2(q, n, y+1, x, true)
			j := 4 * (y*n + x)
			for k, v := range [4]int{0, 2, 1, 3} {
				out[j+k] = blend(b[j+k], q[j+k]+(rx*(l[k]-r[k])+ry*(s[v]-t[v])), w)
			}
			if !good(p2(out, j, false)) {
				return false
			}
			l = r
		}
	}
	return true
}
func vortex(q, a, b []float64, n int) {
	dx := 10 / float64(n)
	for i := 0; i < n*n; i++ {
		x, y := dx*(float64(i%n)+0.5)-5, dx*(float64(i/n)+0.5)-5
		s := 0.477464829275686 * math.Exp(0.5*(1-(x*x+y*y)))
		t := 1 - 0.14285714285714285*(s*s)
		d, u, v, p := math.Pow(t, 2.5), 1-s*y, 0.5+s*x, math.Pow(t, 3.5)
		j, h := d*u, d*v
		q[4*i], q[4*i+1], q[4*i+2], q[4*i+3] = d, j, h, p/gm+0.5*(u*j+v*h)
	}
	for k := 0; k < 80; k++ {
		s := 0.0
		for i := 0; i < n*n; i++ {
			p := p2(q, 4*i, false)
			c := math.Sqrt(g * (p[3] / p[0]))
			s = math.Max(s, (math.Abs(p[1])+c)/dx+(math.Abs(p[2])+c)/dx)
		}
		dt := 0.45 / s
		j := 0
		for ; j < 17; j++ {
			d := dt / dx
			if stage2(q, q, n, d, d, 1, a) && stage2(q, a, n, d, d, 0.5, b) {
				break
			}
			dt *= 0.5
		}
		if j == 17 {
			panic("invalid vortex stage")
		}
		copy(q, b)
	}
}

type side struct{ d, u, p, c float64 }

func primitive(d, u, p float64) side { return side{d, u, p, math.Sqrt(g * (p / d))} }
func curve(p float64, q side) (float64, float64) {
	gp := g + 1
	if p > q.p {
		den := p + (gm/gp)*q.p
		w := math.Sqrt((2 / (gp * q.d)) / den)
		jump := p - q.p
		return jump * w, w * (1 - 0.5*(jump/den))
	}
	x := (gm / (2 * g)) * math.Log(p/q.p)
	z := math.Exp(x)
	dz := z - 1
	if x > -0.5 {
		dz = math.Expm1(x)
	}
	return (2 * q.c / gm) * dz, (q.c * z) / (g * p)
}
func residual(p float64, l, r side, du float64) (float64, float64, float64, float64) {
	fl, dl := curve(p, l)
	fr, dr := curve(p, r)
	return (fl + fr) + du, dl + dr, fl, fr
}
func exact(l, r side) (float64, float64) {
	a, du, z := gm/(2*g), r.u-l.u, 2/gm
	gap := z*(l.c+r.c) - du
	if du == 0 && l.p == r.p {
		return l.p, l.u
	}
	if gap <= 0 {
		return 0, 0.5 * ((l.u + z*l.c) + (r.u - z*r.c))
	}
	lo, hi := math.Min(l.p, r.p), math.Max(l.p, r.p)
	den := l.c*math.Pow(lo/l.p, a) + r.c*math.Pow(lo/r.p, a)
	p := lo * math.Pow(((0.5*gm)*gap)/den, 1/a)
	flo, _, _, _ := residual(lo, l, r, du)
	if flo < 0 {
		for v, _, _, _ := residual(hi, l, r, du); v < 0; v, _, _, _ = residual(hi, l, r, du) {
			hi *= 2
		}
		p = math.Max(lo, math.Min(p, hi))
	} else if flo > 0 {
		hi, lo = lo, 0
		if p > 0 {
			p = math.Min(p, hi)
		} else {
			p = 0.5 * hi
		}
	} else {
		p = lo
	}
	if flo != 0 {
		for i := 0; i < 128; i++ {
			f, df, _, _ := residual(p, l, r, du)
			if f == 0 || hi-lo <= 1e-15*p {
				break
			}
			if f < 0 {
				lo = p
			}
			if f > 0 {
				hi = p
			}
			v, m := p-f/df, lo+0.5*(hi-lo)
			if m == lo || m == hi {
				break
			}
			p = m
			if v > lo && v < hi {
				p = v
			}
		}
	}
	_, _, fl, fr := residual(p, l, r, du)
	return p, 0.5 * ((l.u + r.u) + (fr - fl))
}
func batch(q []float64) {
	for i := 0; i < 40000; i++ {
		l := primitive(0.6+float64((67*i)%907)*0.005, float64((37*i)%1993-996)*0.003, 0.08+float64((23*i)%991)*0.011)
		r := primitive(0.9+float64((73*i)%911)*0.004, float64((91*i)%2003-1001)*0.003, 0.12+float64((13*i)%983)*0.009)
		q[2*i], q[2*i+1] = exact(l, r)
	}
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	n, k := 0, 0
	switch os.Args[1] {
	case "sod":
		n, k = 2048, 3
	case "vortex":
		n, k = 96*96, 4
	case "exact":
		n, k = 40000, 2
	default:
		os.Exit(2)
	}
	q, a, b, c := make([]float64, n*k), make([]float64, n*k), make([]float64, n*k), make([]float64, n*k)
	start := time.Now()
	switch os.Args[1] {
	case "sod":
		sod(q, a, b, c, n)
	case "vortex":
		vortex(q, a, b, 96)
	case "exact":
		batch(q)
	}
	fmt.Printf("%.6f ", float64(time.Since(start).Nanoseconds())/1e6)
	for j := 0; j < k; j++ {
		if j != 0 {
			fmt.Print(":")
		}
		s := 0.0
		for i := 0; i < n; i++ {
			x := q[i*k+j]
			if !finite(x) {
				panic("nonfinite output")
			}
			s += x * float64(1+((13*i)%97))
		}
		fmt.Print(int64(math.Round(s * 10000 / float64(n))))
	}
	fmt.Println()
}
