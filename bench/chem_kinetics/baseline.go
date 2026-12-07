// Float64 baseline for the same equilibrium, rate/Jacobian, and implicit-stage fixtures.
package main

import (
	"fmt"
	"math"
	"time"
)

const lnP0 = 11.512925464970229
const gasR = 8.31446261815324

var atoms = [4][8]float64{{1, 0, 1, 0, 1, 0, 0, 0}, {0, 2, 0, 2, 4, 0, 0, 3}, {1, 1, 2, 0, 0, 2, 0, 0}, {0, 0, 0, 0, 0, 0, 2, 1}}
var feed = [8]float64{1, .5, 0, 0, .25, .2, .5, 0}
var g0 = [8]float64{-2, -3, -4, 0, -2.8, -.1, .1, -1.2}

func solve(n int, a, b []float64) {
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if math.Abs(a[i*n+k]) > math.Abs(a[p*n+k]) {
				p = i
			}
		}
		if pivot := a[p*n+k]; pivot == 0 || math.IsNaN(pivot) || math.IsInf(pivot, 0) {
			panic("singular system")
		}
		for j := k; j < n; j++ {
			a[k*n+j], a[p*n+j] = a[p*n+j], a[k*n+j]
		}
		b[p], b[k] = b[k], b[p]
		for i := k + 1; i < n; i++ {
			m := a[i*n+k] / a[k*n+k]
			for j := k + 1; j < n; j++ {
				a[i*n+j] -= m * a[k*n+j]
			}
			b[i] -= m * b[k]
		}
	}
	for i := n - 1; i >= 0; i-- {
		for j := i + 1; j < n; j++ {
			b[i] -= a[i*n+j] * b[j]
		}
		b[i] /= a[i*n+i]
	}
}

func residual(g *[8]float64, b *[4]float64, logp float64, z *[12]float64, x *[8]float64, f *[12]float64) (float64, float64) {
	s := 0.
	for j := 0; j < 8; j++ {
		if !(z[j] > -690 && z[j] < 30) {
			return math.Inf(1), 0
		}
		x[j] = math.Exp(z[j])
		s += x[j]
	}
	lp := logp - math.Log(s)
	for j := 0; j < 8; j++ {
		f[j] = g[j] + (z[j] + lp)
		for k := 0; k < 4; k++ {
			f[j] += z[8+k] * atoms[k][j]
		}
	}
	for k := 0; k < 4; k++ {
		v := 0.
		for j := 0; j < 8; j++ {
			v += atoms[k][j] * x[j]
		}
		f[8+k] = (v - b[k]) / b[k]
	}
	err := 0.
	for _, v := range f {
		if math.IsNaN(v) || math.IsInf(v, 0) {
			return math.Inf(1), s
		}
		err = math.Max(err, math.Abs(v))
	}
	return err, s
}

func equilibrium(i int, out []float64) {
	var x, g [8]float64
	var b [4]float64
	var z, f [12]float64
	var a [144]float64
	total := 0.
	for _, v := range feed {
		total += v
	}
	t := float64(650 + (13*i)%501)
	lp := math.Log(float64(90000+1000*(i%97))) - lnP0
	for j := 0; j < 8; j++ {
		y := feed[j] / total
		z[j] = math.Log(math.Max(y, .125/8))
		g[j] = g0[j] + .0005*(t-900)*float64(j-3)
		for k := 0; k < 4; k++ {
			b[k] += atoms[k][j] * y
		}
	}
	for it := 0; it <= 180; it++ {
		err, s := residual(&g, &b, lp, &z, &x, &f)
		if err < 2e-13 {
			for j, v := range x {
				out[j] = v * total
			}
			return
		}
		for u := 0; u < 12; u++ {
			for v := 0; v < 12; v++ {
				d := 0.
				switch {
				case u < 8 && v < 8:
					d = -x[v] / s
					if u == v {
						d += 1
					}
				case u < 8:
					d = atoms[v-8][u]
				case v < 8:
					d = atoms[u-8][v] * x[v] / b[u-8]
				}
				a[12*u+v] = d
			}
		}
		for j := range f {
			f[j] = -f[j]
		}
		solve(12, a[:], f[:])
		accepted := false
		h := 1.
		for back := 0; back < 48; back++ {
			var next, work [12]float64
			for j := range z {
				next[j] = z[j] + h*f[j]
			}
			if trial, _ := residual(&g, &b, lp, &next, &x, &work); trial < err {
				z = next
				accepted = true
				break
			}
			h *= .5
		}
		if !accepted {
			panic("line search stalled")
		}
	}
	panic("iteration limit")
}

type reaction struct {
	l, r        [12]int
	reversible  bool
	a, beta, ea float64
}

var rx [24]reaction
var wgs = []reaction{{[12]int{1, 1, 0, 0}, [12]int{0, 0, 1, 1}, true, 8, 0, 0}}
var rob = []reaction{{[12]int{1, 0, 0}, [12]int{0, 1, 0}, false, .04, 0, 0},
	{[12]int{0, 1, 1}, [12]int{1, 0, 1}, false, 1e4, 0, 0}, {[12]int{0, 2, 0}, [12]int{0, 1, 1}, false, 3e7, 0, 0}}

func mono(x []float64, a *[12]int, d int, p float64) float64 {
	for j, v := range x {
		e := a[j]
		if j == d {
			if e == 0 {
				return 0
			}
			p *= float64(e)
			e--
		}
		for k := 0; k < e; k++ {
			p *= v
		}
	}
	return p
}

func kinetics(rx []reaction, t float64, g, x, progress, f, jac []float64) {
	for i := range f {
		f[i] = 0
	}
	for i := range jac {
		jac[i] = 0
	}
	n := len(x)
	lt, rt := math.Log(t), gasR*t
	for i := range rx {
		r := &rx[i]
		k := r.a
		if r.beta != 0 || r.ea != 0 {
			k = math.Exp(math.Log(r.a) + (r.beta*lt - r.ea/rt))
		}
		rev := 0.
		if r.reversible {
			dg, dn := 0., 0
			for j := 0; j < n; j++ {
				nu := r.r[j] - r.l[j]
				dg += float64(nu) * g[j]
				dn += nu
			}
			rev = math.Exp(dg - float64(dn)*(lnP0-math.Log(rt)))
		}
		right := func(d int) float64 {
			if rev == 0 {
				return 0
			}
			return mono(x, &r.r, d, rev)
		}
		w := k * (mono(x, &r.l, -1, 1) - right(-1))
		progress[i] = w
		for j := 0; j < n; j++ {
			f[j] += float64(r.r[j]-r.l[j]) * w
		}
		for c := 0; c < n; c++ {
			d := k * (mono(x, &r.l, c, 1) - right(c))
			for j := 0; j < n; j++ {
				jac[n*j+c] += float64(r.r[j]-r.l[j]) * d
			}
		}
	}
}

func rates(i int, out []float64) {
	var g, x [12]float64
	for j := range x {
		x[j] = .125 + float64((3*i+5*j)%64)*.015625
		g[j] = float64(j-5) * .03125
	}
	kinetics(rx[:], float64(500+(11*i)%400), g[:], x[:], out[:24], out[24:36], out[36:])
}

func reactor(i int, out []float64) {
	n, t, rx := 3, 300., rob
	x, g := [4]float64{1 + float64(i%7)*.03125}, [4]float64{}
	if i%2 == 0 {
		n, t, rx = 4, 900, wgs
		x[1] = .75
		g = [4]float64{.2, -.1, -.4, .3}
	}
	h := .00001
	for step := 0; step < 56; step++ {
		var p [3]float64
		var f [4]float64
		var a [16]float64
		kinetics(rx, t, g[:n], x[:n], p[:], f[:n], a[:n*n])
		for j := 0; j < n; j++ {
			f[j] *= h
			for k := 0; k < n; k++ {
				d := 0.
				if j == k {
					d = 1
				}
				a[j*n+k] = d - h*a[j*n+k]
			}
		}
		solve(n, a[:n*n], f[:n])
		for j := 0; j < n; j++ {
			x[j] += f[j]
		}
		h *= 1.22
	}
	copy(out, x[:])
}

func digest(xs []float64) uint32 {
	h := uint32(2166136261)
	for _, x := range xs {
		if !(math.Abs(x) < 1e8) {
			panic("nonfinite output")
		}
		d := .5
		if x < 0 {
			d = -.5
		}
		h = (h ^ uint32(int64(100000*x+d))) * 16777619
	}
	return h
}

func main() {
	for i := range rx {
		q := &rx[i]
		q.l[i%12], q.r[(i+1)%12] = 1, 1
		if i%4 != 0 {
			q.l[(i+3)%12], q.r[(i+7)%12] = 1, 1
		}
		if i%3 == 0 {
			q.beta = .125
		}
		q.a, q.ea, q.reversible = .25+.0625*float64(i+1), 50*float64(i+1), i%2 != 0
	}
	a, b, d := make([]float64, 4000), make([]float64, 900000), make([]float64, 200)
	equilibrium(0, a[:8])
	rates(0, b[:180])
	reactor(0, d[:4])
	reactor(1, d[:4])
	t0 := time.Now()
	for i := 0; i < 500; i++ {
		equilibrium(i, a[i*8:i*8+8])
	}
	t1 := time.Now()
	for i := 0; i < 5000; i++ {
		rates(i, b[i*180:i*180+180])
	}
	t2 := time.Now()
	for i := 0; i < 50; i++ {
		reactor(i, d[i*4:i*4+4])
	}
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), digest(a), digest(b), digest(d))
}
