// Standalone Go arm with packed rows and one goroutine per parallel chain.
package main

import (
	"fmt"
	"math"
	"os"
	"sync"
	"time"
)

const dim = 16
const obs = 24
const particles = 2048
const gamma uint64 = 0x9e3779b97f4a7c15
const base uint32 = 2166136261
const params = dim + dim*(dim+1)/2

type rng uint64

func mix(s uint64) uint64 {
	s = (s ^ (s >> 30)) * 0xbf58476d1ce4e5b9
	s = (s ^ (s >> 27)) * 0x94d049bb133111eb
	return s ^ (s >> 31)
}
func (r *rng) unit() float64 {
	*r += rng(gamma)
	return float64(mix(uint64(*r))>>11) * 0x1p-53
}
func (r *rng) normal() float64 {
	a := math.Sqrt(-2 * math.Log(1-r.unit()))
	return a * math.Cos(6.283185307179586*(1-r.unit()))
}
func quant(x float64, h uint32) uint32 {
	if !fin(x) || math.Abs(x) > 1e12 {
		panic("nonfinite benchmark lane")
	}
	return (h ^ uint32(int64(100000*x))) * 16777619
}
func hash(x []float64, h uint32) uint32 {
	for _, v := range x {
		h = quant(v, h)
	}
	return h
}
func fin(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }
func clamp(x, lo, hi float64) float64 {
	if x < lo {
		return lo
	}
	if x > hi {
		return hi
	}
	return x
}
func design(n int, use bool) []float64 {
	if !use {
		return nil
	}
	x := make([]float64, n*obs)
	for k := range x {
		j, i := k/n, k%n
		x[k] = 0.125 * float64(((j+1)*(i+1)+3*(j%7))%17-8)
	}
	return x
}
func evaluate(x, q, g []float64) float64 {
	n := len(q)
	s, lp := 0.0, 0.0
	for _, v := range q {
		s += v
	}
	mu := (0.6 / (0.4 + 0.6*float64(n))) * s
	for i, v := range q {
		g[i] = 2.5 * (mu - v)
		lp += (0.5 * v) * g[i]
	}
	for off := 0; off < len(x); off += n {
		y, z := 1.0, 0.0
		if (off/n)*5%11 >= 6 {
			y = -1.0
		}
		for i, v := range q {
			z += x[off+i] * v
		}
		z *= y
		u, direct, numerator := math.Exp(-math.Abs(z)), 0.0, 0.0
		if z < 0 {
			direct, numerator = z, 1.0
		} else {
			numerator = u
		}
		lp += direct - math.Log(1+u)
		w := y * (numerator / (1 + u))
		for i := range q {
			g[i] += w * x[off+i]
		}
	}
	return lp
}

type vec8 [8]float64
type phase struct {
	q, p, g vec8
	lp      float64
}
type orbit struct {
	f     []float64
	v     vec8
	lp, k float64
}
type tree struct {
	lo, hi, pick      phase
	rho               vec8
	peak, mass, alpha float64
	steps             int
	valid             bool
}
type chainResult struct {
	q   [8000]float64
	v   vec8
	eps float64
}

func dot(a, p, v vec8) float64 {
	t := 0.0
	for i := range v {
		t += a[i] * (p[i] * v[i])
	}
	return t
}
func forward(a, b phase, r, v vec8) bool {
	x, y := dot(r, a.p, v), dot(r, b.p, v)
	return fin(x) && fin(y) && x > 0 && y > 0
}
func leaf(x phase, o *orbit, eps float64) tree {
	h := 0.5 * eps
	for i := range x.q {
		x.p[i] += h * x.g[i]
		x.q[i] += eps * (o.v[i] * x.p[i])
	}
	x.lp = evaluate(o.f, x.q[:], x.g[:])
	for i := range x.p {
		x.p[i] += h * x.g[i]
	}
	w := (x.lp - o.lp) + (o.k - 0.5*dot(x.p, x.p, o.v))
	alpha := 0.0
	if fin(w) {
		if w >= 0 {
			alpha = 1
		} else {
			alpha = math.Exp(w)
		}
	}
	return tree{x, x, x, x.p, w, 1, alpha, 1, fin(w) && w >= -1000}
}
func reject(a, b tree) tree { a.alpha += b.alpha; a.steps += b.steps; a.valid = false; return a }
func merge(a, b tree, v vec8, r *rng, back, outer bool) tree {
	l, h := &a, &b
	if back {
		l, h = h, l
	}
	peak := math.Max(a.peak, b.peak)
	u, w := a.mass*math.Exp(a.peak-peak), b.mass*math.Exp(b.peak-peak)
	mass, den := u+w, u+w
	if outer {
		den = u
	}
	p, t := a.pick, 1-r.unit()
	if w >= den || t*den < w {
		p = b.pick
	}
	var rho, ra, rb vec8
	for i := range rho {
		rho[i] = l.rho[i] + h.rho[i]
		ra[i] = l.rho[i] + h.lo.p[i]
		rb[i] = l.hi.p[i] + h.rho[i]
	}
	ok := forward(l.lo, h.hi, rho, v) && forward(l.lo, h.lo, ra, v) && forward(l.hi, h.hi, rb, v)
	return tree{l.lo, h.hi, p, rho, peak, mass, a.alpha + b.alpha, a.steps + b.steps, ok}
}
func edge(t tree, back bool) phase {
	if back {
		return t.lo
	}
	return t.hi
}
func build(x phase, o *orbit, eps float64, depth int, r *rng, back bool) tree {
	if depth == 0 {
		return leaf(x, o, eps)
	}
	a := build(x, o, eps, depth-1, r, back)
	if !a.valid {
		return a
	}
	b := build(edge(a, back), o, eps, depth-1, r, back)
	if !b.valid {
		return reject(a, b)
	}
	return merge(a, b, o.v, r, back, false)
}
func transition(x phase, o *orbit, eps float64, r *rng) tree {
	for i := range x.p {
		x.p[i] = r.normal() / math.Sqrt(o.v[i])
	}
	o.lp = x.lp
	o.k = 0.5 * dot(x.p, x.p, o.v)
	a := tree{x, x, x, x.p, 0, 1, 0, 0, true}
	for j := 0; j < 8 && a.valid; j++ {
		back, e := 1-r.unit() < 0.5, eps
		if back {
			e = -e
		}
		b := build(edge(a, back), o, e, j, r, back)
		if b.valid {
			a = merge(a, b, o.v, r, back, true)
		} else {
			a = reject(a, b)
		}
	}
	return a
}
func chain(f []float64, id int, c *chainResult) {
	r := rng(mix(1234 + gamma*uint64(id+1)))
	var x phase
	var mean, m2 vec8
	o := orbit{f: f}
	for i := range x.q {
		x.q[i] = [4]float64{-0.6, -0.2, 0.2, 0.6}[id]
		o.v[i] = 1
	}
	x.lp = evaluate(f, x.q[:], x.g[:])
	eps := 0.08
	avg := math.Log(eps)
	center, err := avg+2.302585092994046, 0.0
	lo, hi, count, da := 75, 100, 0, 0
	for j := 0; j < 1500; j++ {
		tr := transition(x, &o, eps, &r)
		x = tr.pick
		if j >= 500 {
			copy(c.q[8*(j-500):], x.q[:])
			continue
		}
		da++
		i := float64(da)
		eta := 1 / (i + 10)
		err = (1-eta)*err + eta*(0.8-tr.alpha/float64(tr.steps))
		z, w := clamp(center-(math.Sqrt(i)/0.05)*err, -20, 8), 1/math.Sqrt(i*math.Sqrt(i))
		avg = w*z + (1-w)*avg
		if j+1 == 500 {
			eps = math.Exp(avg)
		} else {
			eps = math.Exp(z)
		}
		if j >= lo && j < hi {
			count++
			k := float64(count)
			for i, q := range x.q {
				d := q - mean[i]
				mean[i] += d / k
				m2[i] += d * (q - mean[i])
			}
			if j+1 == hi {
				for i := range o.v {
					t := (k/(k+5))*(m2[i]/(k-1)) + 0.005/(k+5)
					if fin(t) && t > 0 {
						o.v[i] = clamp(t, 1e-8, 1e8)
					}
					mean[i], m2[i] = 0, 0
				}
				eps = math.Exp(avg)
				avg = clamp(math.Log(eps), -20, 8)
				center = avg + 2.302585092994046
				err = 0
				count, da = 0, 0
				span := 2 * (hi - lo)
				lo = hi
				if lo+3*span >= 450 {
					hi = 450
				} else {
					hi = lo + span
				}
			}
		}
	}
	c.v, c.eps = o.v, eps
}
func nuts(logistic, parallel bool) (uint32, uint32) {
	f := design(8, logistic)
	var rows [4]chainResult
	var wg sync.WaitGroup
	for i := range rows {
		if parallel {
			wg.Add(1)
			go func(j int) { defer wg.Done(); chain(f, j, &rows[j]) }(i)
		} else {
			chain(f, i, &rows[i])
		}
	}
	wg.Wait()
	summary, full := base, base
	for i := range rows {
		c := &rows[i]
		full = quant(c.eps, hash(c.v[:], hash(c.q[:], full)))
	}
	for d := 0; d < 8; d++ {
		mean, sq := 0.0, 0.0
		for c := range rows {
			for i := d; i < 8000; i += 8 {
				x := rows[c].q[i]
				mean += x
				sq += x * x
			}
		}
		mean /= 4000
		sd := math.Sqrt(sq/4000 - mean*mean)
		summary = quant(math.Floor(4*sd+0.5), quant(math.Floor(4*mean+0.5), summary))
	}
	return summary, full
}
func rb(i int) int { return dim + i*(i+1)/2 }
func advi() uint32 {
	r := rng(671)
	f := design(dim, true)
	var x, m1, m2 [params]float64
	var sd, noise, q, g [dim]float64
	var hist [600]float64
	var cov [dim * dim]float64
	for i := range sd {
		x[rb(i)+i] = math.Log(0.8)
	}
	b1, b2 := 1.0, 1.0
	for iter := range hist {
		var grad [params]float64
		elbo := 0.0
		for i := range sd {
			sd[i] = math.Exp(x[rb(i)+i])
		}
		for sample := 0; sample < 8; sample++ {
			sign := -1.0
			if sample%2 == 0 {
				sign = 1
				for i := range noise {
					noise[i] = r.normal()
				}
			}
			for i := range q {
				z := sd[i] * noise[i]
				for j := 0; j < i; j++ {
					z += x[rb(i)+j] * noise[j]
				}
				q[i] = x[i] + sign*z
			}
			elbo += 0.125 * evaluate(f, q[:], g[:])
			for i, v := range g {
				a := 0.125 * v
				z := sign * a
				grad[i] += a
				grad[rb(i)+i] += (z * noise[i]) * sd[i]
				for j := 0; j < i; j++ {
					grad[rb(i)+j] += z * noise[j]
				}
			}
		}
		elbo += 1.4189385332046727 * dim
		for i := range sd {
			j := rb(i) + i
			grad[j]++
			elbo += x[j]
		}
		hist[iter] = elbo
		b1 *= 0.9
		b2 *= 0.999
		row := 0
		for i, g := range grad {
			m1[i] = 0.9*m1[i] + 0.1*g
			m2[i] = 0.999*m2[i] + ((1.0-0.999)*g)*g
			x[i] += 0.01 * ((m1[i] / (1 - b1)) / (math.Sqrt(m2[i]/(1-b2)) + 1e-8))
			if row < dim && i == rb(row)+row {
				x[i] = clamp(x[i], -30, 30)
				row++
			}
		}
	}
	for i := range sd {
		sd[i] = math.Exp(x[rb(i)+i])
	}
	for i := range sd {
		for j := range sd {
			t := 0.0
			for k := 0; k <= i && k <= j; k++ {
				a, b := x[rb(i)+k], x[rb(j)+k]
				if k == i {
					a = sd[i]
				}
				if k == j {
					b = sd[j]
				}
				t += a * b
			}
			cov[i*dim+j] = t
		}
	}
	for i := range sd {
		sd[i] = math.Sqrt(cov[i*dim+i])
	}
	return hash(hist[:], hash(cov[:], hash(sd[:], hash(x[:dim], base))))
}

type particle struct {
	q         [4]float64
	prior, ll float64
}

func quad(x float64) float64 { return (-0.5 * x) * x }
func densities(p *particle) {
	x := p.q[0]
	y := quad(x * 0.25)
	a, b := quad(x+4), quad(x-4)
	p.prior = ((y + quad(p.q[1])) + quad(p.q[2])) + quad(p.q[3])
	p.ll = (math.Max(a, b) - 0.5568528194400547) + math.Log(1+math.Exp(math.Min(a, b)-math.Max(a, b))) - y
}

type weights struct{ beta, sum, ess float64 }

func moments(x []particle, beta, prev, peak float64) weights {
	s, ss := 0.0, 0.0
	for _, p := range x {
		w := math.Exp((beta - prev) * (p.ll - peak))
		s += w
		ss += w * w
	}
	return weights{beta, s, s * s / ss}
}
func smc() uint32 {
	x, y := make([]particle, particles), make([]particle, particles)
	r := rng(229)
	for i := range x {
		for j := range x[i].q {
			a := 1.0
			if j == 0 {
				a = 4
			}
			x[i].q[j] = a * r.normal()
		}
		densities(&x[i])
	}
	r = 224
	path, hist := [17]float64{}, [16]float64{}
	beta, z, i := 0.0, 0.0, 0
	for ; i < 16 && beta < 1; i++ {
		peak := math.Inf(-1)
		for _, p := range x {
			peak = math.Max(peak, p.ll)
		}
		w := moments(x, 1, beta, peak)
		if w.ess < 0.8*particles {
			w = weights{beta, particles, particles}
			hi := 1.0
			for j := 0; j < 40; j++ {
				mid := 0.5 * (w.beta + hi)
				if mid == w.beta || mid == hi {
					break
				}
				q := moments(x, mid, beta, peak)
				if q.ess >= 0.8*particles {
					w = q
				} else {
					hi = mid
				}
			}
		}
		delta, spacing := w.beta-beta, w.sum/particles
		if !(delta > 0) {
			panic("no positive temperature increment")
		}
		z += delta*peak + math.Log(spacing)
		beta = w.beta
		path[i+1], hist[i] = beta, w.ess
		u, cdf, k := r.unit(), math.Exp(delta*(x[0].ll-peak)), 0
		for j := range y {
			for k+1 < particles && cdf < w.sum && (float64(j)+u)*spacing >= cdf {
				k++
				cdf += math.Exp(delta * (x[k].ll - peak))
			}
			y[j] = x[k]
		}
		for j := range y {
			for k := 0; k < 3; k++ {
				p := y[j]
				for d := range p.q {
					p.q[d] += 1.35 * r.normal()
				}
				densities(&p)
				if (p.prior-y[j].prior)+beta*(p.ll-y[j].ll) > math.Log(1-r.unit()) {
					y[j] = p
				}
			}
		}
		x, y = y, x
	}
	if beta != 1 {
		panic("temperature did not reach 1")
	}
	h := base
	for _, p := range x {
		h = hash(p.q[:], h)
	}
	return hash(hist[:i], hash(path[:i+1], quant(z, h)))
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var c, f uint32
	t := time.Now()
	switch os.Args[1] {
	case "gauss1":
		c, f = nuts(false, false)
	case "gauss4":
		c, f = nuts(false, true)
	case "logit1":
		c, f = nuts(true, false)
	case "logit4":
		c, f = nuts(true, true)
	case "advi":
		c = advi()
		f = c
	case "smc":
		c = smc()
		f = c
	default:
		os.Exit(2)
	}
	fmt.Printf("CHECK %d %d NS %d\n", c, f, time.Since(t).Nanoseconds())
}
