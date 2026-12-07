// Go reference arm with native slices and no cgo.
package main

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"time"
)

const n, k, l = 100000, 10, 14

type matrix struct {
	rows, cols int
	val        []float64
}

func mat(a, b int) matrix                { return matrix{a, b, make([]float64, a*b)} }
func (a matrix) at(i, j int) float64     { return a.val[i*a.cols+j] }
func (a matrix) set(i, j int, x float64) { a.val[i*a.cols+j] = x }
func (a matrix) trans() matrix {
	b := mat(a.cols, a.rows)
	for i := 0; i < a.rows; i++ {
		for j := 0; j < a.cols; j++ {
			b.set(j, i, a.at(i, j))
		}
	}
	return b
}
func (a matrix) mul(b matrix) matrix {
	if a.cols != b.rows {
		panic("dimension mismatch")
	}
	c := mat(a.rows, b.cols)
	for i := 0; i < a.rows; i++ {
		cv := c.val[i*b.cols : (i+1)*b.cols]
		for h := 0; h < a.cols; h++ {
			x := a.at(i, h)
			bv := b.val[h*b.cols : (h+1)*b.cols]
			for j, y := range bv {
				cv[j] += x * y
			}
		}
	}
	return c
}

// Direct A^T B avoids materializing the tall transpose at each call.
func (a matrix) tmul(b matrix) matrix {
	if a.rows != b.rows {
		panic("dimension mismatch")
	}
	c := mat(a.cols, b.cols)
	for i := 0; i < a.rows; i++ {
		bv := b.val[i*b.cols : (i+1)*b.cols]
		for h, x := range a.val[i*a.cols : (i+1)*a.cols] {
			cv := c.val[h*b.cols : (h+1)*b.cols]
			for j, y := range bv {
				cv[j] += x * y
			}
		}
	}
	return c
}

// Accumulate each upper-triangular dot product once and mirror it.
func (a matrix) crossSym() matrix {
	v := mat(a.cols, a.cols)
	for i := 0; i < a.rows; i++ {
		row := a.val[i*a.cols : (i+1)*a.cols]
		for h, x := range row {
			u := v.val[h*(a.cols+1) : (h+1)*a.cols]
			for j, y := range row[h:] {
				u[j] += x * y
			}
		}
	}
	for h := 0; h < a.cols; h++ {
		for j := h + 1; j < a.cols; j++ {
			v.set(j, h, v.at(h, j))
		}
	}
	return v
}
func (a matrix) sub(b matrix) matrix {
	c := mat(a.rows, a.cols)
	for i, v := range a.val {
		c.val[i] = v - b.val[i]
	}
	return c
}
func (a matrix) gram(w matrix) matrix {
	s := mat(a.rows, a.cols)
	for i := 0; i < a.rows; i++ {
		for j := 0; j < a.cols; j++ {
			s.set(i, j, a.at(i, j)*w.val[i])
		}
	}
	return s.crossSym()
}
func dot(x, y []float64) float64 {
	s := 0.
	for i, v := range x {
		s += v * y[i]
	}
	return s
}
func reflect(v, x []float64, tau float64) {
	a := tau * dot(v, x)
	for i, w := range v {
		x[i] -= a * w
	}
}
func qr(a matrix) (matrix, matrix) {
	n, k := a.rows, a.cols
	w, r, qt := a.trans(), mat(k, k), mat(k, n)
	tau := make([]float64, k)
	col := func(a matrix, j, i int) []float64 { return a.val[j*n+i : (j+1)*n] }
	for j := 0; j < k; j++ {
		v := col(w, j, j)
		norm, head := math.Sqrt(dot(v, v)), v[0]
		if !(norm > 0) {
			panic("singular QR")
		}
		d := -norm
		if head < 0 {
			d = norm
		}
		tau[j] = 1 - head/d
		for i := 1; i < len(v); i++ {
			v[i] /= head - d
		}
		v[0] = 1
		r.set(j, j, d)
		for c := j + 1; c < k; c++ {
			x := col(w, c, j)
			reflect(v, x, tau[j])
			r.set(j, c, x[0])
		}
	}
	for j := 0; j < k; j++ {
		qt.set(j, j, 1)
		for c := j; c >= 0; c-- {
			reflect(col(w, c, c), col(qt, j, c), tau[c])
		}
	}
	return qt.trans(), r
}
func chol(a matrix) matrix {
	c := mat(a.rows, a.cols)
	for i := 0; i < a.rows; i++ {
		for j := 0; j <= i; j++ {
			v := a.at(i, j) - dot(c.val[i*a.cols:i*a.cols+j], c.val[j*a.cols:j*a.cols+j])
			if i == j {
				if !(v > 0) {
					panic("non-SPD matrix")
				}
				c.set(i, j, math.Sqrt(v))
			} else {
				c.set(i, j, v/c.at(j, j))
			}
		}
	}
	return c
}
func solve(a, b matrix, upper bool) matrix {
	x := mat(b.rows, b.cols)
	for row := 0; row < a.rows; row++ {
		i := row
		if upper {
			i = a.rows - 1 - row
		}
		lo, hi := 0, i
		if upper {
			lo, hi = i+1, a.rows
		}
		for j := 0; j < b.cols; j++ {
			v := b.at(i, j)
			for h := lo; h < hi; h++ {
				v -= a.at(i, h) * x.at(h, j)
			}
			x.set(i, j, v/a.at(i, i))
		}
	}
	return x
}
func inverse(a matrix, upper bool) matrix {
	i := mat(a.rows, a.rows)
	for j := 0; j < a.rows; j++ {
		i.set(j, j, 1)
	}
	return solve(a, i, upper)
}
func fit(x, y, basis matrix) (matrix, matrix) {
	q, r := qr(x)
	ri := inverse(r, true)
	a := q.mul(ri.trans())
	if basis.rows != 0 {
		a = basis.mul(a)
	}
	return ri.mul(q.tmul(y)), a
}

type data struct{ x, y, z, t, m0, m1 matrix }

func draw(i, j int) float64 {
	k := uint64(i*32 + j + 1)
	a := ((k ^ (k >> 16)) * 83492791) & 0x7fffffff
	b := ((a ^ (a >> 13)) * 742193) & 0x7fffffff
	return float64(b^(b>>16))/1073741824 - 1
}
func fixture(job string) data {
	d := data{mat(n, k), mat(n, 1), matrix{}, mat(n, 1), mat(n, 1), mat(n, 1)}
	if job == "iv" {
		d.z = mat(n, l)
	}
	for i := 0; i < n; i++ {
		u := draw(i, 15)
		for j := 0; j < k; j++ {
			v := draw(i, j)
			if job != "panel" && j == 0 {
				v = 1
			} else if job == "iv" {
				v += .2*draw(i, j+4) + .35*u
			}
			d.x.set(i, j, v)
		}
		switch job {
		case "panel":
			a, b := float64(i/200), float64(i%200)
			d.y.val[i] = (1+.0001*a)*d.x.at(i, 0) - .4*d.x.at(i, 1) + .005*a + .005*b + .5*draw(i, 14)
		case "iv":
			d.z.set(i, 0, 1)
			for j := 1; j < l; j++ {
				d.z.set(i, j, draw(i, j))
			}
			d.y.val[i] = 1.5*d.x.at(i, 1) - .75*d.x.at(i, 2) + .25*d.x.at(i, 9) + u*(1+.1*draw(i, 1)) + .4*draw(i, 16)
		default:
			d.m0.val[i] = .3 + .8*d.x.at(i, 1)
			d.m1.val[i] = d.m0.val[i] + (1.3 + .3*d.x.at(i, 3))
			y := d.m0.val[i]
			if draw(i, 16) < .4*d.x.at(i, 1)-.2*d.x.at(i, 2) {
				d.t.val[i] = 1
				y = d.m1.val[i]
			}
			d.y.val[i] = y + .4*u
		}
	}
	return d
}
func mix(h int64, x, s float64) int64 {
	if math.IsNaN(x) || math.IsInf(x, 0) {
		panic("nonfinite checksum input")
	}
	return (h*65599 + int64(math.Round(x*s))) & 0x7fffffff
}
func hash(h int64, a matrix, s float64) int64 {
	for _, v := range a.val {
		h = mix(h, v, s)
	}
	return h
}
func group(i int, side bool) int {
	if side {
		return i % 200
	}
	return i / 200
}
func project(a []float64, side bool) float64 {
	g := 500
	if side {
		g = 200
	}
	sum, count := make([]float64, g), make([]int, g)
	for i, v := range a {
		j := group(i, side)
		sum[j] += v
		count[j]++
	}
	peak := 0.
	for j := range sum {
		sum[j] /= float64(count[j])
		peak = math.Max(peak, math.Abs(sum[j]))
	}
	for i := range a {
		a[i] -= sum[group(i, side)]
	}
	return peak
}
func within(a matrix) matrix {
	x := mat(a.rows, a.cols)
	for j := 0; j < a.cols; j++ {
		v := make([]float64, n)
		peak := 0.
		for i := range v {
			v[i] = a.at(i, j)
			peak = math.Max(peak, math.Abs(v[i]))
		}
		for step := 0; math.Max(project(v, false), project(v, true)) > 2e-15*peak; step++ {
			if step == 499 {
				panic("within did not converge")
			}
		}
		for i, s := range v {
			x.set(i, j, s)
		}
	}
	return x
}
func panel(d data) int64 {
	x, y := within(d.x), within(d.y)
	b, a := fit(x, y, matrix{})
	u, s := y.sub(x.mul(b)), mat(500, k)
	for i := 0; i < n; i++ {
		for j := 0; j < k; j++ {
			s.val[(i/200)*k+j] += a.at(i, j) * u.val[i]
		}
	}
	v := s.crossSym()
	scale := (500. / 499.) * ((n - 1.) / (n - k - 699.))
	for j := range v.val {
		v.val[j] *= scale
	}
	return hash(hash(19, b, 1e7), v, 1e9)
}
func iv(d data) int64 {
	q, _ := qr(d.z)
	dx, dy := q.tmul(d.x), q.tmul(d.y)
	mx := d.x.sub(q.mul(dx))
	b, a := fit(dx, dy, q)
	u := d.y.sub(d.x.mul(b))
	w := inverse(chol(q.gram(u)), false)
	g, c := fit(w.mul(dx), w.mul(dy), q.mul(w.trans()))
	v := d.y.sub(d.x.mul(g))
	j, qa := w.mul(q.tmul(v)), q.tmul(u)
	h := hash(hash(hash(hash(19, b, 1e7), a.gram(u), 1e9), g, 1e7), c.gram(v), 1e9)
	h = mix(mix(h, dot(j.val, j.val), 1e7), n*dot(qa.val, qa.val)/dot(u.val, u.val), 1e7)
	for j := 1; j < k; j++ {
		ex, rss := 0., 0.
		for i := 1; i < l; i++ {
			v := dx.at(i, j)
			ex += v * v
		}
		for i := 0; i < n; i++ {
			v := mx.at(i, j)
			rss += v * v
		}
		h = mix(h, ex/rss*((n-l)/float64(l-1)), 1e5)
	}
	return h
}

type state struct {
	p, g, w matrix
	loss    float64
}

func evaluate(d data, b matrix) state {
	z := d.x.mul(b)
	s := state{mat(n, 1), mat(n, 1), mat(n, 1), .25 * dot(b.val, b.val)}
	for i, a := range z.val {
		ex := math.Exp(-math.Abs(a))
		den := 1 + ex
		lo, hi := ex, 1.
		if a < 0 {
			lo, hi = 1, ex
		}
		s.p.val[i] = hi / den
		s.w.val[i] = math.Sqrt(ex) / den
		v := a
		s.g.val[i] = -hi / den
		if d.t.val[i] != 0 {
			v = -a
			s.g.val[i] = lo / den
		}
		s.loss += math.Max(0, v) + math.Log1p(ex)
	}
	return s
}
func logit(d data) (matrix, matrix) {
	b := mat(k, 1)
	s := evaluate(d, b)
	for i := 0; i <= 50; i++ {
		g, h := d.x.tmul(s.g), d.x.gram(s.w)
		for j := 0; j < k; j++ {
			g.val[j] -= .5 * b.val[j]
			h.val[j*(k+1)] += .5
		}
		c := chol(h)
		step := solve(c.trans(), solve(c, g, false), true)
		delta, peak := 0., 0.
		for j := range step.val {
			delta = math.Max(delta, math.Abs(step.val[j]))
			peak = math.Max(peak, math.Abs(b.val[j]))
		}
		if dot(step.val, g.val) <= 1e-14*n && delta <= 1e-7*(1+peak) {
			return b, s.p
		}
		a, ls := 1., 0
		for ; ls < 40; ls++ {
			x := mat(k, 1)
			for j := 0; j < k; j++ {
				x.val[j] = b.val[j] + a*step.val[j]
			}
			next := evaluate(d, x)
			if next.loss <= s.loss+8e-16*s.loss {
				b, s = x, next
				break
			}
			a *= .5
		}
		if ls == 40 {
			panic("line search failed")
		}
	}
	panic("IRLS did not converge")
}
func aipw(d data) int64 {
	b, p := logit(d)
	mean, ss := 0., 0.
	for i, pr := range p.val {
		pi := math.Max(.01, math.Min(.99, pr))
		v := d.m1.val[i] - d.m0.val[i]
		if d.t.val[i] != 0 {
			v += (d.y.val[i] - d.m1.val[i]) / pi
		} else {
			v += (d.m0.val[i] - d.y.val[i]) / (1 - pi)
		}
		delta := v - mean
		mean += delta / float64(i+1)
		ss += delta * (v - mean)
	}
	return mix(mix(hash(19, b, 1e7), mean, 1e7), math.Sqrt(ss/(n-1)/n), 1e9)
}
func main() {
	if len(os.Args) != 4 {
		panic("expected workload, repetitions, warmups")
	}
	job := os.Args[1]
	reps, e1 := strconv.Atoi(os.Args[2])
	warm, e2 := strconv.Atoi(os.Args[3])
	run := map[string]func(data) int64{"panel": panel, "iv": iv, "aipw": aipw}[job]
	if run == nil || e1 != nil || e2 != nil || reps < 1 || warm < 0 {
		panic("invalid arguments")
	}
	d := fixture(job)
	for i := 0; i < warm; i++ {
		run(d)
	}
	start := time.Now()
	var ck int64
	for i := 0; i < reps; i++ {
		ck = run(d)
	}
	fmt.Printf("WORKLOAD %s MS %.9f CHECKSUM %d\n", job, float64(time.Since(start).Nanoseconds())/1e6/float64(reps), ck)
}
