// Standalone Go implementation of the shared multigrid workloads.
package main

import (
	"fmt"
	"math"
	"os"
	"sort"
	"time"
)

func dot(a, b []float64) (s float64) {
	for i, v := range a {
		s += v * b[i]
	}
	return
}
func signal(n int) []float64 {
	x := make([]float64, n)
	for i := range x {
		x[i] = float64((i*173+(i%191)*33)%71-32) * 0.0625
	}
	return x
}
func checksum(x []float64) uint32 {
	h := uint32(2166136261)
	for _, v := range x {
		q := uint32(int32(v*1e6 + math.Copysign(0.5, v)))
		for b := 0; b < 4; b++ {
			h = (h ^ (q & 255)) * 16777619
			q >>= 8
		}
	}
	return h
}

type Grid struct {
	n, z, m int
	w, d    float64
}

func grid(n, z int) Grid {
	w := float64((n - 1) * (n - 1))
	d := 4 * w
	if z != 1 {
		d = 6 * w
	}
	return Grid{n, z, n * n * z, w, d}
}
func (g Grid) edge(x, y, z int) bool {
	return x == 0 || y == 0 || x == g.n-1 || y == g.n-1 || (g.z > 1 && (z == 0 || z == g.z-1))
}
func (g Grid) neighbors(x []float64, i int) float64 {
	n, xy, w := g.n, g.n*g.n, g.w
	a, b, c := w*x[i-1]+w*x[i+1], w*x[i-n]+w*x[i+n], 0.0
	if g.z != 1 {
		c = w*x[i-xy] + w*x[i+xy]
	}
	return (a + b) + c
}
func (g Grid) field(x, b []float64) []float64 {
	r, n := make([]float64, g.m), g.n
	for i, v := range x {
		if !g.edge(i%n, (i/n)%n, i/(n*n)) {
			v = g.d*v - g.neighbors(x, i)
		}
		if b != nil {
			v = b[i] - v
		}
		r[i] = v
	}
	return r
}
func (g Grid) smooth(b, x []float64, first int) {
	n := g.n
	for pass := 0; pass < 4; pass++ {
		for i := range x {
			a, y, z := i%n, (i/n)%n, i/(n*n)
			if !g.edge(a, y, z) && ((a+y+z)&1) == (first^(pass&1)) {
				x[i] = (b[i] + g.neighbors(x, i)) / g.d
			}
		}
	}
}
func restrict(g, c Grid, r []float64) []float64 {
	b, n, nc := make([]float64, c.m), g.n, c.n
	scale := 0.25
	if g.z != 1 {
		scale = 0.125
	}
	for i, ri := range r {
		x, y, z := i%n, (i/n)%n, i/(n*n)
		wx, wy, wz := float64(x&1)*0.5, float64(y&1)*0.5, float64(z&1)*0.5
		v := ri * scale
		for dz := 0; dz < 2; dz++ {
			for dy := 0; dy < 2; dy++ {
				for dx := 0; dx < 2; dx++ {
					u, q, k := x/2+dx, y/2+dy, z/2+dz
					w := ((v * ([2]float64{1 - wz, wz})[dz]) * ([2]float64{1 - wy, wy})[dy]) * ([2]float64{1 - wx, wx})[dx]
					if w != 0 && !c.edge(u, q, k) {
						b[u+nc*(q+nc*k)] += w
					}
				}
			}
		}
	}
	return b
}
func prolong(g, c Grid, x, e []float64) {
	n, nc := g.n, c.n
	for i := range x {
		a, y, z := i%n, (i/n)%n, i/(n*n)
		j := a/2 + nc*(y/2+nc*(z/2))
		xs, ys, zs := a&1, (y&1)*nc, (z&1)*nc*nc
		wx, wy, wz := float64(a&1)*0.5, float64(y&1)*0.5, float64(z&1)*0.5
		lo := (1-wy)*((1-wx)*e[j]+wx*e[j+xs]) + wy*((1-wx)*e[j+ys]+wx*e[j+ys+xs])
		hi := (1-wy)*((1-wx)*e[j+zs]+wx*e[j+zs+xs]) + wy*((1-wx)*e[j+zs+ys]+wx*e[j+zs+ys+xs])
		x[i] += (1-wz)*lo + wz*hi
	}
}
func vcycle(g Grid, b, x []float64) {
	if g.n == 3 {
		i := g.m / 2
		x[i] = b[i] / g.d
		return
	}
	z := 1
	if g.z != 1 {
		z = 1 + g.z/2
	}
	c := grid(1+g.n/2, z)
	g.smooth(b, x, 0)
	bc, e := restrict(g, c, g.field(x, b)), make([]float64, c.m)
	vcycle(c, bc, e)
	prolong(g, c, x, e)
	g.smooth(b, x, 1)
}
func gmg(g Grid, b []float64) ([]float64, int) {
	lift, x, z := make([]float64, g.m), make([]float64, g.m), make([]float64, g.m)
	n := g.n
	for i := range lift {
		if g.edge(i%n, (i/n)%n, i/(n*n)) {
			lift[i] = b[i]
		}
	}
	rhs := g.field(lift, b)
	den := math.Sqrt(dot(rhs, rhs))
	for k := 0; k <= 60; k++ {
		for i := range z {
			z[i] = lift[i] + x[i]
		}
		r := g.field(z, b)
		if math.Sqrt(dot(r, r))/den <= 1e-10 {
			return z, k
		}
		if k < 60 {
			vcycle(g, rhs, x)
		}
	}
	panic("geometric convergence")
}

type Mat struct {
	n, m int
	p, j []int
	v    []float64
}

func mat(n, m, cap int) Mat {
	return Mat{n, m, make([]int, n+1), make([]int, 0, cap), make([]float64, 0, cap)}
}
func (a *Mat) add(j int, v float64) { a.j = append(a.j, j); a.v = append(a.v, v) }
func jump(n int) Mat {
	a := mat(n*n, n*n, 5*n*n-4*n)
	cross := 1.0 / (0.5 + 0.5/10000.0)
	for i := 0; i < a.n; i++ {
		x, y := i%n, i/n
		m := 1.0
		if x >= n/2 {
			m = 10000
		}
		g, h := m, m
		if x == n/2 {
			g = cross
		}
		if x+1 == n/2 {
			h = cross
		}
		a.p[i] = len(a.j)
		if y > 0 {
			a.add(i-n, -m)
		}
		if x > 0 {
			a.add(i-1, -g)
		}
		a.add(i, (g+h)+(m+m))
		if x+1 < n {
			a.add(i+1, -h)
		}
		if y+1 < n {
			a.add(i+n, -m)
		}
	}
	a.p[a.n] = len(a.j)
	return a
}
func transpose(a Mat) Mat {
	t := Mat{a.m, a.n, make([]int, a.m+1), make([]int, len(a.j)), make([]float64, len(a.j))}
	for _, j := range a.j {
		t.p[j+1]++
	}
	for i := 0; i < a.m; i++ {
		t.p[i+1] += t.p[i]
	}
	at := append([]int(nil), t.p[:a.m]...)
	for i := 0; i < a.n; i++ {
		for k := a.p[i]; k < a.p[i+1]; k++ {
			j := a.j[k]
			q := at[j]
			at[j]++
			t.j[q] = i
			t.v[q] = a.v[k]
		}
	}
	return t
}
func product(a, b Mat) Mat {
	mark, ids, sum := make([]int, b.m), make([]int, b.m), make([]float64, b.m)
	cap := 0
	for i := 0; i < a.n; i++ {
		for k := a.p[i]; k < a.p[i+1]; k++ {
			for q := b.p[a.j[k]]; q < b.p[a.j[k]+1]; q++ {
				j := b.j[q]
				if mark[j] != i+1 {
					mark[j] = i + 1
					cap++
				}
			}
		}
	}
	c := mat(a.n, b.m, cap)
	clear(mark)
	for i := 0; i < a.n; i++ {
		c.p[i] = len(c.j)
		cnt := 0
		for k := a.p[i]; k < a.p[i+1]; k++ {
			for q := b.p[a.j[k]]; q < b.p[a.j[k]+1]; q++ {
				j, v := b.j[q], a.v[k]*b.v[q]
				if mark[j] == i+1 {
					sum[j] += v
				} else {
					mark[j] = i + 1
					sum[j] = v
					ids[cnt] = j
					cnt++
				}
			}
		}
		sort.Ints(ids[:cnt])
		for _, j := range ids[:cnt] {
			if sum[j] != 0 {
				c.add(j, sum[j])
			}
		}
	}
	c.p[c.n] = len(c.j)
	return c
}
func symmetrize(a Mat) Mat {
	t, u := transpose(a), mat(a.n, a.m, 2*len(a.j))
	for i := 0; i < a.n; i++ {
		u.p[i] = len(u.j)
		k, q := a.p[i], t.p[i]
		for k < a.p[i+1] || q < t.p[i+1] {
			j, h := a.n, a.n
			if k < a.p[i+1] {
				j = a.j[k]
			}
			if q < t.p[i+1] {
				h = t.j[q]
			}
			var v float64
			if j < h {
				v = 0.5 * a.v[k]
				k++
			} else if h < j {
				j = h
				v = 0.5 * t.v[q]
				q++
			} else {
				v = 0.5*a.v[k] + 0.5*t.v[q]
				k++
				q++
			}
			if v != 0 {
				u.add(j, v)
			}
		}
	}
	u.p[u.n] = len(u.j)
	return u
}
func strong(v, cut float64) bool {
	if cut > 0 {
		return v <= -cut
	}
	return cut < 0 && v >= -cut
}
func strengths(a Mat, cut []float64) Mat {
	s := mat(a.n, a.n, len(a.j))
	for i := 0; i < a.n; i++ {
		neg, pos := 0.0, 0.0
		s.p[i] = len(s.j)
		for k := a.p[i]; k < a.p[i+1]; k++ {
			if a.j[k] != i {
				neg = max(neg, -a.v[k])
				pos = max(pos, a.v[k])
			}
		}
		cut[i] = 0.25 * neg
		if neg == 0 {
			cut[i] = -0.25 * pos
		}
		for k := a.p[i]; k < a.p[i+1]; k++ {
			if a.j[k] != i && strong(a.v[k], cut[i]) {
				s.add(a.j[k], 1)
			}
		}
	}
	s.p[s.n] = len(s.j)
	return s
}
func common(s Mat, c []int, i, j int) bool {
	k, q := s.p[i], s.p[j]
	for k < s.p[i+1] && q < s.p[j+1] {
		a, b := s.j[k], s.j[q]
		if a < b {
			k++
		} else if b < a {
			q++
		} else {
			if c[a] > 0 {
				return true
			}
			k++
			q++
		}
	}
	return false
}
func split(s Mat, c []int) int {
	n, st := s.n, transpose(s)
	head, next := make([]int, n), make([]int, n)
	high, nc := 0, 0
	for i := range head {
		head[i] = -1
	}
	for i := n - 1; i >= 0; i-- {
		d := st.p[i+1] - st.p[i]
		next[i] = head[d]
		head[d] = i
		high = max(high, d)
	}
	for d := high; d >= 0; d-- {
		for i := head[d]; i >= 0; i = next[i] {
			if c[i] == 0 {
				c[i] = 1
				for k := st.p[i]; k < st.p[i+1]; k++ {
					j := st.j[k]
					if c[j] == 0 {
						c[j] = -1
					}
				}
			}
		}
	}
	snap := append([]int(nil), c...)
	for i := 0; i < n; i++ {
		if c[i] < 0 {
			for k := s.p[i]; k < s.p[i+1]; k++ {
				j := s.j[k]
				if c[j] < 0 && !common(s, snap, i, j) {
					c[i] = 1
					break
				}
			}
		}
	}
	for i := range c {
		if c[i] > 0 {
			c[i] = nc
			nc++
		}
	}
	return nc
}
func interpolate(a Mat, d, cut []float64, c []int, nc int) Mat {
	p := mat(a.n, nc, len(a.j))
	for i := 0; i < a.n; i++ {
		p.p[i] = len(p.j)
		if c[i] >= 0 {
			p.add(c[i], 1)
			continue
		}
		neg, sel, pos := 0.0, 0.0, 0.0
		for k := a.p[i]; k < a.p[i+1]; k++ {
			if a.j[k] != i {
				v := a.v[k]
				if v < 0 {
					neg += v
					if c[a.j[k]] >= 0 && strong(v, cut[i]) {
						sel += v
					}
				} else {
					pos += v
				}
			}
		}
		scale := 1 / d[i]
		if cut[i] > 0 {
			scale = (neg / sel) / (d[i] + pos)
		}
		for k := a.p[i]; k < a.p[i+1]; k++ {
			if c[a.j[k]] >= 0 && strong(a.v[k], cut[i]) {
				p.add(c[a.j[k]], -a.v[k]*scale)
			}
		}
	}
	p.p[p.n] = len(p.j)
	return p
}
func (a Mat) lookup(i, j int) float64 {
	l, h := a.p[i], a.p[i+1]
	for l < h {
		m := (l + h) / 2
		if a.j[m] == j {
			return a.v[m]
		}
		if a.j[m] < j {
			l = m + 1
		} else {
			h = m
		}
	}
	return 0
}
func (a Mat) apply(x []float64) []float64 {
	y := make([]float64, a.n)
	for i := range y {
		var v float64
		for k := a.p[i]; k < a.p[i+1]; k++ {
			v += a.v[k] * x[a.j[k]]
		}
		y[i] = v
	}
	return y
}
func residual(a Mat, x, b []float64) []float64 {
	r := a.apply(x)
	for i := range r {
		r[i] = b[i] - r[i]
	}
	return r
}

type Level struct {
	a, p, pt Mat
	d, l     []float64
	coarse   *Level
}

func setup(a Mat) *Level {
	n := a.n
	h := &Level{a: a, d: make([]float64, n)}
	for i := range h.d {
		h.d[i] = a.lookup(i, i)
	}
	if n <= 32 {
		h.l = make([]float64, n*n)
		for i := 0; i < n; i++ {
			for j := 0; j <= i; j++ {
				s := a.lookup(i, j)
				for k := 0; k < j; k++ {
					s -= h.l[i*n+k] * h.l[j*n+k]
				}
				if i == j {
					h.l[i*n+j] = math.Sqrt(s)
				} else {
					h.l[i*n+j] = s / h.l[j*n+j]
				}
			}
		}
	} else {
		cut, c := make([]float64, n), make([]int, n)
		nc := split(strengths(a, cut), c)
		if 4*nc < 3*n {
			h.p = interpolate(a, h.d, cut, c, nc)
			h.pt = transpose(h.p)
			h.coarse = setup(symmetrize(product(h.pt, product(a, h.p))))
		}
	}
	return h
}
func cycle(h *Level, b []float64) []float64 {
	a, n, l := h.a, h.a.n, h.l
	x := make([]float64, n)
	if l != nil {
		y := make([]float64, n)
		for i := 0; i < n; i++ {
			s := b[i]
			for j := 0; j < i; j++ {
				s -= l[i*n+j] * y[j]
			}
			y[i] = s / l[i*n+i]
		}
		for i := n - 1; i >= 0; i-- {
			s := y[i]
			for j := i + 1; j < n; j++ {
				s -= l[j*n+i] * x[j]
			}
			x[i] = s / l[i*n+i]
		}
		return x
	}
	for pass := 0; pass < 4; pass++ {
		if pass == 2 && h.coarse != nil {
			y := h.p.apply(cycle(h.coarse, h.pt.apply(residual(a, x, b))))
			for i := range x {
				x[i] += y[i]
			}
		}
		for k := 0; k < n; k++ {
			i := k
			if pass >= 2 {
				i = n - 1 - k
			}
			s := b[i]
			for q := a.p[i]; q < a.p[i+1]; q++ {
				if a.j[q] != i {
					s -= a.v[q] * x[a.j[q]]
				}
			}
			x[i] = s / h.d[i]
		}
	}
	return x
}
func pcg(h *Level, b []float64) ([]float64, int) {
	a := h.a
	den := math.Sqrt(dot(b, b))
	x, r, solution := make([]float64, a.n), make([]float64, a.n), make([]float64, a.n)
	for i := range r {
		r[i] = b[i] / den
	}
	p := cycle(h, r)
	rho := dot(r, p)
	for k := 1; k <= 60; k++ {
		q := a.apply(p)
		alpha := rho / dot(p, q)
		for i := range x {
			x[i] += alpha * p[i]
			solution[i] = den * x[i]
		}
		rt := residual(a, solution, b)
		if math.Sqrt(dot(rt, rt))/den <= 1e-10 {
			return solution, k
		}
		for i := range r {
			r[i] -= alpha * q[i]
		}
		restart := math.Sqrt(dot(r, r)) <= 1e-10
		if restart {
			for i := range r {
				r[i] = rt[i] / den
			}
		}
		z := cycle(h, r)
		rho1 := dot(r, z)
		beta := rho1 / rho
		rho = rho1
		for i := range p {
			if restart {
				p[i] = z[i]
			} else {
				p[i] = z[i] + beta*p[i]
			}
		}
	}
	panic("algebraic convergence")
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var x []float64
	var step int
	var begin time.Time
	switch os.Args[1] {
	case "amg2":
		a := jump(128)
		b := a.apply(signal(a.n))
		begin = time.Now()
		x, step = pcg(setup(a), b)
	case "gmg2", "gmg3":
		g := grid(257, 1)
		if os.Args[1] == "gmg3" {
			g = grid(33, 33)
		}
		b := g.field(signal(g.m), nil)
		begin = time.Now()
		x, step = gmg(g, b)
	default:
		os.Exit(2)
	}
	elapsed := time.Since(begin).Nanoseconds()
	fmt.Printf("CHECK %d %d %d\n", step, checksum(x), elapsed)
}
