// Pure Go, one thread, with the same binary64 kernels and fixtures as the C arm.
package main

import (
	"fmt"
	"math"
	"os"
	"sort"
	"time"
)

type edge struct{ a, b, axis int }
type model struct {
	n, fix  int
	members []edge
}

var axes = [3][3]int{{0, 1, 2}, {1, 0, 2}, {2, 1, 0}}
var signs = [3][3]float64{{1, 1, 1}, {1, -1, 1}, {1, 1, -1}}
var bends = [2][4]int{{1, 5, 7, 11}, {2, 4, 8, 10}}
var ek = [16]float64{12, 6, -12, 6, 6, 4, -6, 2, -12, -6, 12, -6, 6, 2, -6, 4}
var mt = [16]float64{156, 22, 54, -13, 22, 4, 13, -3, 54, 13, 156, -22, -13, -3, -22, 4}
var mr = [16]float64{36, 3, -36, 3, 3, 4, -3, -1, -36, -3, 36, -3, 3, -1, -3, 4}
var qload = [12]float64{0, -1.0 / 128, 1.0 / 256, 0, -1.0 / 1536, -1.0 / 768, 0, -1.0 / 128, 1.0 / 256, 0, 1.0 / 1536, 1.0 / 768}

func fixture(build bool) model {
	if !build {
		m := model{126, 6, make([]edge, 0, 20)}
		for i := 0; i < 20; i++ {
			m.members = append(m.members, edge{i, i + 1, i % 3})
		}
		return m
	}
	m := model{384, 96, make([]edge, 0, 144)}
	for i := 0; i < 64; i++ {
		for j := 0; j < 3; j++ {
			if (i>>(2*j))&3 != 3 {
				m.members = append(m.members, edge{i, i + (1 << (2 * j)), j})
			}
		}
	}
	return m
}
func pair(v []float64, d int, a, b float64) {
	v[d*13], v[(d+6)*13], v[d*13+6], v[d*13+72] = a, a, b, b
}
func local(v []float64, mass bool) {
	if mass {
		pair(v, 0, 1.875/3, 1.875/6)
		pair(v, 3, 0.3125/3, 0.3125/6)
	} else {
		pair(v, 0, 12, -12)
		pair(v, 3, 0.525, -0.525)
	}
	for p := 0; p < 2; p++ {
		for i := 0; i < 4; i++ {
			for j := 0; j < 4; j++ {
				k := i*4 + j
				x := [2]float64{1.2, 0.8}[p] * ek[k]
				if mass {
					x = 1.875*mt[k]/420 + [2]float64{0.1875, 0.125}[p]*mr[k]/30
				}
				if p == 1 && (i^j)&1 != 0 {
					x = -x
				}
				v[12*bends[p][i]+bends[p][j]] = x
			}
		}
	}
}
func global(e edge, i int) int {
	node := e.a
	if i >= 6 {
		node = e.b
	}
	return 6*node + 3*((i%6)/3) + axes[e.axis][i%3]
}
func assemble(m model, mass bool, f []float64) []float64 {
	k := make([]float64, m.n*m.n)
	var z [144]float64
	for _, e := range m.members {
		local(z[:], mass)
		for i := 0; i < 12; i++ {
			r, s := global(e, i), signs[e.axis][i%3]
			if f != nil {
				f[r] += s * qload[i]
			}
			for j := 0; j < 12; j++ {
				k[r*m.n+global(e, j)] += s * signs[e.axis][j%3] * z[12*i+j]
			}
		}
	}
	return k
}
func sub(a []float64, m model) []float64 {
	n := m.n - m.fix
	b := make([]float64, n*n)
	for i := 0; i < n; i++ {
		p := (i+m.fix)*m.n + m.fix
		copy(b[i*n:(i+1)*n], a[p:p+n])
	}
	return b
}

// Independent accumulation lanes avoid a serialized dot-product dependency chain.
func dot4(a, b []float64) float64 {
	n := len(a)
	b = b[:n]
	var s0, s1, s2, s3 float64
	j := 0
	for ; j+3 < n; j += 4 {
		s0 = math.FMA(a[j], b[j], s0)
		s1 = math.FMA(a[j+1], b[j+1], s1)
		s2 = math.FMA(a[j+2], b[j+2], s2)
		s3 = math.FMA(a[j+3], b[j+3], s3)
	}
	s := (s0 + s1) + (s2 + s3)
	for ; j < n; j++ {
		s += a[j] * b[j]
	}
	return s
}
func transpose(a []float64, n int) []float64 {
	t := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			t[j*n+i] = a[i*n+j]
		}
	}
	return t
}
func chol(a []float64, n int) []float64 {
	l := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			x := a[i*n+j] - dot4(l[i*n:i*n+j], l[j*n:j*n+j])
			if i == j {
				if !(x > 1e-14*a[i*n+i]) {
					panic("non-SPD")
				}
				l[i*n+j] = math.Sqrt(x)
			} else {
				l[i*n+j] = x / l[j*n+j]
			}
		}
	}
	return l
}
func forward(l, b, x []float64, n int) {
	for i := 0; i < n; i++ {
		x[i] = (b[i] - dot4(l[i*n:i*n+i], x[:i])) / l[i*n+i]
	}
}
func backward(lt, x []float64, n int) {
	for i := n - 1; i >= 0; i-- {
		x[i] = (x[i] - dot4(lt[i*n+i+1:(i+1)*n], x[i+1:n])) / lt[i*n+i]
	}
}
func solve(l, lt, b, x []float64, n int) {
	forward(l, b, x, n)
	backward(lt, x, n)
}
func static(m model) []float64 {
	n, fix := m.n, m.fix
	f, out := make([]float64, n), make([]float64, 2496)
	for i := fix; i < n; i++ {
		f[i] = float64(i%11-5) / 128
	}
	k := assemble(m, false, f)
	l := chol(sub(k, m), n-fix)
	solve(l, transpose(l, n-fix), f[fix:], out[fix:n], n-fix)
	for i := 0; i < fix; i++ {
		out[n+i] = dot4(k[i*n:(i+1)*n], out[:n]) - f[i]
	}
	var z [144]float64
	var u [12]float64
	for k, e := range m.members {
		local(z[:], false)
		for i := 0; i < 12; i++ {
			u[i] = signs[e.axis][i%3] * out[global(e, i)]
		}
		for i := 0; i < 12; i++ {
			out[2*n+k*12+i] = dot4(z[12*i:12*(i+1)], u[:]) - qload[i]
		}
	}
	return out
}

// Stores L^-1 A as its transpose so both passes use contiguous rows.
func reduce(l, a []float64, n int) []float64 {
	x, z := make([]float64, n*n), make([]float64, n*n)
	for i := 0; i < n; i++ {
		forward(l, a[i*n:(i+1)*n], x[i*n:(i+1)*n], n)
	}
	xt := transpose(x, n)
	for i := 0; i < n; i++ {
		forward(l, xt[i*n:(i+1)*n], z[i*n:(i+1)*n], n)
	}
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			v := 0.5 * (z[i*n+j] + z[j*n+i])
			z[i*n+j], z[j*n+i] = v, v
		}
	}
	return z
}
func house(a, q, d, e []float64, n int) {
	w, p := make([]float64, n), make([]float64, n)
	for i := 0; i < n; i++ {
		q[i*n+i] = 1
	}
	for k := 0; k < n-2; k++ {
		h := k + 1
		for i := h; i < n; i++ {
			w[i] = a[i*n+k]
		}
		norm := math.Sqrt(dot4(w[h:], w[h:]))
		if norm == 0 {
			continue
		}
		e[k] = -math.Copysign(norm, w[h])
		w[h] -= e[k]
		wn := math.Sqrt(dot4(w[h:], w[h:]))
		for i := h; i < n; i++ {
			w[i] /= wn
		}
		for i := h; i < n; i++ {
			p[i] = dot4(a[i*n+h:(i+1)*n], w[h:])
		}
		wp := dot4(w[h:], p[h:])
		for i := h; i < n; i++ {
			p[i] -= wp * w[i]
		}
		for i := h; i < n; i++ {
			for j := h; j <= i; j++ {
				v := a[i*n+j] - 2*(w[i]*p[j]+p[i]*w[j])
				a[i*n+j], a[j*n+i] = v, v
			}
		}
		for i := 0; i < n; i++ {
			s := 2 * dot4(q[i*n+h:(i+1)*n], w[h:])
			for j := h; j < n; j++ {
				q[i*n+j] -= s * w[j]
			}
		}
	}
	e[n-2] = a[(n-1)*n+n-2]
	for i := 0; i < n; i++ {
		d[i] = a[i*n+i]
	}
}
func ql(q, d, e []float64, n int) {
	for l := 0; l < n; l++ {
		for it := 0; ; it++ {
			m := l
			for m+1 < n && math.Abs(e[m]) > 2.220446049250313e-16*(math.Abs(d[m])+math.Abs(d[m+1])) {
				m++
			}
			if m == l {
				break
			}
			if it == 80 {
				panic("QL failed to converge")
			}
			g := (d[l+1] - d[l]) / (2 * e[l])
			r := math.Sqrt(g*g + 1)
			g = d[m] - d[l] + e[l]/(g+math.Copysign(r, g))
			s, c, p, done := 1.0, 1.0, 0.0, false
			for i := m - 1; i >= l; i-- {
				f, b := s*e[i], c*e[i]
				r = math.Sqrt(f*f + g*g)
				e[i+1] = r
				if r == 0 {
					d[i+1] -= p
					e[m] = 0
					done = true
					break
				}
				s, c, g = f/r, g/r, d[i+1]-p
				r = (d[i]-g)*s + 2*c*b
				p = s * r
				d[i+1] = g + p
				g = c*r - b
				for j := 0; j < n; j++ {
					u, v := q[j*n+i], q[j*n+i+1]
					q[j*n+i+1], q[j*n+i] = s*u+c*v, c*u-s*v
				}
			}
			if !done {
				d[l] -= p
				e[l] = g
				e[m] = 0
			}
		}
	}
}
func inertia(m []float64, n int) []float64 {
	r := make([]float64, n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j += 6 {
			r[i] += m[i*n+j]
		}
	}
	return r
}
func modal(m model) []float64 {
	n := m.n - m.fix
	k, mass := sub(assemble(m, false, nil), m), sub(assemble(m, true, nil), m)
	chol(k, n) // Reject an elastic mechanism before the pencil.
	l := chol(mass, n)
	a, q := reduce(l, k, n), make([]float64, n*n)
	d, e := make([]float64, n), make([]float64, n)
	house(a, q, d, e, n)
	ql(q, d, e, n)
	mr := inertia(mass, n)
	var den float64
	for i := 0; i < n; i += 6 {
		den += mr[i]
	}
	order := make([]int, n)
	for i := range order {
		order[i] = i
	}
	sort.Slice(order, func(i, j int) bool { return d[order[i]] < d[order[j]] })
	lt, qt := transpose(l, n), transpose(q, n)
	out := make([]float64, 2*n)
	for j, p := range order {
		mode := qt[p*n : (p+1)*n]
		backward(lt, mode, n)
		s := dot4(mr, mode)
		out[j], out[n+j] = math.Sqrt(d[p]), s*s/den
	}
	return out
}
func inputs(m model) (k, mass, f []float64) {
	n := m.n - m.fix
	k, mass = sub(assemble(m, false, nil), m), sub(assemble(m, true, nil), m)
	mr := inertia(mass, n)
	f = make([]float64, 501*n)
	for i := 0; i <= 500; i++ {
		for j := 0; j < n; j++ {
			f[i*n+j] = (float64(i*17%41-20) / 2048) * mr[j]
		}
	}
	return
}
func dynamic(k, m, f []float64) []float64 {
	const n, size, dt = 120, 501 * 120, 0.01
	const bu, bv = 0.25 * dt * dt, 0.5 * dt
	c, eff := make([]float64, n*n), make([]float64, n*n)
	for i := 0; i < n*n; i++ {
		c[i] = 0.015*m[i] + 0.0002*k[i]
		eff[i] = m[i] + (bv*c[i] + bu*k[i])
	}
	l0, l := chol(m, n), chol(eff, n)
	out := make([]float64, 3*size)
	u, v, a := out[:size], out[size:2*size], out[2*size:]
	var up, vp, b [n]float64
	lt0, lt := transpose(l0, n), transpose(l, n)
	solve(l0, lt0, f, a, n)
	for i := 1; i <= 500; i++ {
		q, p := i*n, (i-1)*n
		for j := 0; j < n; j++ {
			up[j], vp[j] = (u[p+j]+dt*v[p+j])+bu*a[p+j], v[p+j]+bv*a[p+j]
		}
		for j := 0; j < n; j++ {
			b[j] = (f[q+j] - dot4(k[j*n:(j+1)*n], up[:])) - dot4(c[j*n:(j+1)*n], vp[:])
		}
		solve(l, lt, b[:], a[q:q+n], n)
		for j := 0; j < n; j++ {
			u[q+j], v[q+j] = up[j]+bu*a[q+j], vp[j]+bv*a[q+j]
		}
	}
	return out
}
func digest(out []float64, scale float64) uint32 {
	h := uint32(2166136261)
	for _, x := range out {
		q := math.Floor(scale*x + 0.5)
		if !(math.Abs(q) <= 2147483647) {
			panic("bad checksum lane")
		}
		h = (h ^ uint32(int32(q))) * 16777619
	}
	return h
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	m := fixture(os.Args[1] == "static")
	var f func() []float64
	var scale float64
	switch os.Args[1] {
	case "static":
		f = func() []float64 { return static(m) }
		scale = 1048576
	case "modal":
		f = func() []float64 { return modal(m) }
		scale = 65536
	case "dynamic":
		k, m, f0 := inputs(m)
		f = func() []float64 { return dynamic(k, m, f0) }
		scale = 262144
	default:
		os.Exit(2)
	}
	f()
	t := time.Now()
	out := f()
	ns := time.Since(t).Nanoseconds()
	fmt.Printf("CHECK %d %d %d\n", digest(out, scale), len(out), ns)
}
