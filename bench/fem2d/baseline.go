// Independent flat-buffer Go FEM: stable COO->CSR and Jacobi/SSOR PCG.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

var quad = [7][3]float64{
	{1.0 / 3, 1.0 / 3, 0.1125}, {0.47014206410511509, 0.47014206410511509, 0.06619707639425309},
	{0.05971587178976982, 0.47014206410511509, 0.06619707639425309}, {0.47014206410511509, 0.05971587178976982, 0.06619707639425309},
	{0.10128650732345634, 0.10128650732345634, 0.062969590272413576},
	{0.79742698535308732, 0.10128650732345634, 0.062969590272413576}, {0.10128650732345634, 0.79742698535308732, 0.062969590272413576},
}
var ts = [3]float64{0.11270166537925831, 0.5, 0.88729833462074169}
var ws = [3]float64{5.0 / 18, 4.0 / 9, 5.0 / 18}

type trip struct {
	i, j int64
	v    float64
}
type csr struct {
	ptr, col, diag []int32
	a, b           []float64
}

func counting(a, b []trip, n int, row bool) {
	count := make([]int32, n+1)
	key := func(t trip) int64 {
		if row {
			return t.i
		}
		return t.j
	}
	for _, t := range a {
		count[key(t)+1]++
	}
	for i := 0; i < n; i++ {
		count[i+1] += count[i]
	}
	for _, t := range a {
		j := key(t)
		b[count[j]] = t
		count[j]++
	}
}

func compress(coo []trip, fixed []bool, b []float64) csr {
	n := len(b)
	tmp := make([]trip, len(coo))
	counting(coo, tmp, n, false)
	counting(tmp, coo, n, true)
	a := csr{make([]int32, n+1), make([]int32, 0, len(coo)), make([]int32, n), make([]float64, 0, len(coo)), b}
	k := 0
	for i := 0; i < n; i++ {
		a.diag[i] = -1
		for k < len(coo) && int(coo[k].i) == i {
			j, v := int(coo[k].j), coo[k].v
			k++
			for k < len(coo) && int(coo[k].i) == i && int(coo[k].j) == j {
				v += coo[k].v
				k++
			}
			if i == j {
				a.diag[i] = int32(len(a.a))
			}
			if i == j || (!fixed[i] && !fixed[j] && v != 0) {
				if fixed[i] {
					v = 1
				}
				a.a = append(a.a, v)
				a.col = append(a.col, int32(j))
			}
		}
		if a.diag[i] < 0 || a.a[a.diag[i]] <= 0 {
			panic("invalid diagonal")
		}
		if fixed[i] {
			b[i] = 0
		}
		a.ptr[i+1] = int32(len(a.a))
	}
	return a
}

func element(xy [3][2]float64, p2, elastic bool) ([36]float64, [6]float64) {
	ax, ay, bx, by := xy[1][0]-xy[0][0], xy[1][1]-xy[0][1], xy[2][0]-xy[0][0], xy[2][1]-xy[0][1]
	det := ax*by - ay*bx
	if det <= 0 {
		panic("nonpositive element")
	}
	gx, gy := [3]float64{(ay - by) / det, by / det, -ay / det}, [3]float64{(bx - ax) / det, -bx / det, ax / det}
	var a [36]float64
	var b [6]float64
	if elastic {
		e, nu := 1000.0, 0.3
		d, mu := e/((1+nu)*(1-nu)), 0.5*e/(1+nu)
		g := [2][3]float64{gx, gy}
		for i := 0; i < 6; i++ {
			for j := i; j < 6; j++ {
				p, q, s, t := i%2, j%2, i/2, j/2
				u, v := g[p][s]*g[q][t], g[1-p][s]*g[1-q][t]
				c := d
				if p != q {
					c *= nu
				}
				z := 0.5 * det * (c*u + mu*v)
				a[i*6+j], a[j*6+i] = z, z
			}
		}
	} else if !p2 {
		k := 0.0
		for _, q := range quad {
			r, s, w := q[0], q[1], det*q[2]
			k += w
			b[0] += w * (1 - (r + s))
			b[1] += w * r
			b[2] += w * s
		}
		for i := 0; i < 3; i++ {
			for j := i; j < 3; j++ {
				v := k * (gx[i]*gx[j] + gy[i]*gy[j])
				a[3*i+j], a[3*j+i] = v, v
			}
		}
	} else {
		for _, q := range quad {
			r, s, w := q[0], q[1], det*q[2]
			l := [3]float64{1 - (r + s), r, s}
			var x, y, v [6]float64
			for i := 0; i < 3; i++ {
				j := (i + 1) % 3
				z := 4*l[i] - 1
				v[i], x[i], y[i] = l[i]*(2*l[i]-1), z*gx[i], z*gy[i]
				v[i+3], x[i+3], y[i+3] = 4*(l[i]*l[j]), 4*(l[j]*gx[i]+l[i]*gx[j]), 4*(l[j]*gy[i]+l[i]*gy[j])
			}
			for i := 0; i < 6; i++ {
				b[i] += w * v[i]
				for j := i; j < 6; j++ {
					a[6*i+j] += w * (x[i]*x[j] + y[i]*y[j])
					a[6*j+i] = a[6*i+j]
				}
			}
		}
	}
	return a, b
}

func assemble(work string) csr {
	p2, elastic := work == "p2", work == "elastic"
	nx, ny := 128, 128
	d, width := 1, 3
	x1, y0, y1 := 1., 0., 1.
	if p2 {
		nx, ny, width = 64, 64, 6
	}
	if elastic {
		nx, ny, d = 64, 32, 2
		x1, y0, y1 = 4., -0.5, 0.5
	}
	n0 := (nx + 1) * (ny + 1)
	nodes := n0
	if p2 {
		nodes = (2*nx + 1) * (2*ny + 1)
	}
	xy := make([][2]float64, nodes)
	seen := make([]int32, 3*n0)
	tri := make([][6]int32, 0, 2*nx*ny)
	for j := 0; j <= ny; j++ {
		for i := 0; i <= nx; i++ {
			xy[j*(nx+1)+i] = [2]float64{float64(i) / float64(nx) * x1, float64(j)/float64(ny) + y0}
		}
	}
	next := n0
	for j := 0; j < ny; j++ {
		for i := 0; i < nx; i++ {
			a := j*(nx+1) + i
			c := a + nx + 1
			for _, ids := range [2][3]int{{a, a + 1, c + 1}, {a, c + 1, c}} {
				var t [6]int32
				for q := 0; q < 3; q++ {
					u, v := ids[q], ids[(q+1)%3]
					t[q] = int32(u)
					if p2 {
						lo, hi := u, v
						if lo > hi {
							lo, hi = hi, lo
						}
						delta := hi - lo
						pos := lo
						if delta == nx+1 {
							pos += n0
						} else if delta != 1 {
							pos += 2 * n0
						}
						if seen[pos] == 0 {
							seen[pos] = int32(next)
							for k := 0; k < 2; k++ {
								xy[next][k] = 0.5 * (xy[u][k] + xy[v][k])
							}
							next++
						}
						t[q+3] = seen[pos]
					}
				}
				tri = append(tri, t)
			}
		}
	}
	if next != nodes {
		panic("midpoint count mismatch")
	}
	n, w := nodes*d, width*d
	ew := 2 * d
	if p2 {
		ew = 3 * d
	}
	total := len(tri)*w*w + 2*(nx+ny)*ew*ew
	coo := make([]trip, 0, total)
	b := make([]float64, n)
	fixed := make([]bool, n)
	for i, p := range xy {
		for c := 0; c < d; c++ {
			fixed[i*d+c] = p[0] == 0 || (!elastic && (p[0] == x1 || p[1] == y0 || p[1] == y1))
		}
	}
	for _, t := range tri {
		a, v := element([3][2]float64{xy[t[0]], xy[t[1]], xy[t[2]]}, p2, elastic)
		for i := 0; i < w; i++ {
			u := int(t[i/d])*d + i%d
			b[u] += v[i]
			for j := 0; j < w; j++ {
				coo = append(coo, trip{int64(u), int64(int(t[j/d])*d + j%d), a[w*i+j]})
			}
		}
	}
	for _, t := range tri {
		for q := 0; q < 3; q++ {
			u, v := int(t[q]), int(t[(q+1)%3])
			x, y, vx, vy := xy[u][0], xy[u][1], xy[v][0], xy[v][1]
			if !((x == vx && (x == 0 || x == x1)) || (y == vy && (y == y0 || y == y1))) {
				continue
			}
			n0 := [3]int{u, v, int(t[q+3])}
			var id [4]int
			for i := 0; i < ew; i++ {
				id[i] = d*n0[i/d] + i%d
			}
			for i := 0; i < ew; i++ {
				for j := 0; j < ew; j++ {
					coo = append(coo, trip{int64(id[i]), int64(id[j]), 0})
				}
			}
			if elastic && x == x1 && vx == x1 {
				for j, s := range ts {
					yy := y + s*(vy-y)
					w := math.Abs(vy-y) * ws[j]
					load := -6 * (0.25 - yy*yy)
					b[id[1]] += w * (load * (1 - s))
					b[id[3]] += w * (load * s)
				}
			}
		}
	}
	if len(coo) != total {
		panic("COO size mismatch")
	}
	return compress(coo, fixed, b)
}

func dot(a, b []float64) float64 {
	s := 0.0
	for i, v := range a {
		s += v * b[i]
	}
	return s
}
func mul(a csr, x, q []float64) {
	for i := range q {
		s := 0.0
		for k := a.ptr[i]; k < a.ptr[i+1]; k++ {
			s += a.a[k] * x[a.col[k]]
		}
		q[i] = s
	}
}
func pre(a csr, r, z []float64, ssor bool) {
	for i, ri := range r {
		s := ri
		if ssor {
			for k := a.ptr[i]; k < a.diag[i]; k++ {
				s -= a.a[k] * z[a.col[k]]
			}
		}
		z[i] = s / a.a[a.diag[i]]
	}
	if ssor {
		for i := len(r) - 1; i >= 0; i-- {
			d := a.a[a.diag[i]]
			s := d * z[i]
			for k := a.ptr[i+1] - 1; k > a.diag[i]; k-- {
				s -= a.a[k] * z[a.col[k]]
			}
			z[i] = s / d
		}
	}
}
func solve(work string) ([]float64, float64) {
	a := assemble(work)
	n := len(a.b)
	ssor := work == "p1"
	x, r, p, q, z := make([]float64, n), append([]float64(nil), a.b...), make([]float64, n), make([]float64, n), make([]float64, n)
	nb := math.Sqrt(dot(r, r))
	pre(a, r, p, ssor)
	rz := dot(r, p)
	for k := 0; k < 10000; k++ {
		mul(a, p, q)
		alpha := rz / dot(p, q)
		for i := range x {
			x[i] += alpha * p[i]
			r[i] -= alpha * q[i]
		}
		if math.Sqrt(dot(r, r))/nb <= 1e-10 {
			mul(a, x, q)
			for i := range r {
				r[i] = a.b[i] - q[i]
			}
			rel := math.Sqrt(dot(r, r)) / nb
			if rel <= 1e-10 {
				return x, rel
			}
			pre(a, r, p, ssor)
			rz = dot(r, p)
			continue
		}
		pre(a, r, z, ssor)
		next := dot(r, z)
		beta := next / rz
		for i := range p {
			p[i] = z[i] + beta*p[i]
		}
		rz = next
	}
	panic("PCG did not converge")
}
func main() {
	if len(os.Args) != 2 {
		panic("expected a workload")
	}
	w := os.Args[1]
	if w != "p1" && w != "p2" && w != "elastic" {
		panic("unknown workload")
	}
	solve(w)
	solve(w)
	t := time.Now()
	x, rel := solve(w)
	ms := float64(time.Since(t).Nanoseconds()) * 1e-6
	a, b, c := 0.0, 0.0, 0.0
	for i, v := range x {
		a += v
		b += v * float64(1+i%101)
		c += v * v
	}
	q := func(s float64) int64 { return int64(math.Round(1e7 * s / float64(len(x)))) }
	fmt.Printf("%.9f %d:%d:%d %.17g\n", ms, q(a), q(b), q(c), rel)
}
