// P1 triangular FEM reference with direct structured-grid CSR assembly.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const mu = 500.0 / 1.3
const d11 = 1000.0 / (1 - 0.3*0.3)
const d12 = 0.3 * d11

type grid struct {
	nx, ny, d int
	hx, hy    float64
	p, col    []int
	a, b      []float64
	fixed     []bool
}

func newGrid(nx, ny, d int, l float64) grid {
	n := (nx + 1) * (ny + 1) * d
	g := grid{nx: nx, ny: ny, d: d, hx: l / float64(nx), hy: 1 / float64(ny), p: make([]int, n+1),
		col: make([]int, 0, 7*d*n), fixed: make([]bool, n)}
	off := [7][2]int{{-1, -1}, {0, -1}, {-1, 0}, {0, 0}, {1, 0}, {0, 1}, {1, 1}}
	for row := 0; row < n; row++ {
		x, y := row/d%(nx+1), row/d/(nx+1)
		g.fixed[row] = x == 0 || (d == 1 && (y == 0 || x == nx || y == ny))
		for _, delta := range off {
			a, b := x+delta[0], y+delta[1]
			if a >= 0 && a <= nx && b >= 0 && b <= ny {
				for c := 0; c < d; c++ {
					g.col = append(g.col, (b*(nx+1)+a)*d+c)
				}
			}
		}
		g.p[row+1] = len(g.col)
	}
	g.a, g.b = make([]float64, len(g.col)), make([]float64, len(g.col))
	return g
}

func (g grid) tri(x, y, h int) ([3]int, [3]float64, [3]float64) {
	w := g.nx + 1
	p := y*w + x
	ix, iy := 1/g.hx, 1/g.hy
	if h == 0 {
		return [3]int{p, p + 1, p + w + 1}, [3]float64{-ix, ix, 0}, [3]float64{0, -iy, iy}
	}
	return [3]int{p, p + w + 1, p + w}, [3]float64{0, ix, -ix}, [3]float64{-iy, 0, iy}
}

func (g grid) slot(row, col int) int {
	for k := g.p[row]; k < g.p[row+1]; k++ {
		if g.col[k] == col {
			return k
		}
	}
	panic("missing CSR entry")
}

func (g grid) assemble(heat bool) []float64 {
	rhs := make([]float64, len(g.fixed))
	area := 0.5 * g.hx * g.hy
	for y := 0; y < g.ny; y++ {
		for x := 0; x < g.nx; x++ {
			for h := 0; h < 2; h++ {
				v, dx, dy := g.tri(x, y, h)
				for i := 0; i < 3*g.d; i++ {
					u, a := i/g.d, i%g.d
					row := v[u]*g.d + a
					if !heat && g.d == 1 {
						rhs[row] += area / 3
					}
					for j := 0; j < 3*g.d; j++ {
						z, b := j/g.d, j%g.d
						k := g.slot(row, v[z]*g.d+b)
						stiff := area * (dx[u]*dx[z] + dy[u]*dy[z])
						if g.d == 2 {
							p, s, q, t := dx[u], dy[u], dx[z], dy[z]
							if a != 0 {
								p, s = s, p
							}
							if b != 0 {
								q, t = t, q
							}
							d := d12
							if a == b {
								d = d11
							}
							stiff = area * (d*p*q + mu*s*t)
						}
						if heat {
							mass := area / 12
							if i == j {
								mass = area / 6
							}
							g.a[k] += mass + 0.0005*stiff
							g.b[k] += mass - 0.0005*stiff
						} else {
							g.a[k] += stiff
						}
					}
				}
			}
		}
	}
	if g.d == 2 {
		for y := 0; y < g.ny; y++ {
			j := 2*(y*(g.nx+1)+g.nx) + 1
			for i, s := range [3]float64{0.11270166537925831, 0.5, 0.88729833462074169} {
				w := [3]float64{5.0 / 18, 4.0 / 9, 5.0 / 18}[i]
				p := -0.5 + (float64(y)+s)*g.hy
				f := -6 * (0.25 - p*p) * w * g.hy
				rhs[j] += (1 - s) * f
				rhs[j+2*(g.nx+1)] += s * f
			}
		}
	}
	for i := range rhs {
		if g.fixed[i] {
			rhs[i] = 0
		}
		for k := g.p[i]; k < g.p[i+1]; k++ {
			j := g.col[k]
			if g.fixed[i] || g.fixed[j] {
				g.a[k] = 0
				if i == j {
					g.a[k] = 1
				}
			}
		}
	}
	return rhs
}

func (g grid) mv(a, x, y []float64) {
	for i := range y {
		s := 0.0
		for k := g.p[i]; k < g.p[i+1]; k++ {
			s += a[k] * x[g.col[k]]
		}
		y[i] = s
	}
}

func (g grid) pcg(b, x []float64) float64 {
	n := len(x)
	m := make([]float64, 4*n)
	r, p, q, d := m[:n], m[n:2*n], m[2*n:3*n], m[3*n:]
	g.mv(g.a, x, q)
	rho, r2, b2 := 0.0, 0.0, 0.0
	for i, bi := range b {
		d[i] = 1 / g.a[g.slot(i, i)]
		r[i] = bi - q[i]
		p[i] = d[i] * r[i]
		rho += r[i] * p[i]
		r2 += r[i] * r[i]
		b2 += bi * bi
	}
	for it := 0; r2 > 1e-20*b2; it++ {
		if it == 20000 {
			panic("PCG did not converge")
		}
		g.mv(g.a, p, q)
		pq := 0.0
		for i, pi := range p {
			pq += pi * q[i]
		}
		alpha, next := rho/pq, 0.0
		r2 = 0
		for i, pi := range p {
			x[i] += alpha * pi
			r[i] -= alpha * q[i]
			r2 += r[i] * r[i]
			next += d[i] * r[i] * r[i]
		}
		beta := next / rho
		rho = next
		for i := range p {
			p[i] = d[i]*r[i] + beta*p[i]
		}
	}
	g.mv(g.a, x, q)
	r2 = 0
	for i, bi := range b {
		t := bi - q[i]
		r2 += t * t
	}
	factor := 1.21e-20
	if g.d == 2 {
		factor = 1e-16
	}
	if !(r2 <= factor*b2) {
		panic("true residual too large")
	}
	return math.Sqrt(r2)
}

func (g grid) stress(u []float64) []float64 {
	s := make([]float64, 0, 8*g.nx*g.ny)
	for y := 0; y < g.ny; y++ {
		for x := 0; x < g.nx; x++ {
			for h := 0; h < 2; h++ {
				v, dx, dy := g.tri(x, y, h)
				ex, ey, sh := 0.0, 0.0, 0.0
				for i, j := range v {
					a, b := u[2*j], u[2*j+1]
					ex += a * dx[i]
					ey += b * dy[i]
					sh += a*dy[i] + b*dx[i]
				}
				xx, yy, xy := d11*ex+d12*ey, d12*ex+d11*ey, mu*sh
				s = append(s, xx, yy, xy, math.Sqrt(xx*xx-xx*yy+yy*yy+3*xy*xy))
			}
		}
	}
	return s
}

func solve(name string) ([]float64, []float64, float64) {
	var g grid
	switch name {
	case "poisson":
		g = newGrid(120, 120, 1, 1)
	case "heat":
		g = newGrid(60, 60, 1, 1)
	case "elastic":
		g = newGrid(80, 20, 2, 8)
	default:
		panic("unknown workload")
	}
	rhs := g.assemble(name == "heat")
	u := make([]float64, len(rhs))
	r := 0.0
	if name == "heat" {
		for i := range u {
			x, y := float64(i%(g.nx+1))*g.hx, float64(i/(g.nx+1))*g.hy
			u[i] = x * (1 - x) * y * (1 - y)
		}
		for step := 0; step < 50; step++ {
			g.mv(g.b, u, rhs)
			for i, f := range g.fixed {
				if f {
					rhs[i] = 0
				}
			}
			r = g.pcg(rhs, u)
		}
	} else {
		r = g.pcg(rhs, u)
	}
	var s []float64
	if name == "elastic" {
		s = g.stress(u)
	}
	return u, s, r
}

func checksum(v []float64) string {
	a, b, c := 0.0, 0.0, 0.0
	for i, x := range v {
		a += x
		b += x * float64(i%101+1)
		c += x * x
	}
	k := 1e5 / float64(max(len(v), 1))
	return fmt.Sprintf("%d:%d:%d", int64(math.Round(a*k)), int64(math.Round(b*k)), int64(math.Round(c*k)))
}

func main() {
	if len(os.Args) != 2 {
		panic("expected one workload")
	}
	work := os.Args[1]
	solve(work)
	t := time.Now()
	u, s, r := solve(work)
	elapsed := time.Since(t).Seconds() * 1000
	fmt.Printf("%.6f %s:%s %.17g\n", elapsed, checksum(u), checksum(s), r)
}
