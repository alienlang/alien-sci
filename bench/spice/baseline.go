// Independent dense MNA reference for the SPICE timing workloads.
package main

import (
	"fmt"
	"math"
	"os"
)

func fold(h int64, v float64) int64 { return (h*65599 + int64(math.Round(v*1e7))) & 2147483647 }

type system struct {
	n int
	a []float64
}

func newSystem(n int) system             { return system{n, make([]float64, n*(n+1))} }
func (s system) put(r, c int, v float64) { s.a[r*(s.n+1)+c] += v }
func (s system) coef(r, c int, v float64) {
	if r != 0 && c != 0 {
		s.put(r, c, v)
	}
}
func (s system) rhs(r int, v float64) {
	if r != 0 {
		s.put(r, s.n, v)
	}
}
func (s system) diff(r, p, m int, g float64) { s.coef(r, p, g); s.coef(r, m, -g) }
func (s system) conduct(p, m int, g float64) { s.diff(p, p, m, g); s.diff(m, p, m, -g) }
func (s system) branch(p, m, b int)          { s.coef(p, b, 1); s.coef(m, b, -1); s.diff(b, p, m, 1) }
func (s system) complex(r, c int, re, im float64) {
	if r == 0 || c == 0 {
		return
	}
	s.put(2*r, 2*c, re)
	s.put(2*r+1, 2*c+1, re)
	s.put(2*r, 2*c+1, -im)
	s.put(2*r+1, 2*c, im)
}
func (s system) acBranch(p, m, b int, z float64) {
	s.complex(p, b, 1, 0)
	s.complex(m, b, -1, 0)
	s.complex(b, p, 1, 0)
	s.complex(b, m, -1, 0)
	s.complex(b, b, 0, -z)
}
func (s system) solve() []float64 {
	n, a := s.n, s.a
	stride := n + 1
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if math.Abs(a[i*stride+k]) > math.Abs(a[p*stride+k]) {
				p = i
			}
		}
		if v := a[p*stride+k]; v == 0 || math.IsNaN(v) || math.IsInf(v, 0) {
			panic("singular MNA")
		}
		pivot := a[k*stride : (k+1)*stride]
		if p != k {
			row := a[p*stride : (p+1)*stride]
			for j := k; j <= n; j++ {
				pivot[j], row[j] = row[j], pivot[j]
			}
		}
		for i := k + 1; i < n; i++ {
			row := a[i*stride : (i+1)*stride]
			if row[k] == 0 {
				continue
			}
			q := row[k] / pivot[k]
			for j := k + 1; j <= n; j++ {
				row[j] -= q * pivot[j]
			}
		}
	}
	x := make([]float64, n)
	for i := n - 1; i >= 0; i-- {
		row := a[i*stride : (i+1)*stride]
		v := row[n]
		for j := i + 1; j < n; j++ {
			v -= row[j] * x[j]
		}
		x[i] = v / row[i]
		if math.IsNaN(x[i]) || math.IsInf(x[i], 0) {
			panic("non-finite MNA")
		}
	}
	return x
}
func mesh() (h int64) {
	for i := 0; i < 20; i++ {
		s := newSystem(256)
		s.put(0, 0, 1)
		b := 226
		for y := 0; y < 15; y++ {
			for k := 0; k < 15; k++ {
				p := 1 + y*15 + k
				if k == 0 || k == 14 {
					s.branch(p, 0, b)
					if k == 14 {
						s.rhs(b, 1)
					}
					b++
				}
				if k > 0 {
					s.conduct(p, p-1, .001)
				}
				if y > 0 {
					s.conduct(p, p-15, .001)
				}
			}
		}
		for _, v := range s.solve()[1:226] {
			h = fold(h, v)
		}
	}
	return
}
func bridge() (h int64) {
	var x [9]float64
	last, oldI := 0.0, 0.0
	for step := 1; step <= 400; step++ {
		now := float64(step) * .000025
		if step == 400 {
			now = .01
		}
		g, v0, src := 2e-5/(now-last), x[2]-x[3], 3*math.Sin(2*math.Pi*100*now)
		for iter := 0; iter < 80; iter++ {
			s := newSystem(9)
			s.put(0, 0, 1)
			s.branch(1, 0, 4)
			s.rhs(1, -x[4])
			s.rhs(4, src-x[1])
			for _, d := range [4][3]int{{1, 2, 5}, {0, 2, 6}, {3, 1, 7}, {3, 0, 8}} {
				p, m, b := d[0], d[1], d[2]
				z := (x[p] - x[m]) / .025852
				s.coef(p, b, 1)
				s.coef(m, b, -1)
				s.rhs(p, -x[b])
				s.rhs(m, x[b])
				s.diff(b, p, m, -1e-12*math.Exp(z)/.025852)
				s.coef(b, b, 1)
				s.rhs(b, 1e-12*math.Expm1(z)-x[b])
			}
			v := x[2] - x[3]
			cur := .001*v + g*(v-v0) - oldI
			s.conduct(2, 3, g+.001)
			s.conduct(2, 0, 1e-7)
			s.conduct(3, 0, 1e-7)
			s.rhs(2, -cur-1e-7*x[2])
			s.rhs(3, cur-1e-7*x[3])
			delta := 0.0
			for i, d := range s.solve() {
				x[i] += d
				delta = math.Max(delta, math.Abs(d))
			}
			if delta < 1e-12 {
				break
			}
			if iter == 79 {
				panic("Newton convergence")
			}
		}
		v := x[2] - x[3]
		oldI = g*(v-v0) - oldI
		last = now
		h = fold(h, v)
	}
	return
}
func ladder() (h int64) {
	for i := 1; i <= 1000; i++ {
		w := 2 * math.Pi * (100 * float64(i))
		s := newSystem(50)
		s.put(0, 0, 1)
		s.put(1, 1, 1)
		s.acBranch(1, 0, 13, 0)
		s.put(26, 50, 1)
		for j := 1; j <= 12; j++ {
			g := .0001
			if j == 12 {
				g = .01
			}
			s.complex(j, j, g, w*1e-8)
			if j > 1 {
				s.acBranch(j-1, j, 12+j, w*.001)
			}
		}
		x := s.solve()
		h = fold(fold(h, x[24]), x[25])
	}
	return
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var h int64
	switch os.Args[1] {
	case "mesh":
		h = mesh()
	case "bridge":
		h = bridge()
	case "ladder":
		h = ladder()
	default:
		os.Exit(2)
	}
	fmt.Println("CHECK", h)
}
