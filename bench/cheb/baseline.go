// Go reference: bracketed zeros, simultaneous Aberth, and nodal collocation.
package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"sort"
)

func bin(x float64) int64 { return int64(math.Round(x * 1e8)) }
func f(x float64) float64 { return math.Sin(100*x) + .3*math.Cos(37*x) - .1*x }

func realRoots() int64 {
	a, v := -1., f(-1)
	n, total := int64(0), int64(0)
	for i := 1; i <= 512; i++ {
		b := float64(i)/256 - 1
		w := f(b)
		if (v < 0) != (w < 0) {
			lo, hi := a, b
			for j := 0; j < 48; j++ {
				m := (lo + hi) * .5
				if (f(m) < 0) == (v < 0) {
					lo = m
				} else {
					hi = m
				}
			}
			n++
			total += n * bin((lo+hi)*.5)
		}
		a, v = b, w
	}
	if n != 63 {
		panic("root count")
	}
	return total
}

func complexRoots() int64 {
	const n = 64
	var c [n + 1]complex128
	var z, next [n]complex128
	c[0], c[17], c[n] = -.8-.3i, .05+.04i, 1
	rho := math.Pow(cmplx.Abs(c[0]), 1./n)
	for j := range z {
		s, t := math.Sincos(.89 + 2*math.Pi*float64(j)/n)
		z[j] = complex(rho*t, rho*s)
	}
	for k := 0; k < 40; k++ {
		max := 0.
		for j, x := range z {
			p, d, a := complex(1., 0), complex(0., 0), complex(0., 0)
			for i := n - 1; i >= 0; i-- {
				d, p = d*x+p, p*x+c[i]
			}
			for i, w := range z {
				if i != j {
					a += 1 / (x - w)
				}
			}
			delta := p / (d - p*a)
			next[j] = x - delta
			max = math.Max(max, cmplx.Abs(delta))
		}
		z = next
		if max < 2e-15 {
			break
		}
	}
	sort.Slice(z[:], func(i, j int) bool {
		return real(z[i]) < real(z[j]) || (real(z[i]) == real(z[j]) && imag(z[i]) < imag(z[j]))
	})
	var total int64
	for j, x := range z {
		p := complex(1., 0)
		for i := n - 1; i >= 0; i-- {
			p = p*x + c[i]
		}
		if !(cmplx.Abs(p) < 1e-12) {
			panic("residual")
		}
		total += int64(j+1) * (2*bin(real(x)) + 3*bin(imag(x)))
	}
	return total
}

func bvp() int64 {
	const n, m = 96, 97
	var x, c, u [m]float64
	var d [m][m]float64
	var a [m][m + 1]float64
	for i := range x {
		x[i] = math.Cos(math.Pi * float64(i) / n)
		c[i] = 1
		if i == 0 || i == n {
			c[i] = 2
		}
		if i&1 != 0 {
			c[i] = -c[i]
		}
	}
	for i := range x {
		for j := range x {
			if j != i {
				d[i][j] = c[i] / c[j] / (x[i] - x[j])
				d[i][i] -= d[i][j]
			}
		}
	}
	a[0][0], a[n][n], a[0][m], a[n][m] = 1, 1, math.Exp(1), math.Exp(-1)
	for i := 1; i < n; i++ {
		v, acc := x[i], 0.
		for j := range x {
			if j != i {
				d2 := 2 * d[i][j] * (d[i][i] - 1/(v-x[j]))
				acc -= d2
				a[i][j] = (1+v*v)*d2 + 2*v*d[i][j]
			}
		}
		a[i][i], a[i][m] = (1+v*v)*acc+2*v*d[i][i]-1, (v*v+2*v)*math.Exp(v)
	}
	for k := range x {
		p := k
		for i := k + 1; i < m; i++ {
			if math.Abs(a[i][k]) > math.Abs(a[p][k]) {
				p = i
			}
		}
		a[k], a[p] = a[p], a[k]
		for i := k + 1; i < m; i++ {
			s := a[i][k] / a[k][k]
			for j := k + 1; j <= m; j++ {
				a[i][j] -= s * a[k][j]
			}
		}
	}
	var total int64
	for i := m - 1; i >= 0; i-- {
		s := a[i][m]
		for j := i + 1; j < m; j++ {
			s -= a[i][j] * u[j]
		}
		u[i] = s / a[i][i]
		if !(math.Abs(u[i]-math.Exp(x[i])) < 1e-8) {
			panic("BVP residual")
		}
		total += int64(i+1) * bin(u[i])
	}
	return total
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var solve func() int64
	reps := 50
	switch os.Args[1] {
	case "real":
		solve, reps = realRoots, 10
	case "complex":
		solve = complexRoots
	case "bvp":
		solve = bvp
	default:
		os.Exit(2)
	}
	var total int64
	for i := 0; i < reps; i++ {
		total += solve()
	}
	fmt.Println("CHECK", total)
}
