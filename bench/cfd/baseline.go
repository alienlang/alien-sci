// Go comparison with native float64 slices, without cgo or external packages.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

var cx = [9]int{0, 1, 0, -1, 0, 1, -1, -1, 1}
var cy = [9]int{0, 0, 1, 0, -1, 1, 1, -1, -1}
var opp = [9]int{0, 3, 4, 1, 2, 7, 8, 5, 6}

func eq(q int, d, b, z float64) float64 {
	w := 1.0 / 36.0
	if q == 0 {
		w = 4.0 / 9.0
	} else if q < 5 {
		w = 1.0 / 9.0
	}
	return (w * d) * (b + z*(3+4.5*z))
}
func moment(f []float64, n, i int) (d, u, v float64) {
	a, e, b, w, c := f[i], f[n+i], f[2*n+i], f[3*n+i], f[4*n+i]
	ne, nw, sw, se := f[5*n+i], f[6*n+i], f[7*n+i], f[8*n+i]
	d = (a + ((e + b) + (w + c))) + ((ne + nw) + (sw + se))
	u = ((e + (ne + se)) - (w + (nw + sw))) / d
	v = ((b + (ne + nw)) - (c + (sw + se))) / d
	return
}
func openX(z *[9]float64, x, w int) {
	cross := 0.5 * (z[2] - z[4])
	if x == 0 {
		j := (((z[0] + (z[2] + z[4])) + 2*(z[3]+(z[6]+z[7]))) / (1 - 0.04)) * 0.04
		z[1], z[5], z[8] = z[3]+(2.0/3)*j, z[7]+((1.0/6)*j-cross), z[6]+((1.0/6)*j+cross)
	} else if x == w-1 {
		j := ((z[0] + (z[2] + z[4])) + 2*(z[1]+(z[5]+z[8]))) - 1
		z[3], z[6], z[7] = z[1]-(2.0/3)*j, z[8]-((1.0/6)*j+cross), z[5]+(cross-(1.0/6)*j)
	}
}
func cylinder() (float64, []float64, []float64, float64) {
	const w, h, n = 192, 96, 192 * 96
	f, p := make([]float64, 9*n), make([]float64, 9*n)
	solid := make([]bool, n)
	for i := range solid {
		x, y := float64(i%w)+0.5-48, float64(i/w)+0.5-48
		solid[i] = x*x+y*y <= 144
		if !solid[i] {
			for q := 0; q < 9; q++ {
				f[q*n+i] = eq(q, 1, 1-1.5*(0.04*0.04), 0.04*float64(cx[q]))
			}
		}
	}
	for step := 0; step < 300; step++ {
		for i := 0; i < n; i++ {
			if !solid[i] {
				d, u, v := moment(f, n, i)
				b := 1 - 1.5*(u*u+v*v)
				for q := 0; q < 9; q++ {
					e := eq(q, d, b, u*float64(cx[q])+v*float64(cy[q]))
					p[q*n+i] = e + (1-1/0.62)*(f[q*n+i]-e)
				}
			}
		}
		for y := 0; y < h; y++ {
			for x := 0; x < w; x++ {
				i := y*w + x
				if solid[i] {
					continue
				}
				var z [9]float64
				for q := 0; q < 9; q++ {
					sy, sx := y-cy[q], (x-cx[q]+w)%w
					j := sy*w + sx
					if sy < 0 || sy >= h || solid[j] {
						z[q] = p[opp[q]*n+i]
					} else {
						z[q] = p[q*n+j]
					}
				}
				openX(&z, x, w)
				for q := 0; q < 9; q++ {
					f[q*n+i] = z[q]
				}
			}
		}
	}
	energy := 0.0
	for i := 0; i < n; i++ {
		if !solid[i] {
			d, u, v := moment(f, n, i)
			energy += (0.5 * d) * (u*u + v*v)
		}
	}
	return energy, f, nil, 0
}

const n = 64
const w = n + 2
const s = w * w

func halo(a []float64, p, u bool) {
	for y := 1; y <= n; y++ {
		i := y * w
		if p {
			a[i], a[i+n+1] = a[i+n], a[i+1]
		} else if u {
			a[i], a[i+n], a[i+n+1] = 0, 0, 0
		} else {
			a[i], a[i+n+1] = -a[i+1], -a[i+n]
		}
	}
	for x := 0; x < w; x++ {
		i := n*w + x
		if p {
			a[x], a[i+w] = a[i], a[w+x]
		} else if u {
			a[x], a[i+w] = -a[w+x], 2-a[i]
		} else {
			a[x], a[i], a[i+w] = 0, 0, -a[i-w]
		}
	}
}
func predict(a []float64, i int, x, y, diff, adv float64) float64 {
	m, l, r, b, t := a[i], a[i-1], a[i+1], a[i-w], a[i+w]
	return m + (diff*(((l+r)+(b+t))-4*m) - adv*(x*(0.5*(r-l))+y*(0.5*(t-b))))
}
func flux(u, v []float64, i int) float64 { return (u[i] - u[i-1]) + (v[i] - v[i-w]) }
func sweep(p, rhs []float64, periodic bool, kind int, omega float64) float64 {
	r := 0.0
	for y := 1; y <= n; y++ {
		yl, yr, d := -w, w, 4.0
		if periodic {
			if y == 1 {
				yl = (n - 1) * w
			}
			if y == n {
				yr = (1 - n) * w
			}
		} else if y == 1 || y == n {
			d--
		}
		x, hop := 1, 1
		if kind != 2 {
			x, hop = 1+((kind+y+1)&1), 2
		}
		for ; x <= n; x += hop {
			i, xl, xr, diag := y*w+x, -1, 1, d
			if periodic {
				if x == 1 {
					xl = n - 1
				}
				if x == n {
					xr = 1 - n
				}
			} else if x == 1 || x == n {
				diag--
			}
			sum := (p[i+xl] + p[i+xr]) + (p[i+yl] + p[i+yr])
			if kind != 2 {
				p[i] += omega * ((sum-rhs[i])/diag - p[i])
			} else {
				r = math.Max(r, math.Abs((sum-diag*p[i])-rhs[i]))
			}
		}
	}
	return r
}
func mac(periodic bool) (float64, []float64, []float64, float64) {
	h, dt, nu := 1.0/n, 0.002, 0.01
	if periodic {
		h, dt, nu = 1, 1, 0.07
	}
	adv, omega, k := dt/h, 2/(1+math.Pi/n), 2*math.Pi/n
	diff := (nu / h) * adv
	u, v, p, a, b, rhs := make([]float64, s), make([]float64, s), make([]float64, s), make([]float64, s), make([]float64, s), make([]float64, s)
	if periodic {
		for y := 1; y <= n; y++ {
			for x := 1; x <= n; x++ {
				i := y*w + x
				u[i] = 0.01 * (math.Sin(k*float64(x)) * math.Cos(k*(float64(y)-0.5)))
				v[i] = -0.01 * (math.Cos(k*(float64(x)-0.5)) * math.Sin(k*float64(y)))
			}
		}
	}
	halo(u, periodic, true)
	halo(v, periodic, false)
	for step := 0; step < 150; step++ {
		for y := 1; y <= n; y++ {
			for x := 1; x <= n; x++ {
				i := y*w + x
				if periodic || x < n {
					a[i] = predict(u, i, u[i], 0.25*((v[i]+v[i+1])+(v[i-w]+v[i-w+1])), diff, adv)
				}
				if periodic || y < n {
					b[i] = predict(v, i, 0.25*((u[i]+u[i-1])+(u[i+w]+u[i+w-1])), v[i], diff, adv)
				}
			}
		}
		halo(a, periodic, true)
		halo(b, periodic, false)
		for y := 1; y <= n; y++ {
			for x := 1; x <= n; x++ {
				i := y*w + x
				rhs[i] = flux(a, b, i)
			}
		}
		for it := 0; sweep(p, rhs, periodic, 2, omega) >= 2.5e-9*h; it += 8 {
			if it >= 20000 {
				panic("Poisson budget")
			}
			for z := 0; z < 8; z++ {
				sweep(p, rhs, periodic, 0, omega)
				sweep(p, rhs, periodic, 1, omega)
			}
		}
		for y := 1; y <= n; y++ {
			for x := 1; x <= n; x++ {
				i, gx, gy := y*w+x, 1, w
				if x == n {
					gx = 1 - n
				}
				if y == n {
					gy = (1 - n) * w
				}
				if periodic || x < n {
					u[i] = a[i] - (p[i+gx] - p[i])
				}
				if periodic || y < n {
					v[i] = b[i] - (p[i+gy] - p[i])
				}
			}
		}
		halo(u, periodic, true)
		halo(v, periodic, false)
	}
	e, r := 0.0, 0.0
	for y := 1; y <= n; y++ {
		for x := 1; x <= n; x++ {
			i := y*w + x
			xx, yy := 0.5*(u[i]+u[i-1]), 0.5*(v[i]+v[i-w])
			e += xx*xx + yy*yy
			r = math.Max(r, math.Abs(flux(u, v, i)))
		}
	}
	return (0.5 * h) * (h * e), u, v, r / h
}
func quant(x float64) int64 {
	if math.IsNaN(x) || math.IsInf(x, 0) {
		panic("nonfinite result")
	}
	return int64(math.Round(x * 1e7))
}
func checksum(a []float64) string {
	s, w := 0.0, 0.0
	for i, x := range a {
		s += x
		w += x * float64(1+i%101)
	}
	return fmt.Sprintf(":%d:%d", quant(s/float64(len(a))), quant(w/float64(len(a))))
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	work := os.Args[1]
	if work != "cavity" && work != "taylor" && work != "cylinder" {
		os.Exit(2)
	}
	solve := cylinder
	if work != "cylinder" {
		solve = func() (float64, []float64, []float64, float64) { return mac(work == "taylor") }
	}
	solve()
	start := time.Now()
	e, a, b, r := solve()
	ms := float64(time.Since(start).Nanoseconds()) / 1e6
	sum := checksum(a)
	if b != nil {
		sum += checksum(b)
	}
	fmt.Printf("%.9f %d%s %.10g\n", ms, quant(e), sum, r)
}
