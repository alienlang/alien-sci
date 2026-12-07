// Native Go baseline for the same three thermal workloads.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const n = 64
const s = 32

func mix(h uint64, x float64) uint64 {
	return (65599*h + uint64(0.5+1e6*(x+10000.0))) % 1000000007
}

func sweep(u, out *[n * n]float64, inv, up *[n]float64, r float64) {
	for row := 0; row < n; row++ {
		p := 0.0
		for i := 0; i < n; i++ {
			j := row*n + i
			x, a, b := u[j], 0.0, 0.0
			if row > 0 {
				a = u[j-n]
			}
			if row+1 < n {
				b = u[j+n]
			}
			p = inv[i] * ((x + r*((a-x)+(b-x))) + r*p)
			out[i*n+row] = p
		}
		p = 0.0
		for i := n - 1; i >= 0; i-- {
			j := i*n + row
			p = out[j] + up[i]*p
			out[j] = p
		}
	}
}

func adi() uint64 {
	var u, v [n * n]float64
	var inv, up [n]float64
	dx := float64(1.0 / (n + 1))
	r, p := (0.5*0.000035/dx)/dx, 0.0
	for i := range inv {
		inv[i] = 1.0 / (1.0 + r*(2.0-p))
		up[i] = r * inv[i]
		p = up[i]
	}
	for i := range u {
		u[i] = float64(i%97+1) / 97.0
	}
	for i := 0; i < 200; i++ {
		sweep(&u, &v, &inv, &up, r)
		sweep(&v, &u, &inv, &up, r)
	}
	var h uint64
	for _, x := range u {
		h = mix(h, x)
	}
	return h
}

func enclosure(k int, h uint64) uint64 {
	var w [s][s + 1]float64
	var j, q, t, eps [s]float64
	f := float64(1.0 / (s - 1))
	for i := 0; i < s; i++ {
		fixed := i%5 != 0
		t[i] = 285.0 + float64((i*17+k*7)%43)
		eps[i] = 0.55 + 0.025*float64(i%11)
		e, sum := 0.0, 0.0
		if fixed {
			e = eps[i]
		}
		for a := 0; a < s; a++ {
			if a != i {
				sum += f
			}
			w[i][a] = -(1.0 - e) * f
		}
		w[i][i] = e + (1.0-e)*sum
		if fixed {
			z := t[i] * t[i]
			w[i][s] = e * ((5.670374419e-8 * z) * z)
		} else {
			w[i][s] = 0.5 * float64((i+k)%13-6)
		}
	}
	for a := 0; a < s; a++ {
		for i := a + 1; i < s; i++ {
			factor := w[i][a] / w[a][a]
			if factor != 0.0 {
				for b := a + 1; b <= s; b++ {
					w[i][b] -= factor * w[a][b]
				}
			}
		}
	}
	for i := s - 1; i >= 0; i-- {
		v := w[i][s]
		for a := i + 1; a < s; a++ {
			v -= w[i][a] * j[a]
		}
		j[i] = v / w[i][i]
	}
	for i := 0; i < s; i++ {
		for a := 0; a < s; a++ {
			if a != i {
				q[i] += f * (j[i] - j[a])
			}
		}
		if i%5 == 0 {
			watts := 0.5 * float64((i+k)%13-6)
			t[i] = math.Sqrt(math.Sqrt(j[i]+(1.0-eps[i])*(watts/eps[i]))) / 0.015431314912411889
		}
	}
	for _, v := range j {
		h = mix(h, v)
	}
	for _, v := range q {
		h = mix(h, v)
	}
	for _, v := range t {
		h = mix(h, v)
	}
	return h
}

func em(x float64) float64   { return -math.Expm1(-x) }
func loss(x float64) float64 { return -math.Log1p(-x) }

func cross(a, b float64) float64 {
	if b == 0.0 {
		return em(a)
	}
	pa, pb := a*math.Exp(-a), math.Exp(-b)
	ca, cb, sum, corr := em(a), em(b)/b, 0.0, 0.0
	end := int(18.0 + (b + 12.0*math.Sqrt(b+1.0)))
	for i := 0; i < end && ca > 0.0 && cb > 0.0; i++ {
		d := ca*cb - corr
		v := sum + d
		corr = (v - sum) - d
		sum = v
		ca -= pa
		cb -= pb
		pa *= a / (float64(i) + 2.0)
		pb *= b / (float64(i) + 2.0)
	}
	return sum
}

func effectiveness(kind int, n, c float64) float64 {
	if c == 0.0 {
		return em(n)
	}
	switch kind {
	case 0:
		d := 1.0 - c
		if d == 0.0 {
			return n / (1.0 + n)
		}
		z := em(n*d) / d
		return z / (1.0 + c*z)
	case 1:
		return em(n*(1.0+c)) / (1.0 + c)
	case 2:
		d := math.Sqrt(1.0 + c*c)
		z := em(n * d)
		return 2.0 * z / ((1.0+c)*z + d*(2.0-z))
	case 3:
		return cross(n, n*c)
	case 4:
		return em(c*em(n)) / c
	default:
		return em(em(c*n) / c)
	}
}

func crossInverse(e, c float64) float64 {
	lo, hi := 0.0, 2.0*e
	for {
		y := cross(hi, hi*c)
		if y == e {
			return hi
		}
		if y > e {
			break
		}
		if hi == 512.0 {
			return -1.0
		}
		lo, hi = hi, math.Min(512.0, 2.0*hi)
	}
	for left := 60; ; left-- {
		x := 0.5 * (lo + hi)
		y := cross(x, x*c)
		if left == 0 || x == lo || x == hi || y == e {
			return x
		}
		if y < e {
			lo = x
		} else {
			hi = x
		}
	}
}

func inverse(kind int, e, c float64) float64 {
	if c == 0.0 {
		return loss(e)
	}
	switch kind {
	case 0:
		a, d := e/(1.0-c*e), 1.0-c
		if d == 0.0 {
			return a
		}
		return loss(a*d) / d
	case 1:
		return loss(e*(1.0+c)) / (1.0 + c)
	case 2:
		d := math.Sqrt(1.0 + c*c)
		z := 2.0 - e*((1.0+c)-d)
		return loss((2.0*(e*d))/z) / d
	case 3:
		return crossInverse(e, c)
	case 4:
		return loss(loss(c*e) / c)
	default:
		return loss(c*loss(e)) / c
	}
}

func planck(lt float64) float64 {
	x, scale := 14387.768775039337/lt, 0.15398973382026504
	if x <= 1.0 {
		z := x * x
		b := -1.784042261222412e-14 + z*4.088600979179926e-16
		c := -3.522793425791662e-11 + z*(7.872080312167458e-13+z*b)
		d := -7.515632515632516e-8 + z*(1.6059043836821615e-9+z*c)
		e := -0.0001984126984126984 + z*(3.6743092298647854e-6+z*d)
		return 1.0 - scale*((z*x)*((0.3333333333333333-0.125*x)+z*(0.016666666666666666+z*e)))
	}
	e := math.Exp(-x)
	en, sum, c := e, 0.0, 0.0
	for i := 1; i <= 64; i++ {
		f := float64(i)
		ff, z := f*f, x*f
		p := 6.0 + z*(6.0+z*(3.0+z))
		v := en * p / (ff * ff)
		d := v - c
		w := sum + d
		c = (w - sum) - d
		sum = w
		if v < 2.0e-18 {
			break
		}
		en *= e
	}
	return scale * sum
}

func rating(i int, h uint64) uint64 {
	c := [5]float64{0.0, 0.25, 0.5, 0.999999, 1.0}[i%5]
	kind := i % 6
	n := float64(i%471+1) / 400.0
	e := effectiveness(kind, n, c)
	return mix(mix(mix(h, e), inverse(kind, e, c)), planck(1900.0+float64(i*17%21000)))
}

func work(w string) uint64 {
	var h uint64
	switch w {
	case "adi":
		return adi()
	case "radiosity":
		for i := 0; i < 100; i++ {
			h = enclosure(i, h)
		}
	case "rating":
		for i := 0; i < 20000; i++ {
			h = rating(i, h)
		}
	default:
		panic("unknown workload")
	}
	return h
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	w := os.Args[1]
	warm := work(w)
	start := time.Now()
	h := work(w)
	elapsed := time.Since(start).Nanoseconds()
	if warm != h {
		panic("checksum changed after warmup")
	}
	fmt.Printf("%s %d %d\n", w, elapsed, h)
}
