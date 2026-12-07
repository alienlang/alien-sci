// Matched binary64 kernels. Arrays are reused through slices, not copied per call.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func add(x float64, s, e *float64) {
	y := x - *e
	t := *s + y
	*e = (t - *s) - y
	*s = t
}
func step(i int, a, b float64) float64 { u := a * b; return u / (float64(i) + u) }
func blocking(c int, a float64) float64 {
	b := 1.
	for i := 1; i <= c; i++ {
		b = step(i, a, b)
	}
	return b
}
func delay(c int, a, b float64) float64 { return float64(c) * b / ((float64(c) - a) + a*b) }
func staff(a float64) int {
	b := 1.
	for i := 1; i <= 201; i++ {
		b = step(i, a, b)
		if float64(i) > a && 1-delay(i, a, b) >= .8 {
			return i
		}
	}
	panic("staff budget exhausted")
}
func markov(i int, pi []float64) float64 {
	c := 1 + i%200
	k := c + 1 + i%27
	a := (float64(c) - .25) * .75
	lam := float64(c) * (.4 + float64(i%7)*.27)
	mu := 1.25
	clear(pi[:k+1])
	lo, hi := 0, k
	for lo < hi {
		mid := (lo + hi) / 2
		if lam > mu*float64(min(mid+1, c)) {
			lo = mid + 1
		} else {
			hi = mid
		}
	}
	pi[lo] = 1
	for j := lo; j > 0 && pi[j] != 0; j-- {
		pi[j-1] = pi[j] * (mu * float64(min(j, c)) / lam)
	}
	for j := lo; j < k && pi[j] != 0; j++ {
		pi[j+1] = pi[j] * (lam / (mu * float64(min(j+1, c))))
	}
	var z, ez, l, el, lq, eq, b, eb, t, et float64
	for j := 0; j <= k; j++ {
		add(pi[j], &z, &ez)
	}
	for j := 0; j <= k; j++ {
		pi[j] /= z
		add(float64(j)*pi[j], &l, &el)
		if j < c {
			add(float64(j)*pi[j], &b, &eb)
		} else {
			add(float64(j-c)*pi[j], &lq, &eq)
			add(pi[j], &t, &et)
		}
	}
	x := mu * (b + float64(c)*t)
	return blocking(c, a*.875) + delay(c, a, blocking(c, a)) + float64(staff(a)) + pi[k] + l + lq + l/x + lq/x + x
}
func network(i int) float64 {
	var s, d, q, r [16]float64
	var scale, x float64
	for j := 0; j < 16; j++ {
		s[j] = .6 + float64((i*17+j*13)%64)/64
		d[j] = s[j] * (1 + float64(j%3)*.25)
		scale = max(scale, d[j])
	}
	for j := range d {
		d[j] /= scale
	}
	for pop := 1; pop <= 200; pop++ {
		var total, e float64
		for j := range d {
			f := 1.
			if j%5 != 0 {
				f += q[j]
			}
			add(d[j]*f, &total, &e)
		}
		x = float64(pop) / total
		for j := range d {
			f := 1.
			if j%5 != 0 {
				f += q[j]
			}
			if pop == 200 {
				r[j] = s[j] * f
			}
			q[j] = x * (d[j] * f)
		}
	}
	return x/scale + q[i%16] + r[i%16]
}
func mass(v []float64, s float64) {
	for j := 17; j > 0; j-- {
		v[j] = s*v[j] + (1-s)*v[j-1]
	}
	v[0] *= s
}
func reliability(i int, tab, v, p []float64) float64 {
	clear(tab[:18])
	tab[0] = 1
	for j := 0; j < 48; j++ {
		p[j] = .5 + float64((i*13+j*17)%32)/64
		row := tab[18*(j+1) : 18*(j+2)]
		copy(row, tab[18*j:18*(j+1)])
		mass(row, p[j])
	}
	clear(v)
	v[0] = 1
	for _, x := range p {
		mass(v, x)
	}
	a := 0.
	for _, x := range v {
		a += x
	}
	clear(v)
	v[0] = 1
	for j := 47; j >= 0; j-- {
		b := 0.
		for h := 0; h < 18; h++ {
			b += tab[18*j+h] * v[17-h]
		}
		a += float64(j+1) * b
		mass(v, p[j])
	}
	return a
}
func survival(z float64) float64 { return .5 * math.Erfc(z*.7071067811865475244) }
func loss(z, p float64) float64 {
	if z > 40 {
		return 0
	}
	if z < -40 {
		return -z
	}
	pdf := .39894228040143267794 * math.Exp(-.5*z*z)
	if z < 8 {
		return pdf - z*p
	}
	u := 0.
	for i := 32; i > 0; i-- {
		u = float64(i) / (z + u)
	}
	return pdf * (u / (z + u))
}
func inventory(i int) float64 {
	d, order, h, p := float64(800+i%600), float64(25+i%31), 2+float64(i%4)*.25, float64(12+i%13)
	mean, sig := float64(100+i%40), 12+float64(i%19)*.5
	c := (p / h) * d
	b := 2 * (sig / c)
	sa, sb := math.Sqrt(((2*order)*h)/d)/p, math.Sqrt(b)
	lo, hi, z := -math.Sqrt(2*(math.Log(.7978845608028654)-math.Log(b))), 40., 0.
	for n := 0; n <= 64; n++ {
		z = .5 * (lo + hi)
		if z == lo || z == hi || n == 64 {
			break
		}
		t := survival(z)
		term := sb * math.Sqrt(max(0, loss(z, t)))
		top := max(sa, term)
		ratio := min(sa, term) / top
		if t > top*math.Sqrt(1+ratio*ratio) {
			lo = z
		} else {
			hi = z
		}
	}
	t := survival(z)
	shortage := sig * loss(z, t)
	return math.Sqrt((2*d/h)*(order+p*shortage)) + (mean + sig*z) + shortage + t
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	start := time.Now()
	sum := 0.
	switch os.Args[1] {
	case "markov":
		pi := make([]float64, 228)
		for i := 0; i < 10000; i++ {
			sum += markov(i, pi)
		}
	case "network":
		for i := 0; i < 200; i++ {
			sum += network(i)
		}
	case "design":
		tab, v, p := make([]float64, 49*18), make([]float64, 18), make([]float64, 48)
		for i := 0; i < 2000; i++ {
			sum += reliability(i, tab, v, p)
		}
		for i := 0; i < 10000; i++ {
			sum += inventory(i)
		}
	default:
		os.Exit(2)
	}
	fmt.Printf("CHECK %d %d\n", int64(sum*10000+.5), time.Since(start).Nanoseconds())
}
