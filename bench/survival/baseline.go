// Native Go arm. Uses flat float64 slices and stable packed-index merging.
package main

import (
	"fmt"
	"math"
	"time"
)

type data struct {
	n, p int
	t, x []float64
	e, g []int
}

func hash(i int, salt uint32) uint32 {
	x := uint32(i)*1664525 + salt*1013904223
	x = (x ^ (x >> 16)) * 1664525
	return x ^ (x >> 13)
}
func fixture(n, p, kind int) data {
	d := data{n, p, make([]float64, n), make([]float64, n*p), make([]int, n), make([]int, n)}
	for i := 0; i < n; i++ {
		switch kind {
		case 0:
			d.t[i] = 1 + float64(hash(i, 1)%32768)
		case 1:
			d.t[i] = 1 + float64(hash(i, 1)%6250)
		default:
			d.t[i] = 1 + float64(hash(i, 7)%10000)/1000
		}
		if hash(i, 2)%5 < 3 {
			d.e[i] = 1
		}
		d.g[i] = int(hash(i, 3) % 2)
	}
	for i := range d.x {
		d.x[i] = float64(int(hash(i, 4)%2048)-1024) / 1024
	}
	return d
}
func order(t []float64) []int {
	n := len(t)
	a, b := make([]int, n), make([]int, n)
	for i := range a {
		a[i] = i
	}
	for w := 1; w < n; w *= 2 {
		for k := 0; k < n; k += 2 * w {
			m, end := min(k+w, n), min(k+2*w, n)
			i, j := k, m
			for l := k; l < end; l++ {
				if i < m && (j == end || t[a[i]] <= t[a[j]]) {
					b[l] = a[i]
					i++
				} else {
					b[l] = a[j]
					j++
				}
			}
		}
		a, b = b, a
	}
	return a
}
func tieEnd(d data, o []int, i int) int {
	k := d.t[o[i]]
	i++
	for i < d.n && d.t[o[i]] == k {
		i++
	}
	return i
}
func tieStart(d data, o []int, i int) int {
	i--
	k := d.t[o[i]]
	for i > 0 && d.t[o[i-1]] == k {
		i--
	}
	return i
}
func curve(d data) float64 {
	o := order(d.t)
	s, v, sum, nr := 1., 0., 0., 0
	for i := 0; i < d.n; {
		end := tieEnd(d, o, i)
		for _, id := range o[i:end] {
			if d.e[id] > 0 {
				nr++
				break
			}
		}
		i = end
	}
	table := make([]float64, nr*7)
	row := 0
	for i := 0; i < d.n; {
		end := tieEnd(d, o, i)
		de := 0
		for _, k := range o[i:end] {
			de += d.e[k]
		}
		if de > 0 {
			n, ev := float64(d.n-i), float64(de)
			f := ev / n
			s *= 1 - f
			if ev == n {
				v = 0
			} else {
				v += f / (n - ev)
			}
			lo, hi := s, s
			if s > 0 && s < 1 {
				ls := -math.Log(s)
				z, w := math.Log(ls), 1.959963984540054*math.Sqrt(v)/ls
				lo = math.Exp(-math.Exp(z + w))
				hi = math.Exp(-math.Exp(z - w))
			}
			k := 7 * row
			row++
			table[k], table[k+1], table[k+2], table[k+3], table[k+4], table[k+5], table[k+6] = d.t[o[i]], n, ev, s, s*s*v, lo, hi
		}
		i = end
	}
	for i := 0; i < row*7; i += 7 {
		sum += table[i+3] + table[i+4] + table[i+5] + table[i+6]
	}
	return sum / float64(nr)
}
func logrank(d data) float64 {
	o := order(d.t)
	r := 0
	for _, g := range d.g {
		r += 1 - g
	}
	u, v := 0., 0.
	for i := 0; i < d.n; {
		end := tieEnd(d, o, i)
		de, d0, r0 := 0, 0, 0
		for _, k := range o[i:end] {
			de += d.e[k]
			g := 1 - d.g[k]
			r0 += g
			d0 += d.e[k] * g
		}
		n, ev := float64(d.n-i), float64(de)
		if de > 0 && ev < n {
			f := float64(r) / n
			u += float64(d0) - f*ev
			v += (ev * ((n - ev) / (n - 1))) * (f * (1 - f))
		}
		r -= r0
		i = end
	}
	stat := u * u / v
	return stat + math.Erfc(math.Sqrt(stat*.5))
}
func step(b, g, h []float64) {
	p := len(b)
	var l [14 * 14]float64
	var u, v [14]float64
	for i := 0; i < p; i++ {
		for j := 0; j <= i; j++ {
			s := h[i*p+j]
			for k := 0; k < j; k++ {
				s -= l[i*p+k] * l[j*p+k]
			}
			if i == j {
				if !(s > 0) {
					panic("indefinite Hessian")
				}
				l[i*p+j] = math.Sqrt(s)
			} else {
				l[i*p+j] = s / l[j*p+j]
			}
		}
	}
	for i := 0; i < p; i++ {
		z := g[i]
		for j := 0; j < i; j++ {
			z -= l[i*p+j] * u[j]
		}
		u[i] = z / l[i*p+i]
	}
	for i := p - 1; i >= 0; i-- {
		z := u[i]
		for j := i + 1; j < p; j++ {
			z -= l[j*p+i] * v[j]
		}
		v[i] = z / l[i*p+i]
		b[i] += v[i]
	}
}
func dot(x, b []float64, s float64) float64 {
	for i, v := range x {
		s += v * b[i]
	}
	return s
}
func moment(a, x []float64, w float64) {
	p := len(x)
	a[0] += w
	for i, xi := range x {
		z := w * xi
		a[1+i] += z
		for j, xj := range x[:i+1] {
			a[1+p+i*p+j] += z * xj
		}
	}
}
func sum(b []float64, a float64) float64 {
	for i, x := range b {
		a += float64(i+1) * x
	}
	return a
}
func finite(x float64) {
	if math.IsNaN(x) || math.IsInf(x, 0) {
		panic("non-finite benchmark result")
	}
}
func cox(d data) float64 {
	o, p := order(d.t), d.p
	lanes := 1 + p + p*p
	b, eta, death := make([]float64, p), make([]float64, d.n), make([]float64, lanes)
	for it := 0; it < 10; it++ {
		g, h, risk, ll := make([]float64, p), make([]float64, p*p), make([]float64, lanes), 0.
		for i := range eta {
			eta[i] = dot(d.x[i*p:(i+1)*p], b, 0)
		}
		shift := eta[o[d.n-1]]
		for end := d.n; end > 0; {
			beg := tieStart(d, o, end)
			clear(death)
			de, s := 0, shift
			for _, i := range o[beg:end] {
				s = max(s, eta[i])
			}
			if s != shift {
				w := math.Exp(shift - s)
				for j := range risk {
					risk[j] *= w
				}
				shift = s
			}
			for _, id := range o[beg:end] {
				x := d.x[id*p : (id+1)*p]
				w := math.Exp(eta[id] - s)
				if d.e[id] > 0 {
					moment(death, x, w)
					de++
					ll += eta[id] - s
					for j, u := range x {
						g[j] += u
					}
				} else {
					moment(risk, x, w)
				}
			}
			for k := 0; k < de; k++ {
				f := float64(de-k) / float64(de)
				den := risk[0] + f*death[0]
				ll -= math.Log(den)
				for i := 0; i < p; i++ {
					x := (risk[1+i] + f*death[1+i]) / den
					g[i] -= x
					for j := 0; j <= i; j++ {
						ix := 1 + p + i*p + j
						h[i*p+j] += (risk[ix]+f*death[ix])/den - x*((risk[1+j]+f*death[1+j])/den)
					}
				}
			}
			for j, u := range death {
				risk[j] += u
			}
			end = beg
		}
		for j, u := range b {
			ll -= .25 * u * u
			g[j] -= .5 * u
			h[j*p+j] += .5
		}
		finite(ll)
		step(b, g, h)
	}
	return sum(b, 0)
}
func insert(f []int, k int) {
	for ; k < len(f); k += k & -k {
		f[k]++
	}
}
func count(f []int, k int) int {
	a := 0
	for ; k != 0; k &= k - 1 {
		a += f[k]
	}
	return a
}
func concordance(d data, s []float64) float64 {
	o := order(s)
	k := 0
	r := make([]int, d.n)
	for i, id := range o {
		if i == 0 || s[id] != s[o[i-1]] {
			k++
		}
		r[id] = k
	}
	o = order(d.t)
	f := make([]int, k+1)
	y, a, later := int64(0), int64(0), 0
	for end := d.n; end > 0; {
		beg := tieStart(d, o, end)
		de := 0
		for _, id := range o[beg:end] {
			if d.e[id] == 0 {
				insert(f, r[id])
				later++
			}
		}
		for _, id := range o[beg:end] {
			if d.e[id] > 0 {
				y += int64(count(f, r[id]) + count(f, r[id]-1))
				de++
			}
		}
		a += int64(de) * int64(later)
		later += de
		for _, id := range o[beg:end] {
			if d.e[id] > 0 {
				insert(f, r[id])
			}
		}
		end = beg
	}
	return float64(y) / (2 * float64(a))
}
func lane(x []float64, k, last int) float64 {
	if k == 0 {
		return 1
	}
	if k == last {
		return 0
	}
	return x[k-1]
}
func aft(d data) float64 {
	p, q := d.p, d.p+2
	y, b := make([]float64, d.n), make([]float64, q)
	mu, v := 0., 0.
	for i, t := range d.t {
		y[i] = math.Log(t)
		mu += y[i]
	}
	mu /= float64(d.n)
	for _, z := range y {
		w := z - mu
		v += w * w
	}
	b[0] = mu + .4
	b[q-1] = math.Log(max(.25, math.Sqrt(v/float64(d.n))))
	for it := 0; it < 10; it++ {
		g, h, r, ll := make([]float64, q), make([]float64, q*q), math.Exp(-b[q-1]), 0.
		for i, yi := range y {
			x := d.x[i*p : (i+1)*p]
			z := (yi - dot(x, b[1:], b[0])) * r
			e, w := float64(d.e[i]), math.Exp(z)
			u := e - w
			f := u - w*z
			mm, ml, ss := r*w*r, -r*f, -z*f
			ll += e*z - w - e*(b[q-1]+yi)
			for j := 0; j < q; j++ {
				xj := lane(x, j, q-1)
				if j == q-1 {
					g[j] += -z*u - e
				} else {
					g[j] += -r * u * xj
				}
				for k := 0; k <= j; k++ {
					xk := lane(x, k, q-1)
					var v float64
					if j == q-1 {
						if k == q-1 {
							v = ss
						} else {
							v = ml * xk
						}
					} else if k == q-1 {
						v = ml * xj
					} else {
						v = mm * (xj * xk)
					}
					h[j*q+k] += v
				}
			}
		}
		finite(ll)
		step(b, g, h)
	}
	for i := range y {
		y[i] = -dot(d.x[i*p:(i+1)*p], b[1:], b[0])
	}
	return sum(b, concordance(d, y))
}
func quant(x float64) int64 { finite(x); return int64(math.Floor(1e8*x + .5)) }
func main() {
	a, b, c := fixture(200000, 0, 0), fixture(50000, 12, 1), fixture(50000, 8, 2)
	t := time.Now()
	v := curve(a) + logrank(a)
	k := time.Since(t).Nanoseconds()
	u := cox(b)
	x := time.Since(t).Nanoseconds()
	z := aft(c)
	y := time.Since(t).Nanoseconds()
	fmt.Println(k, x-k, y-x, quant(v), quant(u), quant(z))
}
