package main

import (
	"fmt"
	"math"
	"time"
)

const width = 256
const pixels = width * width
const rows = 256
const cols = 128
const size = 262144
const basis uint32 = 2166136261

func draw(s *uint64) float64 {
	*s = (*s*48271 + 1) % 2147483647
	return float64(int(*s%2048)-1024) / 2048
}
func check(x []float64, h uint32) uint32 {
	for _, v := range x {
		if !(math.Abs(v) < 2000) {
			panic("invalid lane")
		}
		q := int32(math.Abs(v)*1000000 + 0.5)
		if v < 0 {
			q = -q
		}
		h = (h ^ uint32(q)) * 16777619
	}
	return h
}
func norm(x, y float64) float64 {
	a, b := math.Abs(x), math.Abs(y)
	m := max(a, b)
	if m == 0 {
		return 0
	}
	q := min(a, b) / m
	return m * math.Sqrt(1+q*q)
}
func adj(p []float64, i int) float64 {
	l, u := 0.0, 0.0
	if i%width != 0 {
		l = p[i-1]
	}
	if i >= width {
		u = p[pixels+i-width]
	}
	return (l + u) - (p[i] + p[pixels+i])
}
func rof() uint32 {
	const tau, lambda, shrink = 0.35, 0.13, 0.9999999999999991
	y, u, b, p := make([]float64, pixels), make([]float64, pixels), make([]float64, pixels), make([]float64, 2*pixels)
	s := uint64(501)
	for i := range y {
		v := 0.5 * draw(&s)
		if i%width >= 128 {
			v += 1
		}
		y[i], u[i], b[i] = v, v, v
	}
	for j := 0; j < 80; j++ {
		for i := range y {
			a, q := 0.0, 0.0
			if i%width != width-1 {
				a = p[i] + tau*(b[i+1]-b[i])
			}
			if i+width < pixels {
				q = p[i+pixels] + tau*(b[i+width]-b[i])
			}
			k := 1.0
			if r2, rad := a*a+q*q, shrink*lambda; r2 > rad*rad {
				k = rad / math.Sqrt(r2)
			}
			p[i], p[i+pixels] = k*a, k*q
		}
		for i := range y {
			x := u[i] + (tau/1.35)*((y[i]-u[i])-adj(p, i))
			b[i] = x + (x - u[i])
			u[i] = x
		}
	}
	sum, c := 0.0, 0.0
	for i := range y {
		a, b := 0.0, 0.0
		if i%width != width-1 {
			a = u[i+1] - u[i]
		}
		if i+width < pixels {
			b = u[i+width] - u[i]
		}
		t, d, e := lambda*norm(a, b), a*p[i]+b*p[pixels+i], (u[i]-y[i])+adj(p, i)
		v := 0.5*(e*e) + (max(0.0, t-d) + 3.552713678800501e-15*t) - c
		x := sum + v
		c = (x - sum) - v
		sum = x
	}
	if !(sum >= 0 && sum < math.Inf(1)) {
		panic("ROF gap")
	}
	return check(u, basis)
}
func dot(a, b []float64) float64 {
	s := 0.0
	for i, v := range a {
		s += v * b[i]
	}
	return s
}
func grad(a, at, x, b, g []float64) {
	var e [rows]float64
	for i := range e {
		e[i] = dot(a[i*cols:(i+1)*cols], x) - b[i]
	}
	for j := range g {
		g[j] = dot(at[j*rows:(j+1)*rows], e[:])
	}
}
func soft(x, t float64) float64 {
	v := max(0.0, math.Abs(x)-t)
	if x < 0 {
		return -v
	}
	return v
}
func lasso() uint32 {
	var a, at [rows * cols]float64
	var b, ad [rows]float64
	var x, y, g, z, d [cols]float64
	s := uint64(313)
	for i := range b {
		for j := range x {
			v := draw(&s) / 16
			if i == j {
				v += 0.25 + float64(j%16)/8
			}
			a[i*cols+j], at[j*rows+i] = v, v
		}
	}
	for i := range b {
		b[i] = draw(&s)
	}
	divisor := 0.0
	for _, v := range a {
		divisor = max(divisor, math.Abs(v))
	}
	for i := range a {
		a[i] /= divisor
		at[i] /= divisor
	}
	for i := range b {
		b[i] /= divisor
	}
	penalty := (0.01 / divisor) / divisor
	grad(a[:], at[:], x[:], b[:], g[:])
	step, scale, theta := 0.0, penalty, 1.0
	for j := range x {
		v := at[j*rows : (j+1)*rows]
		step = max(step, dot(v, v))
		scale = max(scale, math.Abs(g[j]))
	}
	step = 1 / step
	for k := 0; k < 120; k++ {
		grad(a[:], at[:], y[:], b[:], g[:])
		for {
			for j := range x {
				z[j] = soft(y[j]-step*g[j], step*penalty)
				d[j] = z[j] - y[j]
			}
			for i := range ad {
				ad[i] = dot(a[i*cols:(i+1)*cols], d[:])
			}
			if step*dot(ad[:], ad[:]) <= 1.000000000000002*dot(d[:], d[:]) {
				break
			}
			step *= 0.5
		}
		rst := 0.0
		for j := range x {
			rst += (y[j] - z[j]) * (z[j] - x[j])
		}
		next, beta := 1.0, 0.0
		if rst <= 0 {
			next = 0.5 * (1 + math.Sqrt(1+4*(theta*theta)))
			beta = (theta - 1) / next
		}
		for j := range x {
			y[j] = z[j] + beta*(z[j]-x[j])
			x[j] = z[j]
		}
		theta = next
	}
	grad(a[:], at[:], x[:], b[:], g[:])
	r := 0.0
	for j := range x {
		r = max(r, math.Abs(x[j]-soft(x[j]-step*g[j], step*penalty)))
	}
	if !(r/step/scale < math.Inf(1)) {
		panic("FISTA residual")
	}
	return check(x[:], basis)
}
func tv(y, x []float64, l float64) {
	start, k, km, kp := 0, 0, 0, 0
	lo, hi, um, up := y[0]-l, y[0]+l, l, -l
	for {
		take := 0
		if k == len(y)-1 {
			if um < 0 {
				take = -1
			} else if up > 0 {
				take = 1
			} else {
				v := lo + um/float64(k-start+1)
				for i := start; i <= k; i++ {
					x[i] = v
				}
				return
			}
		} else {
			a, b := um+(y[k+1]-lo), up+(y[k+1]-hi)
			if a < -l {
				take = -1
			} else if b > l {
				take = 1
			} else {
				k++
				um, up = a, b
				if a >= l {
					km = k
					lo += (a - l) / float64(k-start+1)
					um = l
				}
				if b <= -l {
					kp = k
					hi += (b + l) / float64(k-start+1)
					up = -l
				}
			}
		}
		if take != 0 {
			end, v := km, lo
			if take > 0 {
				end, v = kp, hi
			}
			for i := start; i <= end; i++ {
				x[i] = v
			}
			start = end + 1
			k, km, kp = start, start, start
			um, up = l, -l
			if take < 0 {
				lo, hi = y[k], y[k]+(l+l)
			} else {
				lo, hi = y[k]-(l+l), y[k]
			}
		}
	}
}
func sift(a []float64, i, n int, v float64) {
	for l := 2*i + 1; l < n; l = 2*i + 1 {
		j := l
		if l+1 < n && a[l+1] > a[l] {
			j = l + 1
		}
		if a[j] <= v {
			break
		}
		a[i] = a[j]
		i = j
	}
	a[i] = v
}
func simplex(y, x []float64, r float64) {
	n, top := len(y), y[0]
	for _, v := range y {
		top = max(top, v)
	}
	for i, v := range y {
		x[i] = min(r, top-v) / r
	}
	for i := n/2 - 1; i >= 0; i-- {
		sift(x, i, n, x[i])
	}
	for i := n - 1; i > 0; i-- {
		v := x[i]
		x[i] = x[0]
		sift(x, 0, i, v)
	}
	prev, spent, c, delta := 0.0, 0.0, 0.0, 0.0
	for i := 1; i <= n; i++ {
		delta = ((1 - spent) + c) / float64(i)
		if i == n || x[i]-prev >= delta {
			break
		}
		v := float64(i)*(x[i]-prev) - c
		s := spent + v
		c = (s - spent) - v
		spent, prev = s, x[i]
	}
	for pass := 0; pass < 2; pass++ {
		sum, active := 0.0, 0
		c = 0.0
		for i, v := range y {
			x[i] = r * max(0.0, (prev-(top-v)/r)+delta)
			if x[i] > 0 {
				active++
			}
			w := x[i]/r - c
			t := sum + w
			c = (t - sum) - w
			sum = t
		}
		residual := (1 - sum) + c
		if pass == 0 && active > 0 && math.Abs(residual) > 1e-14 {
			delta += residual / float64(active)
		} else {
			if !(math.Abs(residual) < 1e-13) {
				panic("simplex mass")
			}
			break
		}
	}
}
func chains() uint32 {
	y, x := make([]float64, size), make([]float64, size)
	s := uint64(711)
	for i := range y {
		y[i] = draw(&s)
		if i%1024 >= 512 {
			y[i] += 0.5
		}
	}
	tv(y, x, 0.09)
	h := check(x, basis)
	simplex(y, x, 32768)
	return check(x, h)
}
func main() {
	t0 := time.Now()
	a := rof()
	t1 := time.Now()
	b := lasso()
	t2 := time.Now()
	c := chains()
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c)
}
