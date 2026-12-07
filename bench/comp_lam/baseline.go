package main

import (
	"fmt"
	"math"
	"time"
)

func sq(x float64) float64 { return x * x }

// Diagonally equilibrated Cholesky and two triangular solves on small workspaces.
func solve(a, b []float64) {
	var s [6]float64
	var l [36]float64
	for i := range s {
		s[i] = math.Sqrt(a[7*i])
	}
	for i := 0; i < 6; i++ {
		for j := 0; j <= i; j++ {
			x := a[6*i+j] / s[i] / s[j]
			if i == j {
				x = 1
			}
			for k := 0; k < j; k++ {
				x -= l[6*i+k] * l[6*j+k]
			}
			if i == j {
				l[6*i+j] = math.Sqrt(x)
			} else {
				l[6*i+j] = x / l[7*j]
			}
		}
	}
	for i := 0; i < 6; i++ {
		x := b[i] / s[i]
		for j := 0; j < i; j++ {
			x -= l[6*i+j] * b[j]
		}
		b[i] = x / l[7*i]
	}
	for i := 5; i >= 0; i-- {
		x := b[i]
		for j := i + 1; j < 6; j++ {
			x -= l[6*j+i] * b[j]
		}
		b[i] = x / l[7*i]
	}
	for i := range b {
		b[i] /= s[i]
	}
}

func root(a, b float64) float64 {
	h := .5 * b
	d := math.Sqrt(sq(h) + a)
	if h < 0 {
		return (d - h) / a
	}
	return 1 / (d + h)
}

func laminate(i int) float64 {
	index := [9]int{0, 2, 4, 2, 1, 5, 4, 5, 3}
	e := 12 + .01*float64(i%23)
	d := 1 - .04*3/e
	q1, q2, g := e/d, 3/d, 1.1
	q12 := .2 * q2
	u, v := q1-q12-2*g, q2-q12-2*g
	var pack [18]float64
	var ct, st [8]float64
	for j := range ct {
		th := .08*float64(j-3) + .002*float64(i%37)
		c, s := math.Cos(th), math.Sin(th)
		ct[j], st[j] = c, s
		x, y, z := sq(c), sq(s), c*s
		w, mid := (u+v)*sq(z), (float64(j)-7.5)*.05
		q := [6]float64{q1*x + q2*y - w, q1*y + q2*x - w, q12 + w, g + w, z * (u*x - v*y), z * (u*y - v*x)}
		for k := range q {
			pack[k] += .1 * q[k]
			pack[12+k] += .1 * (sq(mid) + sq(.05)/12) * q[k]
		}
	}
	var a [36]float64
	for j := 0; j < 6; j++ {
		for k := 0; k < 6; k++ {
			a[6*j+k] = pack[6*(j/3+k/3)+index[3*(j%3)+(k%3)]]
		}
	}
	th := .025 * float64(i%65)
	c, s := math.Cos(th), math.Sin(th)
	b := [6]float64{sq(c), sq(s), c * s, 0, 0, 0}
	solve(a[:], b[:])
	wu, hh := 1e100, 1e100
	for j := 0; j < 16; j++ {
		k := j
		if k >= 8 {
			k = 15 - k
		}
		x, y, z := sq(ct[k]), sq(st[k]), ct[k]*st[k]
		e1, e2 := x*b[0]+y*b[1]+z*b[2], y*b[0]+x*b[1]-z*b[2]
		s1, s2 := q1*e1+q12*e2, q12*e1+q2*e2
		tau := g * (2*z*(b[1]-b[0]) + (x-y)*b[2]) / 3
		a0, b0 := s1/math.Sqrt(80), s2/math.Sqrt(35)
		tw := root(sq(a0)+sq(b0)-.8*a0*b0+sq(tau), -.025*s1+(2.0/35)*s2)
		ft := -s1 / 8
		if s1 >= 0 {
			ft = math.Sqrt(sq(s1/10) + sq(tau))
		}
		var mc float64
		if s2 < 0 {
			mc = root(sq(s2/4)+sq(tau), (sq(7.0/4)-1)*(s2/7))
		} else {
			mc = 1 / math.Sqrt(sq(s2/5)+sq(tau))
		}
		if ft > 0 {
			mc = math.Min(1/ft, mc)
		}
		wu, hh = math.Min(wu, tw), math.Min(hh, mc)
	}
	return a[0] + a[21] + (wu + hh)
}

func plate(i int) float64 {
	a, b := 1+.013*float64(i%23), 1+.009*float64(i%17)
	d1, d2, q := 1+.03*float64(i%13), .8+.02*float64(i%11), 1+.01*float64(i%31)
	w, mx, my, mxy, cr := 0.0, 0.0, 0.0, 0.0, 1e100
	for m := 1; m <= 25; m++ {
		u := math.Pi * float64(m)
		kx := u / a
		x, sx, cx := sq(kx), math.Sin(u*.41), math.Cos(u*.41)
		for n := 1; n <= 25; n++ {
			v := math.Pi * float64(n)
			ky := v / b
			y := sq(ky)
			k := d1*sq(x) + 1.68*x*y + d2*sq(y)
			cr = math.Min(cr, k/(x+.2*y))
			if m%2 != 0 && n%2 != 0 {
				g := ((q * (4 / u)) * (4 / v)) / k
				t := g * sx * math.Sin(v*.37)
				w += t
				mx += (d1*x + .22*y) * t
				my += (.22*x + d2*y) * t
				mxy -= .62 * g * kx * ky * cx * math.Cos(v*.37)
			}
		}
	}
	return (w + .001*(mx+my+mxy)) + .01*cr
}

var nodes = [...]float64{.9956571630258081, .9739065285171717, .9301574913557082, .8650633666889845,
	.7808177265864169, .6794095682990244, .5627571346686047, .4333953941292472, .2943928627014602, .1488743389816312}
var weights = [...]float64{.011694638867371874, .03255816230796473, .054755896574352, .07503967481091995,
	.09312545458369761, .10938715880229764, .12349197626206585, .13470921731147333, .14277593857706008, .1477391049013385}
var gauss = [...]float64{.06667134430868814, .1494513491505806, .21908636251598204, .26926671930999635, .29552422471475287}

func density(x, load float64, kind int) float64 {
	u := 1 - x
	var g float64
	if kind%2 == 0 {
		g = (2 + x) * (.886 + x*(4.64+x*(-13.32+x*(14.72-5.6*x)))) / (u * math.Sqrt(u))
	} else {
		g = 3 * math.Sqrt(x) * (1.99 - x*u*(2.15+x*(-3.93+2.7*x))) / ((2 + 4*x) * u * math.Sqrt(u))
	}
	k := load * g
	num := 1.0
	if kind >= 2 {
		num = .82 * (45 - k)
	}
	return num / (1e-8 * math.Pow(.82*k, 2.7))
}

func fracture(i int) float64 {
	a := .27 + .001*float64(i%31)
	b, load := a+.07+.001*float64(i%17), 1.8+.03*float64(i%19)
	mid, h := (a+b)*.5, (b-a)*.5
	k, g := .1494455540029169*density(mid, load, i%4), 0.0
	for j, n := range nodes {
		t := h * n
		y := density(mid-t, load, i%4) + density(mid+t, load, i%4)
		k += weights[j] * y
		if j%2 != 0 {
			g += gauss[j/2] * y
		}
	}
	if math.Abs(k-g) > 1.2e-14*k {
		panic("quadrature exceeded one panel")
	}
	return (h * k) * 1e-7
}

func sweep(fn func(int) float64, n int) int64 {
	var sum int64
	for i := 0; i < n; i++ {
		sum += int64(1e7*fn(i) + .123456789)
	}
	return sum
}

func main() {
	work := [3]func(int) float64{laminate, plate, fracture}
	n := [3]int{5000, 400, 10000}
	var ns, sum [3]int64
	for j, fn := range work {
		warm := sweep(fn, n[j])
		start := time.Now()
		sum[j] = sweep(fn, n[j])
		ns[j] = time.Since(start).Nanoseconds()
		if warm != sum[j] {
			panic("unstable checksum")
		}
	}
	fmt.Println(ns[0], ns[1], ns[2], sum[0], sum[1], sum[2])
}
