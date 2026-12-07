// Matched binary64 benchmark kernels. Unsigned words give the same 32-bit LCG as the other arms.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const tau = 2 * math.Pi

var cuts = [...]float64{0, .25, .5, .75, .875, 1, 1.125, 1.25, 1.5, 1.75, 2, 2.4, 2.8, 3.2}
var depths = [...]float64{.25, 2, 12, 80, 1600, 100000}

type rule struct{ x, w [16]float64 }
type state struct{ k, c, cg, q, om float64 }

func gauss(n int) rule {
	var r rule
	for j := 0; j < n/2; j++ {
		x, d := math.Cos(.5*tau*(float64(j)+.75)/(float64(n)+.5)), 0.0
		for i := 0; i < 8; i++ {
			a, b := 1.0, x
			for k := 2; k <= n; k++ {
				a, b = b, (float64(2*k-1)*x*b-float64(k-1)*a)/float64(k)
			}
			d = float64(n) * (a - x*b) / (1 - x*x)
			x -= b / d
		}
		r.x[n/2-j-1], r.w[n/2-j-1] = x, 2/((1-x*x)*d*d)
	}
	return r
}
func solve(b float64) float64 {
	if b >= 20 {
		return b
	}
	s := math.Sqrt(b)
	q := math.Max(s, b)
	l, h := q, s+b
	for i := 0; i < 60; i++ {
		u := -math.Expm1(-2 * q)
		t := u / (2 - u)
		f := q*t - b
		if math.Abs(f) <= 5e-16*b {
			break
		}
		if f < 0 {
			l = q
		} else {
			h = q
		}
		x := q - f/(t+q*((1-t)*(1+t)))
		if x > l && x < h {
			q = x
		} else {
			q = .5 * (l + h)
		}
	}
	return q
}
func wave(period, d float64) state {
	om := tau / period
	q := solve(om * ((om / 9.81) * d))
	k := q / d
	c := om / k
	x, g := 2*q, 0.0
	if q <= 24 {
		g = (2 * x) * math.Exp(-x) / (-math.Expm1(-2 * x))
	}
	return state{k, c, c * (.5 * (1 + g)), q, om}
}
func mix(h uint64, v float64) uint64 { return (h*65599 + uint64(10000*(v+100)+.5)) % 1000000007 }
func rays(_ rule) uint64 {
	var h uint64
	for i := 0; i < 50000; i++ {
		t := 4 + .009*float64(i%947)
		d := depths[i%6] * (1 + .00025*float64(i%277))
		a := -.55 + .002*float64(i%550)
		x, y := wave(t, 200+float64(i%67)), wave(t, d)
		s := (math.Sin(a) / x.c) * y.c
		ct := math.Sqrt((1 - s) * (1 + s))
		h = mix(mix(mix(mix(h, y.k), y.cg), 2.4*(math.Sqrt(x.cg/y.cg)*math.Sqrt(math.Cos(a)/ct))), math.Atan2(s, ct))
	}
	return h
}
func shape(u, lg float64) float64 {
	if u > 3.2 {
		return 0
	}
	w, en := u*u, 1.0
	if lg != 0 && u > .25 {
		sigma := .09
		if u > 1 {
			sigma = .07
		}
		x := (1 - u) / (u * sigma)
		en = math.Exp(lg * math.Exp(-.5*(x*x)))
	}
	return math.Exp(-1.25*(w*w)) * en
}
func normNode(u, lg float64) float64 { return (u * (u * u)) * shape(u, lg) }
func area(gl rule, lg float64) float64 {
	if lg == 0 {
		return .2
	}
	sum := 0.0
	for k := 1; k < len(cuts); k++ {
		a := cuts[k-1]
		half := .5 * (cuts[k] - a)
		mid, local := a+half, 0.0
		for j := 0; j < 8; j++ {
			x := half * gl.x[j]
			local += gl.w[j] * (normNode(mid-x, lg) + normNode(mid+x, lg))
		}
		sum += half * local
	}
	return sum
}
func node(l, lg float64) [4]float64 {
	u := math.Exp(l)
	u2 := u * u
	z := shape(u, lg)
	z2 := z * u2
	return [4]float64{z2 * u2, z2 * u, z2, z}
}
func moments(gl rule, wp, lg, scale float64, h uint64) uint64 {
	edges := [...]float64{math.Log(wp) - math.Log(7), -1.3862943611198906, 0, math.Log(wp) - math.Log(.35)}
	var m [4]float64
	for p := 0; p < len(edges)-1; p++ {
		a := edges[p]
		step := (edges[p+1] - a) / 8
		half := .5 * step
		for i := 0; i < 8; i++ {
			mid := a + (float64(i)+.5)*step
			var sum [4]float64
			for j := 0; j < 8; j++ {
				x := half * gl.x[j]
				v, w := node(mid-x, lg), node(mid+x, lg)
				for k := 0; k < 4; k++ {
					sum[k] += gl.w[j] * (v[k] + w[k])
				}
			}
			for k := 0; k < 4; k++ {
				m[k] += half * sum[k]
			}
		}
	}
	for k, n := range [...]int{0, 1, 2, 4} {
		x := scale * m[k]
		for j := 0; j < n; j++ {
			x *= wp
		}
		h = mix(h, x)
	}
	return h
}
func seas(gl rule) uint64 {
	var h uint64
	for i := 0; i < 200; i++ {
		hs, wp, lg := 1.5+.013*float64(i), .75+.0025*float64(i%71), math.Log(1+.025*float64(i%101))
		a0 := .25 * hs
		scale, step := (a0*a0)/area(gl, lg), (7-.35)/256.0
		var a, om, k, phi [256]float64
		rng := uint32(77 + i)
		h = moments(gl, wp, lg, scale, h)
		for j := 0; j < 256; j++ {
			om[j] = .35 + step*(float64(j)+.5)
			k[j] = wave(tau/om[j], 17).k
			u := wp / om[j]
			u2 := u * u
			s := (scale / wp) * ((u * (u2 * u2)) * shape(u, lg))
			a[j] = math.Sqrt(2 * (step * s))
			rng = rng*1664525 + 1013904223
			phi[j] = 1.4629180792671596e-9 * float64(rng)
		}
		for t := 0; t < 128; t++ {
			y := 0.0
			for j := 0; j < 256; j++ {
				y += a[j] * math.Cos((om[j]*(float64(t)*.125)-k[j]*.75)+phi[j])
			}
			h = mix(h, y)
		}
	}
	return h
}
func force(s, q, den, speed, fi, fd float64) float64 {
	ch := math.Exp(-q*s) * (den * (1 + math.Exp((-2*(1-s))*q)))
	u := speed * ch
	return fd*(u*math.Abs(u)) + fi*ch
}
func pile(gl rule) uint64 {
	var h uint64
	y := wave(7.2, 12)
	den, u := .5*(1+(9.81/y.c)/y.om), 1.1*y.om
	cd, mass := ((.5*1025)*1.2)*1.4, (((.7853981633974483*1025)*1.9)*1.4)*1.4
	for i := 0; i < 5000; i++ {
		ph := tau * (float64(i) / 5000)
		speed, fi := u*math.Cos(ph), mass*((u*y.om)*math.Sin(ph))
		f, m := 0.0, 0.0
		for j := 0; j < 16; j++ {
			x := .5 * gl.x[j]
			s, t := .5-x, .5+x
			a, b := force(s, y.q, den, speed, fi, cd), force(t, y.q, den, speed, fi, cd)
			f += gl.w[j] * (a + b)
			m += gl.w[j] * ((1-s)*a + (1-t)*b)
		}
		h = mix(mix(h, 1e-5*((.5*f)*12)), 1e-5*(((.5*m)*12)*12))
	}
	return h
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	name := os.Args[1]
	f := map[string]func(rule) uint64{"rays": rays, "seas": seas, "pile": pile}[name]
	if f == nil {
		os.Exit(2)
	}
	n := 16
	if name == "pile" {
		n = 32
	}
	gl := gauss(n)
	warm := f(gl)
	start := time.Now()
	h := f(gl)
	ns := time.Since(start).Nanoseconds()
	if h != warm {
		os.Exit(1)
	}
	fmt.Printf("%s %d %d\n", name, ns, h)
}
