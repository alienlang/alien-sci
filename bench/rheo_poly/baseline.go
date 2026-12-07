package main

import (
	"fmt"
	"math"
	"time"
)

type State struct{ x, y, z, s float64 }
type Pair struct{ a, b float64 }

func isfinite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }

func langevin(z float64) float64 {
	if z < 0.6 {
		q := z * z
		u := -2.3411706819824882e-12 + q*2.3721017400233653e-13
		v := -2.2805151204592183e-10 + q*(2.3106432599002624e-11+q*u)
		a := -2.2214608789979678e-8 + q*(2.2507846516808994e-9+q*v)
		b := -0.0000021644042808063972 + q*(0.00000021925947851873778+q*a)
		c := -0.00021164021164021165 + q*(0.000021377799155576934+q*b)
		d := -0.022222222222222223 + q*(0.0021164021164021165+q*c)
		return z * (0.33333333333333333 + q*d)
	}
	if z < 2.0 {
		q := z * z
		den := 25.0
		for i := 0; i < 11; i++ {
			den = float64((23 - 2*i)) + q/den
		}
		return z / den
	}
	if z >= 22.0 {
		return 1.0 - 1.0/z
	}
	x := -2.0 * z
	e := math.Exp(x)
	return (1.0 - 1.0/z) + 2.0*e/(-math.Expm1(x))
}

func inverse(r float64) float64 {
	gap := 1.0 - r
	lo := 3.0 * r
	if r < 1e-8 {
		return lo
	}
	if r >= 0.9545454545454546 {
		return 1.0 / gap
	}
	hi := lo / gap
	z := r * (3.0 - r*r) / (gap * (1.0 + r))
	for i := 0; i <= 80; i++ {
		err := langevin(z) - r
		if err == 0.0 || i == 80 {
			return z
		}
		if err < 0.0 {
			lo = z
		} else {
			hi = z
		}
		q := z * z
		var d float64
		if z < 0.6 {
			d = 0.33333333333333333 + q*(-0.06666666666666667+q*0.010582010582010582)
		} else {
			e := math.Exp(-2.0 * z)
			v := 1.0 - e
			d = 1.0/q - 4.0*e/(v*v)
		}
		p := z - err/d
		n := (func() float64 {
			if p > lo && p < hi {
				return p
			}
			return lo + 0.5*(hi-lo)
		})()
		if (p == z || n == lo) || n == hi {
			return z
		}
		z = n
	}
	panic("rheology baseline rejected fixture")
}

func saos(w float64, tube int) Pair {
	g := 0.0
	l := 0.0
	for p := 128; p > 0; p-- {
		j := float64((func() int {
			if tube != 0 {
				return 2*p - 1
			}
			return p
		})())
		q := j * j
		tau := (func() float64 {
			if tube != 0 {
				return 1.4 / q
			}
			return 1.1 / (9.869604401089358 * q)
		})()
		weight := (func() float64 {
			if tube != 0 {
				return (0.8105694691387022 * 2.3) / q
			}
			return 1.5
		})()
		x := w * tau
		z := (func() float64 {
			if x <= 1.0 {
				return x
			}
			return 1.0 / x
		})()
		den := 1.0 + z*z
		g += weight * (((func() float64 {
			if x <= 1.0 {
				return z * z
			}
			return 1.0
		})()) / den)
		l += weight * (z / den)
	}
	return Pair{g, l}
}

func chains(count int) float64 {
	sum := 0.0
	for i := 0; i < count; i++ {
		w := 0.05 + 0.00390625*float64(((i*37)&1023))
		r := 0.01 + 0.000953125*float64(((i*11)&1023))
		a := saos(w, 0)
		b := saos(w, 1)
		sum += ((inverse(r) + a.a) + 3.0*a.b) + (5.0*b.a + 7.0*b.b)
	}
	return sum
}

func law(q float64) Pair {
	y := 0.9 * q
	d := 1.0 + y*y
	e := (8.0 - 0.7) / math.Sqrt(math.Sqrt(d))
	return Pair{q * (0.7 + e), 0.7 + e*(0.5+0.5/d)}
}

func gamma_wall(target float64) float64 {
	q := target / 8.0
	lo := 0.0
	hi := 0.0
	for i := 0; i < 96; i++ {
		v := law(q)
		e := v.a - target
		if math.Abs(e) <= 2e-15*target {
			return q
		}
		if e < 0.0 {
			lo = q
		} else {
			hi = q
		}
		p := q - e/v.b
		q = (func() float64 {
			if p > lo && (hi == 0.0 || p < hi) {
				return p
			}
			return ((func() float64 {
				if hi == 0.0 {
					return lo * 4.0
				}
				return lo + 0.5*(hi-lo)
			})())
		})()
	}
	panic("rheology baseline rejected fixture")
}

func integrand(s float64, w float64, tau float64) float64 {
	v := law(s * w)
	u := v.a / tau
	return (s * (u * u)) * (v.b * (w / tau))
}

func node(w float64, tau float64, mid float64, half float64, x float64, weight float64) float64 {
	d := half * x
	return weight * (integrand(mid-d, w, tau) + integrand(mid+d, w, tau))
}

func gauss(w float64, tau float64, a float64, b float64) float64 {
	h := 0.5 * (b - a)
	m := a + h
	p := node(w, tau, m, h, 0.1834346424956498, 0.3626837833783620)
	q := node(w, tau, m, h, 0.5255324099163290, 0.3137066458778873)
	s := node(w, tau, m, h, 0.7966664774136267, 0.2223810344533745)
	u := node(w, tau, m, h, 0.9602898564975363, 0.1012285362903763)
	return h * ((p + q) + (s + u))
}

func quad(w float64, tau float64, a float64, b float64, old float64, tol float64, depth int) float64 {
	mid := 0.5 * (a + b)
	u := gauss(w, tau, a, mid)
	v := gauss(w, tau, mid, b)
	sum := u + v
	if math.Abs(sum-old) <= tol {
		return sum
	}
	if depth == 0 {
		panic("rheology baseline rejected fixture")
	}
	return quad(w, tau, a, mid, u, 0.5*tol, depth-1) + quad(w, tau, mid, b, v, 0.5*tol, depth-1)
}

func cy_integral(w float64, tw float64) float64 {
	knee := (1.0 / 0.9) / w
	rel := 1.5e-14
	g := gauss(w, tw, 0.0, 1.0)
	if !(knee > 0.0 && knee < 0.015625) {
		return quad(w, tw, 0.0, 1.0, g, rel*g, 16)
	}
	a := 0.0
	sum := 0.0
	floor := (rel * 0.0009765625) * g
	for j := 0; j < 384; j++ {
		if a >= 1.0 {
			return sum
		}
		next := (func() float64 {
			if a < knee {
				return knee
			}
			return 8.0 * a
		})()
		b := (func() float64 {
			if next < 1.0 {
				return next
			}
			return 1.0
		})()
		q := gauss(w, tw, a, b)
		tol := rel * q
		sum += quad(w, tw, a, b, q, (func() float64 {
			if tol > floor {
				return tol
			}
			return floor
		})(), 16)
		a = b
	}
	panic("rheology baseline rejected fixture")
}

func flux(tw float64, hb int) Pair {
	if hb != 0 {
		if tw <= 0.7 {
			return Pair{0.0, 0.0}
		}
		x := (tw - 0.7) / 1.1
		w := x * x
		a := 0.7 / tw
		d := (tw - 0.7) / tw
		v := d * ((a*a/3.0 + (2.0*a)*(d/4.0)) + d*d/5.0)
		return Pair{w, w * v}
	}
	w := gamma_wall(tw)
	return Pair{w, w * cy_integral(w, tw)}
}

func pressure(goal float64, hb int) float64 {
	y := (func() float64 {
		if hb != 0 {
			return 0.7
		}
		return 0.0
	})()
	w := goal * 4.0
	x := (func() float64 {
		if hb != 0 {
			return 1.1 * math.Sqrt(w)
		}
		return 8.0 * w
	})()
	lo := 0.0
	hi := 0.0
	if hb != 0 {
		first := 0.7000000000000001
		if flux(first, hb).b >= goal {
			return first
		}
		lo = first - y
		if x < lo {
			x = lo
		}
	}
	if !(hb != 0) && (!(isfinite(x)) || x <= 0.0) {
		alt := (0.7 * goal) * 4.0
		x = (func() float64 {
			if isfinite(alt) && alt > 0.0 {
				return alt
			}
			return 1.1235582092889473e307
		})()
	}
	for i := 0; i < 96; i++ {
		tw := x + y
		v := flux(tw, hb)
		e := v.b - goal
		if math.Abs(e) <= 4e-15*goal {
			return tw
		}
		if e < 0.0 {
			lo = x
		} else {
			hi = x
		}
		den := v.a - 3.0*v.b
		p := x - tw*(e/den)
		u := (func() float64 {
			if p > lo && (hi == 0.0 || p < hi) {
				return p
			}
			return ((func() float64 {
				if hi == 0.0 {
					return x * 4.0
				}
				return lo + 0.5*(hi-lo)
			})())
		})()
		if (u == lo || u == hi) || u+y == tw {
			if den > 0.0 && math.Abs(e) <= 2e-15*den {
				return tw
			}
			panic("rheology baseline rejected fixture")
		}
		x = u
	}
	panic("rheology baseline rejected fixture")
}

func flows(count int) float64 {
	sum := 0.0
	for i := 0; i < count; i++ {
		hb := i & 1
		r := 0.33 + 0.001953125*float64((i&31))
		dp := 10.0 + 0.0625*float64(((i*13)&1023))
		rad := 0.5 * r
		geom := 3.141592653589793 * ((r * r) * r)
		q := geom * flux(rad*dp, hb).b
		sum += pressure(q/geom, hb)/rad + 9.0*q
	}
	return sum
}

func extra(v State) float64 {
	t := (v.x + v.y) + v.z
	return t / (45.0 - t)
}

func admissible(v State, fene int) bool {
	ax := 1.0 + v.x
	ay := 1.0 + v.y
	az := 1.0 + v.z
	return (((((((isfinite(ax) && isfinite(ay)) && isfinite(az)) && ax > 0.0) && ay > 0.0) && az > 0.0) && v.s*(v.s/ax) < ay) && (!(fene != 0) || ((v.x+v.y)+v.z < 45.0 && (ax+ay)+az < 48.0)))
}

func rhs(v State, w float64, fene int, ext bool) State {
	ax := 1.0 + v.x
	ay := 1.0 + v.y
	az := 1.0 + v.z
	dx := (func() float64 {
		if ext {
			return (2.0 * w) * ax
		}
		return (2.0 * w) * v.s
	})()
	dy := (func() float64 {
		if ext {
			return -w * ay
		}
		return 0.0
	})()
	dz := (func() float64 {
		if ext {
			return -w * az
		}
		return 0.0
	})()
	ds := (func() float64 {
		if ext {
			return (0.5 * w) * v.s
		}
		return w * ay
	})()
	if fene != 0 {
		f := extra(v)
		return State{dx - v.x - f*ax, dy - v.y - f*ay, dz - v.z - f*az, ds - v.s - f*v.s}
	}
	a := 0.275
	ss := v.s * v.s
	return State{dx - v.x - a*(ss+v.x*v.x), dy - v.y - a*(ss+v.y*v.y), dz - v.z - a*(v.z*v.z), ds - v.s - a*(v.s*(v.x+v.y))}
}

func axpy(v State, s float64, a State) State {
	return State{v.x + s*a.x, v.y + s*a.y, v.z + s*a.z, v.s + s*a.s}
}

func rk4(v State, w float64, fene int, ext bool, h float64) State {
	if !(admissible(v, fene)) {
		panic("rheology baseline rejected fixture")
	}
	a := rhs(v, w, fene, ext)
	p := axpy(v, 0.5*h, a)
	if !(admissible(p, fene)) {
		panic("rheology baseline rejected fixture")
	}
	b := rhs(p, w, fene, ext)
	q := axpy(v, 0.5*h, b)
	if !(admissible(q, fene)) {
		panic("rheology baseline rejected fixture")
	}
	c := rhs(q, w, fene, ext)
	z := axpy(v, h, c)
	if !(admissible(z, fene)) {
		panic("rheology baseline rejected fixture")
	}
	k := rhs(z, w, fene, ext)
	sum := axpy(axpy(a, 1.0, k), 2.0, axpy(b, 1.0, c))
	result := axpy(v, h/6.0, sum)
	if !(admissible(result, fene)) {
		panic("rheology baseline rejected fixture")
	}
	return result
}

func startups(count int) float64 {
	sum := 0.0
	for i := 0; i < count; i++ {
		fene := i & 1
		ext := (i & 2) != 0
		w := 0.2 + 0.00390625*float64(((i*7)&255))
		t := 0.9 + 0.00390625*float64(((i*23)&127))
		h := t / 200.0
		v := State{0.0, 0.0, 0.0, 0.0}
		for j := 0; j < 200; j++ {
			v = rk4(v, w, fene, ext, h)
		}
		g := 1.4 * (1.0 + ((func() float64 {
			if fene != 0 {
				return extra(v)
			}
			return 0.0
		})()))
		eta := (func() float64 {
			if ext {
				return 0.0
			}
			return 0.2 + g*(v.s/w)
		})()
		ee := (func() float64 {
			if ext {
				return 3.0*0.2 + g*((v.x-v.y)/w)
			}
			return 0.0
		})()
		shear := (func() float64 {
			if ext {
				return 0.0
			}
			return 0.2*w + g*v.s
		})()
		n1 := (func() float64 {
			if ext {
				return w * ee
			}
			return g * (v.x - v.y)
		})()
		n2 := g * (v.y - v.z)
		sum += (shear + 3.0*n1) + (5.0*n2 + (7.0*eta + 11.0*ee))
	}
	return sum
}

func main() {
	if !(chains(640) > 0 && flows(640) > 0 && startups(640) > 0) {
		panic("invalid warmup")
	}
	start := time.Now()
	a := int64(0.5 + 10000.0*chains(50000))
	t1 := time.Now()
	b := int64(0.5 + 10000.0*flows(10000))
	t2 := time.Now()
	c := int64(0.5 + 10000.0*startups(500))
	t3 := time.Now()
	fmt.Println(t1.Sub(start).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c)
}
