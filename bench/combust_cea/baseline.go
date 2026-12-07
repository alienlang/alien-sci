// Scalar Go baseline for the matched NASA-7 and HP workloads.
package main

import (
	"bufio"
	"fmt"
	"math"
	"os"
	"time"
)

var data [12][17]float64

const r = 8.31446261815324
const p0 = 101325.0

type feed struct{ c, h, o, n, p, energy float64 }
type state struct {
	y                  [12]float64
	oxygen, derivative float64
}

func poly(t, a, b, c, d, e float64) float64 {
	return a + t*(b+t*(c+t*(d+t*e)))
}
func hr(a []float64, t float64) float64 {
	return a[5] + t*poly(t, a[0], a[1]*.5, a[2]/3, a[3]*.25, a[4]*.2)
}
func sr(a []float64, t, lt float64) float64 {
	return poly(t, a[6]+a[0]*lt, a[1], a[2]*.5, a[3]/3, a[4]*.25)
}
func cp(a []float64, t float64) float64 { return poly(t, a[0], a[1], a[2], a[3], a[4]) }

func aggregate(x *[12]float64, sum float64, off int) [7]float64 {
	var a [7]float64
	for k := range a {
		z := 0.0
		for i := range x {
			z += x[i] * data[i][off+k]
		}
		a[k] = z / sum
	}
	return a
}
func hinv(a [7]float64, goal, lo, hi float64) float64 {
	l, h := r*hr(a[:], lo), r*hr(a[:], hi)
	if goal < l || goal > h {
		return -1
	}
	if goal == l {
		return lo
	}
	if goal == h {
		return hi
	}
	t := lo + (hi-lo)*((goal-l)/(h-l))
	for i := 0; i <= 64; i++ {
		f := r*hr(a[:], t) - goal
		if f == 0 || i == 64 {
			return t
		}
		if f < 0 {
			lo = t
		} else {
			hi = t
		}
		mid, next := .5*(lo+hi), t-f/(r*cp(a[:], t))
		if mid == lo || mid == hi {
			other := lo
			if t == lo {
				other = hi
			}
			if math.Abs(r*hr(a[:], other)-goal) < math.Abs(f) {
				return other
			}
			return t
		}
		if lo < next && next < hi {
			t = next
		} else {
			t = mid
		}
	}
	panic("energy inverse exhausted")
}
func mixOne(j int) int64 {
	t, p := 300+float64(j%257)*(4699.0/256), float64(100000+(j%9)*20000)
	var x [12]float64
	sum := 0.0
	for i := range x {
		v := .125
		if i == j%12 {
			v = 1.73
		} else if i == (j+1)%12 {
			v = 0
		}
		x[i] = v / 1.73
		sum += x[i]
	}
	off := 3
	if t > 1000 {
		off = 10
	}
	a := aggregate(&x, sum, off)
	c, h, u := cp(a[:], t), r*hr(a[:], t), r*(hr(a[:], t)-t)
	gamma, mass, mix := c/(c-1), 0.0, 0.0
	for i := range x {
		y := x[i] / sum
		if y > 0 {
			mix -= y * math.Log(y)
		}
		mass += x[i] * data[i][2]
	}
	mass /= sum
	entropy := r * (sr(a[:], t, math.Log(t)) + (mix - (math.Log(p) - 11.52608845149651)))
	sound := math.Sqrt((r * (gamma * t)) / mass)
	back := hinv(aggregate(&x, sum, 3), h, 200, 1000)
	if back < 0 {
		back = hinv(aggregate(&x, sum, 10), h, 1000.0000000000001, 5000)
	}
	if back < 0 {
		panic("energy outside NASA inverse")
	}
	return int64(.5 + 1000*(back+sound+r*c+.1*entropy+.0001*(h+u)+10*gamma+100*mass))
}

func positive(a, b, c float64) float64 { return 2 * c / (b + math.Sqrt(b*b+4*(a*c))) }
func atOxygen(f feed, g *[12]float64, x, q, factor float64) state {
	base, half := .5*g[1], .5*g[0]
	z := x + (base + (g[4] - g[5]))
	cr := math.Exp(-math.Abs(z))
	ratio := factor * cr
	if z > 0 {
		ratio = cr / factor
	}
	big := f.c / (1 + ratio)
	small := ratio * big
	co, co2 := big, small
	if z > 0 {
		co, co2 = small, big
	}
	rw, rh := factor*math.Exp(x+(base+(g[0]-g[3]))), math.Exp(half-g[9])
	roh := factor * math.Exp(x+(base+(half-g[8])))
	hy := positive(2*(1+rw), rh+roh, q*f.h)
	h2 := hy * hy / q
	w, h, oh := rw*h2, rh*(hy/q), roh*(hy/q)
	hd := (4*h2*(w+oh) + (w*(h+oh) + h*oh)) / (4*(h2+w) + (h + oh))
	rn := factor * math.Exp(x+(base+(.5*g[2]-g[11])))
	ny := positive(2, rn, q*f.n)
	n2, no := ny*ny/q, rn*(ny/q)
	nd := (4 * n2 / (4*n2 + no)) * no
	o2, o := (factor*factor)*math.Exp(2*x)/q, factor*math.Exp(x+(base-g[10]))/q
	cd := 0.0
	if f.c > 0 {
		cd = (co / f.c) * co2
	}
	return state{[12]float64{h2, o2, n2, w, co, co2, 0, 0, oh, h, o, no}, (2*o2 + o) + ((co + 2*co2) + ((w + oh) + no)), ((4*o2 + o) + cd) + (hd + nd)}
}
func oxygenRoot(f feed, g *[12]float64, q float64) [12]float64 {
	top := .5 * math.Log(.5*(q*f.o))
	lo, hi, x, factor, refine := top-300, top+.001, top-3, 1.0, false
	for j := 0; j < 96; j++ {
		s := atOxygen(f, g, x, q, factor)
		residual := s.oxygen - f.o
		if math.Abs(residual) < 1.2e-15*f.o {
			return s.y
		}
		delta := residual / s.derivative
		if residual < 0 {
			lo = x
		} else {
			hi = x
		}
		mid, trial := .5*(lo+hi), x-delta
		if mid == lo || mid == hi || refine {
			if !(math.Abs(delta) < 1e-8) {
				panic("oxygen balance below resolution")
			}
			refine = true
			factor *= math.Exp(-delta)
		} else if lo < trial && trial < hi {
			x = trial
		} else {
			x = mid
		}
	}
	panic("oxygen balance did not converge")
}
func thermal(f feed, t float64) (float64, [12]float64) {
	var h, g [12]float64
	lt, off := math.Log(t), 3
	if t > 1000 {
		off = 10
	}
	for i := range h {
		a := data[i][off:]
		h[i] = hr(a, t)
		g[i] = h[i]/t - sr(a, t, lt)
	}
	q := f.p / (f.c + .5*(f.o+(f.h+f.n)))
	for j := 0; j < 96; j++ {
		y := oxygenRoot(f, &g, q)
		n := 0.0
		for _, item := range y {
			n += item
		}
		next := f.p / n
		if math.Abs(q-next) < 2e-15*next {
			total := 0.0
			for i := range h {
				total += h[i] * y[i]
			}
			return total - f.energy, y
		}
		q = next
	}
	panic("pressure balance did not converge")
}
func flameOne(i int) int64 {
	fuel := [3]int{6, 0, 7}[i%3]
	c, h := [3]float64{1, 0, 3}[i%3], [3]float64{4, 2, 8}[i%3]
	t0, p := 298.15+.9375*float64(i%129), float64(100000+1250*(i%121))/p0
	phi := .70 + float64(i%111)*.005
	o2 := (c + .25*h) / phi
	n2 := o2 * 3.76
	initial := (o2*hr(data[1][3:], t0) + n2*hr(data[2][3:], t0)) + hr(data[fuel][3:], t0)
	f := feed{c, h, 2 * o2, 2 * n2, p, initial}
	lo, hi, prev := t0, 3500.0, 0
	fl, _ := thermal(f, lo)
	fh, _ := thermal(f, hi)
	tol := 4e-14 * math.Max(math.Abs(initial), p/(p/((1+(o2+n2))*t0)))
	for j := 0; j < 96; j++ {
		t := lo + (hi-lo)*(fl/(fl-fh))
		if !(lo < t && t < hi) {
			t = .5 * (lo + hi)
		}
		residual, y := thermal(f, t)
		if math.Abs(residual) < tol {
			checksum := t
			for i, amount := range y {
				checksum += float64(i+1) * amount
			}
			return int64(.5 + 1000*checksum)
		}
		if residual < 0 {
			lo, fl = t, residual
			if prev == -1 {
				fh *= .5
			}
			prev = -1
		} else {
			hi, fh = t, residual
			if prev == 1 {
				fl *= .5
			}
			prev = 1
		}
	}
	panic("thermal balance did not converge")
}
func main() {
	f, err := os.Open(os.Args[1])
	if err != nil {
		panic(err)
	}
	in := bufio.NewReader(f)
	for i := range data {
		for j := range data[i] {
			if _, err := fmt.Fscan(in, &data[i][j]); err != nil {
				panic(err)
			}
		}
	}
	if err = f.Close(); err != nil {
		panic(err)
	}
	var warm, m, fl int64
	for i := 0; i < 500; i++ {
		warm += mixOne(i)
		warm += flameOne(i)
	}
	if warm == 0 {
		panic("invalid warmup checksum")
	}
	start := time.Now()
	for i := 0; i < 25000; i++ {
		m += mixOne(i)
	}
	a := time.Since(start).Nanoseconds()
	start = time.Now()
	for i := 0; i < 2000; i++ {
		fl += flameOne(i)
	}
	fmt.Println(a, time.Since(start).Nanoseconds(), m, fl)
}
