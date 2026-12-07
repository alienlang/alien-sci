// Matched scalar USSA76 + pitot calibration baseline with float64 and uint32 digest.
package main

import (
	"fmt"
	"math"
	"time"
)

var heights = [...]float64{0, 11000, 20000, 32000, 47000, 51000, 71000}
var temp = [...]float64{288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65}
var base = [...]float64{101325, 22632.06397346293, 5474.88866967778, 868.0186847552274, 110.90630555496588, 66.93887311868727, 3.9564204280407287}
var lapse = [...]float64{-.0065, 0, .001, .0028, 0, -.0028, -.002}
var mol = [...]float64{1, .999996, .999989, .999971, .999941, .999909, .999870, .999829, .999786, .999741, .999694, .999641, .999579}

const gas float64 = 8314.32 / 28.9644
const r0 float64 = 6356766
const g0 float64 = 9.80665

func logOne(x float64) float64 {
	if math.Abs(x) > .25 {
		return math.Log(1 + x)
	}
	y := x / (2 + x)
	yy := y * y
	p := 0.0
	for j := 21; j > 1; j -= 2 {
		p = 1.0/float64(j) + yy*p
	}
	return (2 * y) * (1 + yy*p)
}
func expOne(x float64) float64 {
	if math.Abs(x) > .25 {
		return math.Exp(x) - 1
	}
	p := 1.0
	for j := 16; j > 1; j-- {
		p = 1 + x*p/float64(j)
	}
	return x * p
}
func p7(x float64) float64 { return ((x * x) * x) * math.Sqrt(x) }
func impact(m float64) float64 {
	mm, sonic := m*m, p7(1.2)-1
	if m < 1 {
		x := .2 * mm
		z := 1 + x
		return math.Min(sonic, x*((1+z*(1+z))+z*(z*z)/(1+math.Sqrt(z))))
	}
	if m == 1 {
		return sonic
	}
	if m < 1.00001 {
		x := (m - 1) * (m + 1)
		return sonic + (1+sonic)*expOne(3.5*logOne(x)-2.5*logOne(1.1666666666666667*x))
	}
	s := 7*mm - 1
	return (s/6)*p7(7.2*mm/s) - 1
}
func mach(q float64) float64 {
	sonic := impact(1)
	if q == sonic {
		return 1
	}
	if q < sonic {
		return math.Sqrt(5 * expOne(logOne(q)/3.5))
	}
	lo, hi := 1.0, math.Sqrt(1+q)
	for k := 80; ; k-- {
		mid := .5 * (lo + hi)
		p := impact(mid)
		if k == 0 || mid == lo || mid == hi || p == q {
			return mid
		}
		if p < q {
			lo = mid
		} else {
			hi = mid
		}
	}
}
func condition(sum uint32, z, tas float64) uint32 {
	h := r0 * z / (r0 + z)
	i := 6
	for i > 0 && h < heights[i] {
		i--
	}
	dh, l, t0 := h-heights[i], lapse[i], temp[i]
	dt := l * dh
	tm := t0 + dt
	k := -g0 / gas
	ex := k * dh / t0
	if l != 0 {
		ex = (k / l) * logOne(dt/t0)
	}
	p := base[i] * math.Exp(ex)
	f := 1.0
	if z >= 86000 {
		f = mol[12]
	} else if z > 80000 {
		x := (z - 80000) * .002
		j := int(x)
		f = mol[j] + (mol[j+1]-mol[j])*(x-float64(j))
	}
	tk, rt := tm*f, gas*tm
	a, a0 := math.Sqrt(1.4*rt), math.Sqrt(1.4*(gas*288.15))
	g := r0 / (r0 + z)
	d, mu, m := p/rt, (1.458e-6*(tk*math.Sqrt(tk)))/(tk+110.4), tas/a
	q, ps := impact(m), p/101325.
	cas, eas := a0*mach(q*ps), m*(a0*math.Sqrt(ps))
	for _, x := range [...]float64{(h + 6000) * 100, tk * 1000, tm * 1000, p * .125, d * 1e6, a * 1000, mu * 1e11, g0 * (g * g) * 1000, m * 1e6, cas * 1000, eas * 1000, (p * q) * .125} {
		sum = sum*1664525 + uint32(x+.5)
	}
	return sum
}
func main() {
	h := uint32(1)
	t := time.Now()
	for i := 0; i < 50000; i++ {
		h = condition(h, -5000+float64(i*239%91001), 3+float64(i*191%119701)*.01)
	}
	fmt.Printf("%.9f %d\n", float64(time.Since(t).Nanoseconds())/1e6, h)
}
