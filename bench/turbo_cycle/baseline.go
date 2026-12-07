// Matched scalar cycle, meanline compressor and nozzle map, with float64 arithmetic.
package main

import (
	"fmt"
	"math"
	"time"
)

const gamma, gas = 1.4, 287.05

func sq(x float64) float64    { return x * x }
func delta(x float64) float64 { return (x - 1) * (x + 1) }
func finite(x float64) bool   { return !math.IsNaN(x) && !math.IsInf(x, 0) }

func fan(i int) float64 {
	const pa, ta, fpr, lhv = 37000, 240, 1.52, 43000000
	m := .55 + float64(i*37%997)*.0003
	opr := 24 + float64(i*73%991)*.012
	bpr := 5 + float64(i*107%983)*.006
	t4 := 1550 + float64(i*151%977)*.25
	g := float64(gamma)
	a := (g - 1) / g
	cp, v0 := gas/a, m*math.Sqrt(g*(gas*ta))
	th := 1 + .5*(g-1)*sq(m)
	t2, p2 := ta*th, .99*math.Pow(th, 1/a)
	t13, p13 := t2*math.Pow(fpr, a/.91), p2*fpr
	t3, p3 := t13*math.Pow(opr/fpr, a/.90), p2*opr
	p4 := p3 * .95
	wc, wf := cp*(t3-t13), cp*(t13-t2)
	f := cp * (t4 - t3) / (lhv - cp*t4)
	wt := (wc + (1+bpr)*wf) / (1 + f)
	t5 := t4 - wt/cp
	p5 := p4 * math.Pow(t5/t4, 1/(a*.92))
	j9, j19 := cp*(t5*(1-math.Pow(p5, -a))), cp*(t13*(1-math.Pow(p13, -a)))
	v9, v19 := math.Sqrt(2*j9), math.Sqrt(2*j19)
	t9, t19 := t5-j9/cp, t13-j19/cp
	force := ((1+f)*v9 + bpr*v19) - (1+bpr)*v0
	heat, useful := f*lhv, force*v0
	jet := useful + .5*((1+f)*sq(v9-v0)+bpr*sq(v19-v0))
	tsfc, eth, ep, eo := f/force, jet/heat, useful/jet, useful/heat
	if !(finite(force) && force > 0 && eth > 0 && ep > 0 && eo > 0) {
		panic("invalid fan")
	}
	return force + 1e6*tsfc + 100*f + 100*(eth+ep+eo) + (t2+t3+t4+t5+t13+t9+t19)/32 +
		(pa*p2+pa*p3+pa*p4+pa*p5+pa*p13)/1e5 + (v0+v9+v19)/16 + (wc+wf+wt)/1e3
}

func stage(i int) float64 {
	const t00 = 290.0
	u, cx := 220+float64(i*13%997)*.04, 158+float64(i*11%997)*.026
	ct1, ct2 := .28*u, .72*u
	turn, cx2 := ct2-ct1, sq(cx)
	work := u * turn
	w1, w2 := math.Sqrt(cx2+sq(ct1-u)), math.Sqrt(cx2+sq(ct2-u))
	ke1, ke2 := .5*(cx2+sq(ct1)), .5*(cx2+sq(ct2))
	df := (1 - w2/w1) + .5*((turn/w1)/1.2)
	g := float64(gamma)
	e := g / (g - 1)
	cp, gr := e*gas, g*gas
	dt, p, t0 := work/cp, 1.0, t00
	var rows [12][4]float64
	for j := range rows {
		t := t00 + float64(j+1)*dt
		pi := math.Pow(1+dt/t0, e*.91)
		rows[j] = [4]float64{t, pi, w1 / math.Sqrt(gr*(t0-ke1/cp)), w2 / math.Sqrt(gr*(t-ke2/cp))}
		if !(t > 0 && finite(pi) && finite(rows[j][2]) && finite(rows[j][3])) {
			panic("invalid stage")
		}
		p *= pi
		t0 = t
	}
	frac, x := 12*dt/t00, ((g-1)/g)*math.Log(p)
	dis := math.Exp(x) - 1
	if math.Abs(x) < .0001 {
		dis = expOne(x)
	}
	acc := 0.0
	for _, v := range rows {
		acc += v[0]/64 + 8*v[1] + v[2] + v[3]
	}
	return acc + 12*work/1e3 + 4*p + 64*(dis/frac) + 32*df
}

func logOne(x float64) float64 {
	u := 1 + x
	if u == 1 {
		return x
	}
	return math.Log(u) - ((u-1)-x)/u
}
func expOne(x float64) float64 {
	if x < .0001 {
		return x * (1 + x*(.5+x*(1./6+x/24)))
	}
	return math.Exp(x) - 1
}
func theta(m float64) float64 {
	g := float64(gamma)
	return 1 + .5*(g-1)*sq(m)
}
func pressure(m float64) float64 {
	g := float64(gamma)
	return math.Exp(-g * (logOne((g-1)*(.5*sq(m))) / (g - 1)))
}
func sonic() float64 { return pressure(1) * math.Sqrt(theta(1)) }
func logArea(m float64) float64 {
	g := float64(gamma)
	d, k := delta(m), (g-1)/(g+1)
	if math.Abs(d) >= .125 {
		return .5*(logOne(k*d)/k) - math.Log(m)
	}
	sum, kp, term := 0.0, k, sq(d)
	for j := 2; j <= 18; j++ {
		sum += term * ((1 - kp) / float64(j))
		kp *= k
		term *= -d
	}
	return .5 * sum
}
func invert(target float64, sup bool, sf float64) float64 {
	if target <= 0 {
		return 1
	}
	step := math.Sqrt(target * (.5 * (gamma + 1)))
	lo, hi, m := 1e-12, 1.0, 1-step
	if sup {
		lo, hi, m = 1, 10000, 1+step
	} else if step >= .4 {
		m = math.Max(lo, sf*math.Exp(-target))
	}
	for j := 80; ; j-- {
		err := logArea(m) - target
		y := m - (err*m*theta(m))/delta(m)
		if (sup && err < 0) || (!sup && err > 0) {
			lo = m
		} else {
			hi = m
		}
		mid := lo + .5*(hi-lo)
		if j == 0 || err == 0 || m == y || mid == lo || mid == hi {
			return m
		}
		if y > lo && y < hi {
			m = y
		} else {
			m = mid
		}
	}
}
func shockLog(m float64) float64 {
	g := float64(gamma)
	d, a := delta(m), .5*(g-1)
	k := a / (1 + a)
	b := 1 + k
	if d < .1 {
		sum, kp, v, powers, term := 0.0, sq(k), sq(b), 1+b+sq(b), d*sq(d)
		for j := 3; j <= 18; j++ {
			c := 1 - .5*((1+k)*kp+(1-k)*powers)
			sum += term * (c / float64(j))
			v *= 1 + k
			kp *= k
			powers += v
			term *= -d
		}
		return sum
	}
	v := sq(m)
	dm2 := (-d) * (1 + g*v) / (g*v - a)
	return logOne(b*d) + (g/(g-1))*logOne((a*dm2)/theta(m))
}
func shockRoot(hi, goal float64) float64 {
	g := float64(gamma)
	lo := 1.0
	for j := 60; ; j-- {
		m := lo + .5*(hi-lo)
		if j == 0 || m == lo || m == hi {
			return m
		}
		z, d := shockLog(m), ((m-1)/m)*(m+1)
		slope := (-2 * g) * sq(d) / ((theta(m) / m) * (2*g*sq(m) - (g - 1)))
		candidate := m - (z-goal)/slope
		if z > goal {
			lo = m
		} else {
			hi = m
		}
		if z == goal {
			return m
		}
		if candidate > lo && candidate < hi {
			y := shockLog(candidate)
			if y == goal || sq(y-goal) < 2.5e-31 {
				return candidate
			}
			if y > goal {
				lo = candidate
			} else {
				hi = candidate
			}
		}
	}
}
func nozzle(i int) float64 {
	const tf, area = 450.0, .8
	g := float64(gamma)
	ar, pb := 1+float64(i*91%4093)*.0015, .025+float64(i*157%4091)*.000236
	sc, sf := area*(math.Sqrt(g)/(math.Sqrt(gas)*math.Sqrt(tf))), sonic()
	la := math.Log(ar)
	onset := pressure(invert(la, false, sf))
	pe, flow, total, mt, ms, as := pb, sc*sf, 1.0, 1.0, 0.0, 0.0
	var kind, me float64
	if pb >= onset {
		kind = 1
		me = math.Sqrt(2 * (expOne((-(g-1)/g)*math.Log(pb)) / (g - 1)))
		if pb != onset {
			mt = invert(logArea(me)-la, false, sf)
			flow = sc * ((ar * pb) * (me * math.Sqrt(theta(me))))
		}
	} else {
		me = invert(la, true, sf)
		pe = pressure(me)
		shockExit := pe * (1 + (2*g/(g+1))*delta(me))
		if pb >= shockExit {
			kind = 2
			x2 := sq((sf / ar) / pb)
			mex := math.Sqrt((2 * x2) / (1 + math.Sqrt(1+2*(g-1)*x2)))
			pp := pressure(mex)
			ms = shockRoot(me, math.Log(pb/pp))
			total = math.Exp(shockLog(ms))
			as = math.Exp(logArea(ms))
			me, pe = mex, total*pp
		} else if pb > pe {
			kind = 3
		} else if pb < pe {
			kind = 5
		} else {
			kind = 4
		}
	}
	te := tf / theta(me)
	if !(pe > 0 && mt > 0 && me > 0 && te > 0 && finite(flow)) {
		panic("invalid nozzle")
	}
	return kind + 2*mt + 4*me + 8*pe + te/64 + 100*flow + as/8 + 4*ms + 16*total
}
func sweep(kernel func(int) float64, count int) uint32 {
	h := uint32(1)
	for i := 0; i < count; i++ {
		h = h*1664525 + uint32(1000*kernel(i)+.5)
	}
	return h
}
func main() {
	if sweep(fan, 512)^sweep(stage, 512)^sweep(nozzle, 512) == 0 {
		panic("unexpected warmup checksum")
	}
	t := time.Now()
	f := sweep(fan, 25000)
	a := float64(time.Since(t).Nanoseconds()) * 1e-6
	t = time.Now()
	s := sweep(stage, 5000)
	b := float64(time.Since(t).Nanoseconds()) * 1e-6
	t = time.Now()
	n := sweep(nozzle, 20000)
	c := float64(time.Since(t).Nanoseconds()) * 1e-6
	fmt.Printf("%.9f %d %.9f %d %.9f %d\n", a, f, b, s, c, n)
}
