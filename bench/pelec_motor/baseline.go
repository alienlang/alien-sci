// Native-word, single-threaded port of the matched power electronics fixtures.
package main

import (
	"fmt"
	"math"
	"time"
)

type matrix [25]float64
type state [4]float64
type transition struct{ e, avg matrix }
type cycle struct {
	q, f, peak, dt float64
	x, y, z        state
	b, e           transition
}
type dq struct{ d, q float64 }

func mm(a, b, c, d matrix, n int, s float64) (w matrix) {
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			z := 0.0
			for k := 0; k < n; k++ {
				z += a[i*n+k] * b[k*n+j]
			}
			w[i*n+j] = d[i*n+j] + (c[i*n+j] + s*z)
		}
	}
	return
}

func flow(m matrix, h float64, n int) (f transition) {
	if h == 0 {
		return
	}
	norm := 0.0
	for i := 0; i < n*n; i++ {
		norm = math.Max(norm, math.Abs(m[i]))
	}
	norm = float64(n) * (h * norm)
	shifts := 0
	for norm >= .125 {
		norm *= .5
		h *= .5
		shifts++
	}
	var x, z matrix
	for i := 0; i < n*n; i++ {
		x[i] = m[i] * h
		f.e[i] = x[i]
		f.avg[i] = .5 * x[i]
	}
	term := x
	for j := 2; j <= 12; j++ {
		term = mm(term, x, z, z, n, 1/float64(j))
		for i := 0; i < n*n; i++ {
			f.e[i] += term[i]
			f.avg[i] += term[i] * (1 / float64(j+1))
		}
	}
	for j := 0; j < shifts; j++ {
		half := f.e
		for i := 0; i < n*n; i++ {
			half[i] *= .5
		}
		f = transition{mm(f.e, f.e, f.e, f.e, n, 1), mm(f.avg, f.e, f.avg, half, n, .5)}
	}
	return
}

func solve(a matrix, n int) (x state) {
	for j := 0; j < n-1; j++ {
		p := j
		for i := j + 1; i < n-1; i++ {
			if math.Abs(a[i*n+j]) > math.Abs(a[p*n+j]) {
				p = i
			}
		}
		for k := j; k < n; k++ {
			a[j*n+k], a[p*n+k] = a[p*n+k], a[j*n+k]
		}
		for i := j + 1; i < n-1; i++ {
			f := a[i*n+j] / a[j*n+j]
			for k := j + 1; k < n; k++ {
				a[i*n+k] -= f * a[j*n+k]
			}
		}
	}
	for i := n - 2; i >= 0; i-- {
		v := -a[i*n+n-1]
		for j := i + 1; j < n-1; j++ {
			v -= a[i*n+j] * x[j]
		}
		x[i] = v / a[i*n+i]
	}
	return
}

func adv(a matrix, x state, n int) (y state) {
	for i := 0; i < n-1; i++ {
		v := x[i]
		for j := 0; j < n-1; j++ {
			v += a[i*n+j] * x[j]
		}
		y[i] = v + a[i*n+n-1]
	}
	return
}

func orbit(a transition, b, e matrix, n int, d, q, fs float64, dcm bool) cycle {
	dt := 0.0
	if dcm {
		dt = math.Max(0, 1-d-q)
	}
	bf, ef := flow(b, q/fs, n), flow(e, dt/fs, n)
	all := mm(bf.e, a.e, a.e, bf.e, n, 1)
	if dcm {
		all = mm(ef.e, all, all, ef.e, n, 1)
		row := 0
		if n == 5 {
			row = 1
		}
		for i := 0; i < n; i++ {
			all[row*n+i] = 0
			if i <= row {
				all[row*n+i] = 1
			}
		}
	}
	x := solve(all, n)
	y := adv(a.e, x, n)
	z := adv(bf.e, y, n)
	end, peak := z[0], y[0]
	if n == 5 {
		end += z[1]
		peak += y[1]
	}
	return cycle{q, end, peak, dt, x, y, z, bf, ef}
}

func mean(a transition, p cycle, n int, d float64) float64 {
	z, last := p.z, p.z
	if n == 5 {
		z[1] = -z[0]
	} else {
		z[0] = 0
	}
	if p.dt > 0 {
		last = adv(p.e.e, z, n)
	}
	for j := 0; j < n-1; j++ {
		if math.Abs(last[j]-p.x[j]) >= 1e-13 {
			panic("orbit closure")
		}
	}
	v := n - 2
	return d*adv(a.avg, p.x, n)[v] + (p.q*adv(p.b.avg, p.y, n)[v] + p.dt*adv(p.e.avg, z, n)[v])
}

func dcmOrbit(a transition, b, e matrix, n int, d, fs float64) cycle {
	lo, hi := 0.0, 1-d
	fl, fh := orbit(a, b, e, n, d, lo, fs, true).f, orbit(a, b, e, n, d, hi, fs, true).f
	for left := 64; left >= 0; left-- {
		g := lo + (hi-lo)*(fl/(fl-fh))
		q := lo + .5*(hi-lo)
		if left%4 != 0 && g > lo && g < hi {
			q = g
		}
		v := orbit(a, b, e, n, d, q, fs, true)
		if math.Abs(v.f) <= 1.5e-15*math.Max(1, math.Abs(v.peak)) {
			return v
		}
		if v.f > 0 {
			lo, fl = q, v.f
		} else {
			hi, fh = q, v.f
		}
	}
	panic("unresolved diode event")
}

func conv(i int) float64 {
	k, n := i%4, 3
	if k == 3 {
		n = 5
	}
	vin, d, fs := 5+float64(i%13)*.0625, .25+float64(i%131)/512, 45000+float64(i%19)*250
	load := 8 + float64(i%23)*.25
	if i/4%5 == 0 {
		load = 240 + float64(i%31)
	}
	l, c, ct := .00022, .00033, .00015
	q, le := 1-d, l
	if k == 3 {
		le = l / 2
	}
	kk, kc := 2*(le/load*fs), q*q
	if k == 0 {
		kc = q
	} else if k == 1 {
		kc = d * (q * q)
	}
	m := d / q
	if kk >= kc {
		if k == 0 {
			m = d
		} else if k == 1 {
			m = 1 / q
		}
	} else {
		switch k {
		case 0:
			m = 2 / (1 + math.Sqrt(1+4*kk/(d*d)))
		case 1:
			m = .5 * (1 + math.Sqrt(1+4*(d*d)/kk))
		default:
			m = d / math.Sqrt(kk)
		}
	}
	inv, ic, g, u := 1/l, 1/c, -(1/c)/load, vin/l
	var a, b, e matrix
	if k == 3 {
		a = matrix{0, 0, 0, 0, u, 0, 0, inv, 0, 0, 0, -1 / ct, 0, 0, 0, 0, 0, 0, g, 0}
		b = matrix{0, 0, -inv, -inv, u, 0, 0, 0, -inv, 0, 1 / ct, 0, 0, 0, 0, ic, ic, 0, g, 0}
		e = matrix{0, 0, -1 / (l + l), 0, vin / (l + l), 0, 0, 1 / (l + l), 0, -vin / (l + l), 1 / ct, 0, 0, 0, 0, 0, 0, 0, g, 0}
	} else {
		a = matrix{0, 0, u, 0, g, 0}
		b = matrix{0, -inv, 0, ic, g, 0}
		e = matrix{0, 0, 0, 0, g, 0}
		if k == 0 {
			a[1], a[3] = -inv, ic
		}
		if k == 1 {
			b[2] = u
		}
	}
	f := flow(a, d/fs, n)
	p := orbit(f, b, e, n, d, q, fs, false)
	ccm := 1.0
	if p.f < 0 {
		p = dcmOrbit(f, b, e, n, d, fs)
		ccm = 0
	}
	return m*vin + (2*mean(f, p, n, d) + (4*p.q + (math.Abs(p.x[0]) + ccm)))
}

func pwm(i int) float64 {
	t, amp := 6.283185307179586*((float64(i)+.25)/50000), .25+.002*float64(i%127)
	a, b := amp*math.Cos(t), amp*math.Sin(t)
	s := math.Max(math.Abs(a), math.Abs(b))
	x, y := a/s, .8660254037844386*(b/s)
	v, w := -.5*x+y, -.5*x-y
	hi, lo := math.Max(x, math.Max(v, w)), math.Min(x, math.Min(v, w))
	g := math.Min(s, 1/(hi-lo))
	z0 := .5 * (1 - g*(hi-lo))
	u, j, k := z0+g*(x-lo), z0+g*(v-lo), z0+g*(w-lo)
	sector := 4.0
	if x >= v {
		if v >= w {
			sector = 1
		} else if x >= w {
			sector = 6
		} else {
			sector = 5
		}
	} else if x >= w {
		sector = 2
	} else if v >= w {
		sector = 3
	}
	ra, rb, rc := u-.5, j-.5, k-.5
	al := .6666666666666666*ra - (.3333333333333333*rb + .3333333333333333*rc)
	be, z := .5773502691896258*rb-.5773502691896258*rc, (.3333333333333333*ra+.3333333333333333*rb)+.3333333333333333*rc
	co, si := math.Cos(.2+.5*t), math.Sin(.2+.5*t)
	d, q := co*al+si*be, co*be-si*al
	ial, ibe := co*d-si*q, co*q+si*d
	back := z - .5*ial + .8660254037844386*ibe
	ba, bc := z+ial, z-.5*ial-.8660254037844386*ibe
	if math.Abs(al-a) >= 1e-14 || math.Abs(be-b) >= 1e-14 || math.Abs(back-rb) >= 1e-14 || math.Abs(ba-ra) >= 1e-14 || math.Abs(bc-rc) >= 1e-14 {
		panic("inverse mismatch")
	}
	return u + 2*j + 3*k + .08*sector + .3*d + .7*q + .03*back
}

func hyp(x, y float64) float64 {
	a, b := math.Abs(x), math.Abs(y)
	h := math.Max(a, b)
	if h == 0 {
		return 0
	}
	r := math.Min(a, b) / h
	return h * math.Sqrt(1+r*r)
}
func volt(w, d, q float64) float64 { return hyp(.12*d-w*(.008*q), .12*q+w*(.004*d+.09)) }
func cq(d float64) float64         { return math.Sqrt(math.Max(0, 30-math.Abs(d))) * math.Sqrt(30+math.Abs(d)) }
func fac(d float64) float64        { return .09 + (.004-.008)*d }
func avail(w, d float64) float64 {
	v, s := volt(w, d, 0), hyp(.12, w*.008)
	j := ((.12 / s) * (w * math.Abs(fac(d)))) / 50
	gap := math.Max(0, ((50-v)/50)*(1+v/50))
	root := j + hyp(j, math.Sqrt(gap))
	if gap <= 0 {
		return 0
	}
	return math.Min(cq(d), (gap/root)*(50/s))
}
func obj(w, d float64) float64 { return math.Abs(fac(d)) * avail(w, d) }
func golden(w, a, b float64) float64 {
	lo, hi := .3819660112501051, .6180339887498949
	c, d := a+lo*(b-a), a+hi*(b-a)
	fc, fd := obj(w, c), obj(w, d)
	for j := 0; j < 80 && a != b && c != d; j++ {
		if fc < fd {
			a, c, fc = c, d, fd
			d = a + hi*(b-a)
			fd = obj(w, d)
		} else {
			b, d, fd = d, c, fc
			c = a + lo*(b-a)
			fc = obj(w, c)
		}
	}
	if fc > fd {
		return c
	}
	return d
}
func envelope(w float64) dq {
	s := ((.004 - .008) * 30) / .09
	d := 30 * ((2 * s) / (1 + hyp(1, 2.8284271247461903*s)))
	q := cq(d)
	if volt(w, d, q) <= 50 {
		return dq{d, q}
	}
	ws, wf := w*.004, w*.09
	k := hyp(.12, ws)
	bottom, center := wf*(.12/k), (wf/k)*(-ws/k)
	rad := (50 / k) * math.Sqrt(((50-bottom)/50)*(1+bottom/50))
	a, b, z := math.Max(-30, center-rad), math.Min(30, center+rad), -.09/(.004-.008)
	if z > a && z < b {
		d = golden(w, a, z)
		t := golden(w, z, b)
		if obj(w, d) <= obj(w, t) {
			d = t
		}
	} else {
		d = golden(w, a, b)
	}
	q = avail(w, d)
	if fac(d) < 0 {
		q = -q
	}
	return dq{d, q}
}
func mtpa(goal float64) dq {
	dl, base := .004-.008, (goal/6)/.09
	a := math.Abs((dl / .09) * base)
	lo, hi, y := 0.0, math.Sqrt(a), 0.0
	if a < 1 {
		hi = a * a
	}
	for i := 86; i >= 0; i-- {
		y = lo + .5*(hi-lo)
		z := 1 + y
		if i == 0 || y == lo || y == hi {
			break
		}
		if math.Sqrt(y)*(z*math.Sqrt(z)) < a {
			lo = y
		} else {
			hi = y
		}
	}
	q := base / (1 + y)
	return dq{((dl * q) * q) / (.09 * (1 + y)), q}
}
func motor(i int) float64 {
	s, goal := float64(i%503), 1+float64(i%119)*.09375
	w := 4 * s
	a, b := mtpa(goal), envelope(w)
	t, amps, v := 6*b.q*fac(b.d), hyp(b.d, b.q), volt(w, b.d, b.q)
	if math.Abs(6*a.q*fac(a.d)-goal) > 1e-13 || amps > 30.0000000000001 || v > 50.0000000000001 {
		panic("motor limits")
	}
	p, loss := t*s, (1.5*.12)*(amps*amps)
	return a.q - .5*a.d + t + .2*b.q + .3*(p/(p+loss))
}
func sweep(f func(int) float64, n int) (sum uint32) {
	for i := 0; i < n; i++ {
		sum += uint32(1+i%1021) * uint32(f(i)*10000+.123456789)
	}
	return
}
func main() {
	a0, b0, c0 := sweep(conv, 20000), sweep(pwm, 50000), sweep(motor, 15000)
	s := time.Now()
	a := sweep(conv, 20000)
	m := time.Now()
	b := sweep(pwm, 50000)
	e := time.Now()
	c := sweep(motor, 15000)
	f := time.Now()
	if a != a0 || b != b0 || c != c0 {
		panic("unstable checksum")
	}
	fmt.Println(m.Sub(s).Nanoseconds(), e.Sub(m).Nanoseconds(), f.Sub(e).Nanoseconds(), a, b, c)
}
