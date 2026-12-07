// Matched crystallography benchmark with native integers and binary64 arithmetic.
package main

import (
	"fmt"
	"math"
	"time"
)

const pi float64 = 3.141592653589793

type cell [6]float64
type xyz [3]float64
type site struct {
	el int
	p  xyz
	b  float64
}
type phase struct {
	c     cell
	sites []site
}
type peak struct{ angle, weight float64 }

var ff = [4][9]float64{
	{6.2915, 3.0353, 1.9891, 1.541, 2.4386, 32.3337, .6785, 81.6937, 1.1407},
	{13.338, 7.1676, 5.6158, 1.6735, 3.5828, .247, 11.3966, 64.8126, 1.191},
	{6.4202, 1.9002, 1.5936, 1.9646, 3.0387, .7426, 31.5472, 85.0886, 1.1151},
	{3.0485, 2.2868, 1.5463, .867, 13.2771, 5.7011, .3239, 32.9089, .2508},
}
var fcc = []xyz{{0, 0, 0}, {0, .5, .5}, {.5, 0, .5}, {.5, .5, 0}}
var al = []xyz{{0, 0, .3522}, {0, 0, -.3522}, {0, 0, .8522}, {0, 0, .1478}}
var ox = []xyz{{.306, 0, .25}, {0, .306, .25}, {-.306, -.306, .25}, {-.306, 0, .75}, {0, -.306, .75}, {.306, .306, .75}}
var center = []xyz{{0, 0, 0}, {2. / 3, 1. / 3, 1. / 3}, {1. / 3, 2. / 3, 2. / 3}}

func sq(x float64) float64 { return x * x }
func cellcos(x float64) float64 {
	if x == pi/2 {
		return 0
	}
	return math.Cos(x)
}
func sumError(a, b, s float64) float64 { v := s - a; return (a - (s - v)) + (b - v) }
func complement(s, e float64) float64  { return (pi/2 - .5*s) + (6.123233995736766e-17 - .5*e) }
func gap(a, b, c float64) float64 {
	if a < b {
		return .5 * (a + (b - c))
	}
	return .5 * (b + (a - c))
}
func direct(a, b, c, alpha, beta, gamma float64) cell {
	sg, cb, cg := math.Sin(gamma), cellcos(beta), cellcos(gamma)
	ab := alpha + beta
	sum := ab + gamma
	s := .5 * sum
	err := sumError(alpha, beta, ab)
	t := s
	if s > pi/2 {
		t = 2 * complement(s, .5*(err+sumError(ab, gamma, sum)))
	}
	ortho := alpha == pi/2 && beta == pi/2
	z := c
	if !ortho {
		z = c * (math.Sqrt(4*math.Sin(t)*math.Sin(gap(beta, gamma, alpha))*(math.Sin(gap(alpha, gamma, beta))*math.Sin(gap(alpha, beta, gamma)))) / sg)
	}
	d, gh := .5*(alpha-beta), .5*gamma
	y := cellcos(alpha)
	if !ortho && gamma != pi/2 {
		if gamma < pi/2 {
			y = 2 * (cb*sq(math.Sin(gh)) - math.Sin(.5*ab)*math.Sin(d))
		} else {
			y = 2 * (math.Sin(complement(ab, err))*math.Cos(d) - cb*sq(math.Cos(gh)))
		}
	}
	return cell{a, b * cg, b * sg, c * cb, c * (y / sg), z}
}
func motif(ss []site, el int, m []xyz, t xyz, b float64) []site {
	for _, p := range m {
		ss = append(ss, site{el, xyz{p[0] + t[0], p[1] + t[1], p[2] + t[2]}, b})
	}
	return ss
}
func fixtures() ([3]phase, [4]cell) {
	p := [3]phase{{c: direct(5.431, 5.431, 5.431, pi/2, pi/2, pi/2)}, {c: direct(3.615, 3.615, 3.615, pi/2, pi/2, pi/2)}, {c: direct(4.759, 4.759, 12.991, pi/2, pi/2, 2*pi/3)}}
	p[0].sites = motif(motif(nil, 0, fcc, xyz{}, 0), 0, fcc, xyz{.25, .25, .25}, 0)
	p[1].sites = motif(nil, 1, fcc, xyz{}, 0)
	for _, t := range center {
		p[2].sites = motif(motif(p[2].sites, 2, al, t, .35), 3, ox, t, .5)
	}
	var c [4]cell
	for i := range c {
		c[i] = direct(4.1+.1*float64(i), 5.3, 6.7, 1.02, 1.28+.03*float64(i), 1.39)
	}
	return p, c
}
func reciprocal(c cell) cell {
	ax, by, cz := 2*pi/c[0], 2*pi/c[2], 2*pi/c[5]
	ay := -c[1] * ax / c[2]
	az, bz := -(c[3]*ax+c[4]*ay)/c[5], -c[4]*by/c[5]
	return cell{ax, ay, by, az, bz, cz}
}
func frac(x float64) float64 { return x - math.Trunc(x) }
func power(ss []site, h, k, l, s float64) float64 {
	re, im, er, ei := 0.0, 0.0, 0.0, 0.0
	for _, a := range ss {
		p := frac(frac(h*frac(a.p[0])) + frac(k*frac(a.p[1])) + frac(l*frac(a.p[2])))
		if p > .5 {
			p -= 1
		}
		if p < -.5 {
			p += 1
		}
		var rr, ii float64
		switch p {
		case 0:
			rr = 1
		case .5, -.5:
			rr = -1
		case .25:
			ii = 1
		case -.25:
			ii = -1
		default:
			rr, ii = math.Cos(2*pi*p), math.Sin(2*pi*p)
		}
		c := ff[a.el]
		f := (c[0]*math.Exp(-c[4]*s) + c[1]*math.Exp(-c[5]*s) + c[2]*math.Exp(-c[6]*s) + c[3]*math.Exp(-c[7]*s) + c[8]) * math.Exp(-a.b*s)
		u, v := f*rr-er, f*ii-ei
		nr, ni := re+u, im+v
		er, ei, re, im = (nr-re)-u, (ni-im)-v, nr, ni
	}
	return sq(re) + sq(im)
}
func mergeSort(a, tmp []peak) {
	n := len(a)
	if n < 2 {
		return
	}
	m := n / 2
	mergeSort(a[:m], tmp[:m])
	mergeSort(a[m:], tmp[m:])
	i, j := 0, m
	for k := range a {
		if i < m && (j == n || a[i].angle <= a[j].angle) {
			tmp[k] = a[i]
			i++
		} else {
			tmp[k] = a[j]
			j++
		}
	}
	copy(a, tmp)
}
func extent(d, s, wave float64) int { x := 2 * s * d / wave; return int(x + 1e-12*(1+x)) }
func pattern(p phase, wave float64, points int) float64 {
	c, b := p.c, reciprocal(p.c)
	s := math.Sin(50 * pi / 180)
	hm, km, lm := extent(c[0], s, wave), extent(math.Sqrt(sq(c[1])+sq(c[2])), s, wave), extent(math.Sqrt(sq(c[3])+sq(c[4])+sq(c[5])), s, wave)
	var buf, tmp [2048]peak
	n := 0
	for h := 0; h <= hm; h++ {
		for k := -km; k <= km; k++ {
			for l := -lm; l <= lm; l++ {
				if h == 0 && (k < 0 || (k == 0 && l <= 0)) {
					continue
				}
				fh, fk, fl := float64(h), float64(k), float64(l)
				s0 := math.Sqrt(sq(b[0]*fh)+sq(b[1]*fh+b[2]*fk)+sq(b[3]*fh+b[4]*fk+b[5]*fl)) / (4 * pi)
				t := s0 * wave
				if t <= 0 || t >= 1 {
					continue
				}
				ang := math.Atan2(t, math.Sqrt((1-t)*(1+t))) * (360 / pi)
				if ang < 10 || ang > 100 {
					continue
				}
				f, t2 := power(p.sites, fh, fk, fl, sq(s0)), sq(t)
				if f > 1e-26 {
					buf[n] = peak{ang, 2 * f * (1 + sq(1-2*t2)) / (t2 * math.Sqrt((1-t)*(1+t)))}
					n++
				}
			}
		}
	}
	a := buf[:n]
	mergeSort(a, tmp[:n])
	m := 0
	for _, p := range a {
		if m > 0 && p.angle-a[m-1].angle <= 1e-9 {
			a[m-1].weight += p.weight
		} else {
			a[m] = p
			m++
		}
	}
	ga, lo := .65*.9394372786996513/.17, .35*.6366197723675814/.17
	sum := 0.0
	for i := 0; i < points; i++ {
		x, y := 10+.0225*float64(i), 0.0
		for _, p := range a[:m] {
			u := sq((x - p.angle) / .17)
			y += p.weight * (ga*math.Exp(-2.772588722239781*u) + lo/(1+4*u))
		}
		sum += float64(1+i%17) * y
	}
	return sum
}
func powder(p [3]phase, n, points int) float64 {
	s := 0.0
	for i := 0; i < n; i++ {
		w, v := 1.540598+.00001*float64(i), 0.0
		for _, a := range p {
			v += pattern(a, w, points)
		}
		s += v
	}
	return s
}
func diff(i, a, b, c, d int) float64 { return float64((i*a+b)%1009)/1009 - float64((i*c+d)%1009)/1009 }
func image(c cell, x, y, z float64) float64 {
	x -= math.Round(x)
	y -= math.Round(y)
	z -= math.Round(z)
	best := math.Inf(1)
	for i := -1; i <= 1; i++ {
		for j := -1; j <= 1; j++ {
			for k := -1; k <= 1; k++ {
				u, v, w := x+float64(i), y+float64(j), z+float64(k)
				d := sq(c[0]*u+c[1]*v+c[3]*w) + sq(c[2]*v+c[4]*w) + sq(c[5]*w)
				if d < best {
					best = d
				}
			}
		}
	}
	return math.Sqrt(best)
}
func pairs(cs [4]cell, n int) float64 {
	s := 0.0
	for i := 0; i < n; i++ {
		c := cs[i&3]
		b := reciprocal(c)
		s += image(c, diff(i, 17, 29, 37, 11), diff(i, 31, 7, 67, 3), diff(i, 41, 5, 73, 19)) + .125*(b[0]+b[1]+b[3]+b[2]+b[4]+b[5])
	}
	return s
}
func graphene(x, y float64) float64 {
	u, v := .8660254037844386*x, 1.5*y
	d := math.Abs(u) - 2.0943951023931953
	r := 1 + 2*math.Cos(u)
	if math.Abs(d) < .125 {
		r = -4 * math.Sin(.5*(math.Abs(u)+2.0943951023931953)) * math.Sin(.5*d)
	}
	return math.Hypot(r-2*sq(math.Sin(.5*v)), math.Sin(v))
}
func bin(x float64) int { return int((x + 12.51) / .3967) }
func dos(n int) int {
	var h [320]int
	step := 2 * pi / float64(n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			x, y, z := step*float64(i)-pi, step*float64(j)-pi, step*float64((i*31+j*17)%n)-pi
			g := graphene((x-y)*.5773502691896258, (x+y)/3)
			u, v, w := y+z, x+z, x+y
			a, b, c := math.Cos(.5*(u-x)), math.Cos(.5*(v-y)), math.Cos(.5*(w-z))
			h[bin(-g)]++
			h[64+bin(g)]++
			h[128+bin(-2*(math.Cos(x)+math.Cos(y)+math.Cos(z)))]++
			h[192+bin(-8*(math.Cos(.5*u)*math.Cos(.5*v)*math.Cos(.5*w)))]++
			h[256+bin(-4*(a*b+b*c+c*a))]++
		}
	}
	s := 0
	for i, v := range h {
		s += (i + 1) * v
	}
	return s
}

var gn = [...]float64{.1252334085114689, .3678314989981802, .5873179542866175, .7699026741943047, .9041172563704749, .9815606342467192}
var gw = [...]float64{.24914704581340277, .2334925365383548, .20316742672306592, .16007832854334622, .10693932599531843, .04717533638651183}
var scales = [...]float64{.0001, .001, .01, .1, 1, 10, 100, 1000}

func cvNode(t, y float64) float64 {
	x := t * y
	z := sq(x)
	var u float64
	if x < .5 {
		u = 1 - .5*x + z*(.08333333333333333+z*(-.001388888888888889+z*(.00003306878306878307+z*(-8.267195767195768e-7+z*(2.08767569878681e-8+z*(-5.284190138687493e-10+z*1.338253653068468e-11))))))
	} else {
		e := math.Exp(-x)
		u = x * e / (1 - e)
	}
	return sq(t) * (u * (u + x))
}
func cv(y float64) float64 {
	if y >= 50 {
		r := 1 / y
		return 233.78181848160585 * (sq(r) * r)
	}
	if y < .01 {
		z := sq(y)
		return 3 * (1 + z*(-.05+z*(.0017857142857142857-z*.00005511463844797178)))
	}
	n := int(1 + .5*y)
	step := 1 / float64(n)
	half, sum := .5*step, 0.0
	for i := 0; i < n; i++ {
		m, v := step*(.5+float64(i)), 0.0
		for j, node := range gn {
			d := half * node
			v += gw[j] * (cvNode(m-d, y) + cvNode(m+d, y))
		}
		sum += v
	}
	return 9 * (half * sum)
}
func heat(n int) float64 {
	s := 0.0
	for i := 0; i < n; i++ {
		s += cv(1 / (scales[i/1250] * (1 + .0072*float64(i%1250))))
	}
	return s
}
func main() {
	p, c := fixtures()
	warm := powder(p, 1, 4000) + pairs(c, 500) + float64(dos(20)) + heat(500)
	if !(warm > 0) {
		panic("invalid warmup")
	}
	t0 := time.Now()
	a := int64(math.Round(.01 * powder(p, 50, 4000)))
	t1 := time.Now()
	b := int64(math.Round(1000 * pairs(c, 25000)))
	t2 := time.Now()
	d := int64(dos(200)) + int64(math.Round(1000*heat(10000)))
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, d)
}
