// Matched scalar FLRW, TOV and Voigt baselines. All numerical state is binary64.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type Pair [2]float64
type Triple [3]float64

func fail() { panic("stellar integration budget exceeded") }

var NODES = [...]float64{
	0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363,
}
var WEIGHTS = [...]float64{
	0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
}
var COEF = [...]float64{
	-3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17, 4.336469876763116e-17,
	2.10357809007448e-17, 7.068313479639792e-20, 3.859105048166247e-16, 7.253797548522926e-16,
	-1.8792328220691556e-15, -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
	-3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14, 2.2154187772000165e-12,
	3.4253340904418414e-12, -1.1935451266839411e-11, -4.386586767527037e-11, 2.162200234796574e-11,
	3.8794220773032034e-10, 5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
	-6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07, 1.949433746724146e-07,
	-1.9445657790098968e-06, -9.475638240450828e-06, -1.905446161911202e-05, 1.7506316371117585e-05,
	0.0003078691364088904, 0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
	0.03586136998337668, 0.07895589553470005, 0.1578633044338047, 0.2897998907960481,
	0.49225702391399057, 0.7780624191484228, 1.149220464539778, 1.5913084691178003,
	2.0707599716742915, 2.5370484874446904, 2.9304498956237564, 3.194064589395071,
}

func lost(s float64) float64 {
	if s < 0.001 {
		return (s * (1.0 + (s * ((-0.5) + (s * (0.16666666666666666 + (s * ((-0.041666666666666664) + (s * 0.008333333333333333)))))))))
	}
	return (1.0 - math.Exp((-s)))
}

func inv_e2(s float64) float64 {
	var od float64 = (1.0 - ((0.31 + 9e-05) + 0.04))
	var p float64 = (1.0 + (3.0 * ((-0.88) + 0.23)))
	return (1.0 / math.Sqrt(((((0.31 * math.Exp(s)) + (9e-05 * math.Exp((2.0 * s)))) + 0.04) + (od * math.Exp(((p * s) - ((3.0 * 0.23) * lost(s))))))))
}

func gauss(lo float64, hi float64) Pair {
	var h float64 = (0.5 * (hi - lo))
	var mid float64 = (lo + h)
	var dc float64 = 0.0
	var tl float64 = 0.0
	var j int64 = 0
	for j < 4 {
		var d float64 = (h * NODES[j])
		var l float64 = (mid - d)
		var u float64 = (mid + d)
		var a float64 = inv_e2(l)
		var b float64 = inv_e2(u)
		dc = (dc + (WEIGHTS[j] * (a + b)))
		tl = (tl + (WEIGHTS[j] * ((a * math.Exp((-l))) + (b * math.Exp((-u))))))
		j = (j + 1)
	}
	return Pair{(h * dc), (h * tl)}
}

func integrate(lo float64, hi float64, d0 float64, t0 float64) Pair {
	var mid float64 = (lo + (0.5 * (hi - lo)))
	var a Pair = gauss(lo, mid)
	var b Pair = gauss(mid, hi)
	var dc float64 = (a[0] + b[0])
	var tl float64 = (a[1] + b[1])
	if (math.Abs((d0 - dc)) <= (3e-15 * dc)) && (math.Abs((t0 - tl)) <= (3e-15 * tl)) {
		return Pair{dc, tl}
	}
	var l Pair = integrate(lo, mid, a[0], a[1])
	var r Pair = integrate(mid, hi, b[0], b[1])
	return Pair{(l[0] + r[0]), (l[1] + r[1])}
}

func hash_lane(h int64, v float64, scale float64) int64 {
	var q int64 = int64(((v * scale) + 0.25))
	return (((h ^ q) * 16777619) & 4294967295)
}

func catalog_row(i int64, h int64) int64 {
	var z float64 = (0.01 + (float64(i) / 3072.0))
	var a float64 = (1.0 + z)
	var end float64 = (math.Log(a) * (z / (a - 1.0)))
	var p Pair = gauss(0.0, end)
	var q Pair = integrate(0.0, end, p[0], p[1])
	var chi float64 = q[0]
	var u float64 = (chi * (0.04 * chi))
	var x float64 = math.Sqrt(u)
	var trans float64 = 0.0
	var shape float64 = 0.0
	if u < 0.01 {
		trans = (chi * (1.0 + (u * (0.16666666666666666 + (u * (0.008333333333333333 + (u * (0.0001984126984126984 + (u * 2.7557319223985893e-06)))))))))
	} else {
		var em float64 = math.Exp(x)
		trans = ((0.5 * (em - (1.0 / em))) / math.Sqrt(0.04))
	}
	if x < 0.1 {
		shape = (0.3333333333333333 + (u * (0.06666666666666667 + (u * (0.006349206349206349 + (u * (0.0003527336860670194 + (u * 1.282667949334616e-05))))))))
	} else {
		var ev float64 = math.Exp((2.0 * x))
		shape = (((0.5 * (ev - (1.0 / ev))) - (2.0 * x)) / (4.0 * (x * u)))
	}
	var dh float64 = (299792.458 / 67.66)
	var dc float64 = (dh * chi)
	var dm float64 = (dh * trans)
	var dl float64 = (a * dm)
	var vol float64 = ((12.566370614359172 * (dc * (dc * dc))) * shape)
	var mag float64 = (25.0 + (2.171472409516259 * math.Log(dl)))
	var t float64 = (q[1] * (977.7922216807892 / 67.66))
	h = hash_lane(h, dc, 1000.0)
	h = hash_lane(h, dm, 1000.0)
	h = hash_lane(h, dl, 1000.0)
	h = hash_lane(h, (dm / a), 1000.0)
	h = hash_lane(h, mag, 1000000.0)
	h = hash_lane(h, vol, 1e-05)
	return hash_lane(h, t, 1000000.0)
}

func radial(r float64, th float64, v float64, sigma float64) Pair {
	var u float64 = math.Max(0.0, th)
	var sn float64 = (2.0 * sigma)
	var r2 float64 = (r * r)
	var dv float64 = (r2 * (u * (1.0 + (sigma * u))))
	var den float64 = (r2 * (1.0 - ((2.0 * sn) * (v / r))))
	var num float64 = ((1.0 + (sn * u)) * (v + ((sigma * u) * (r2 * (r * u)))))
	return Pair{((-num) / den), dv}
}

func deriv(x float64, y float64, v float64, sigma float64, theta0 float64) Pair {
	if theta0 == 0.0 {
		return radial(x, y, v, sigma)
	}
	var s2 float64 = (x * x)
	var p Pair = radial(y, (theta0 * (s2 * s2)), v, sigma)
	var dr float64 = (((4.0 * theta0) * (x * s2)) / p[0])
	return Pair{dr, (dr * p[1])}
}

func rk4(x float64, y float64, v float64, h float64, sigma float64, s float64) Pair {
	var half float64 = (0.5 * h)
	var mid float64 = (x + half)
	var a Pair = deriv(x, y, v, sigma, s)
	var b Pair = deriv(mid, (y + (half * a[0])), (v + (half * a[1])), sigma, s)
	var c Pair = deriv(mid, (y + (half * b[0])), (v + (half * b[1])), sigma, s)
	var d Pair = deriv((x + h), (y + (h * c[0])), (v + (h * c[1])), sigma, s)
	return Pair{(y + ((h / 6.0) * ((a[0] + d[0]) + (2.0 * (b[0] + c[0]))))), (v + ((h / 6.0) * ((a[1] + d[1]) + (2.0 * (b[1] + c[1])))))}
}

func rk_pair(x float64, y float64, v float64, h float64, sigma float64, s float64) Triple {
	var half float64 = (0.5 * h)
	var a Pair = rk4(x, y, v, h, sigma, s)
	var b Pair = rk4(x, y, v, half, sigma, s)
	var c Pair = rk4((x + half), b[0], b[1], half, sigma, s)
	var dy float64 = (c[0] - a[0])
	var dv float64 = (c[1] - a[1])
	var e float64 = math.Max((math.Abs(dy) / (1e-300 + math.Abs(c[0]))), (math.Abs(dv) / (1e-300 + math.Abs(c[1]))))
	return Triple{(c[0] + (dy / 15.0)), (c[1] + (dv / 15.0)), e}
}

func star_row(i int64, h0 int64) int64 {
	var pc float64 = (0.0001 + (float64(i) / 2048.0))
	var rho float64 = math.Exp((math.Log(pc) / 2.0))
	var sigma float64 = (pc / rho)
	var sn float64 = (2.0 * sigma)
	var v3 float64 = ((1.0 + sigma) / 3.0)
	var t2 float64 = ((-0.5) * ((1.0 + sn) * (v3 + sigma)))
	var x float64 = (0.0001 / math.Sqrt((1.0 - t2)))
	var x2 float64 = (x * x)
	var y float64 = (1.0 + (t2 * x2))
	var v float64 = ((x * x2) * (v3 + (x2 * ((0.2 * t2) * (1.0 + sn)))))
	var h float64 = (0.25 * x)
	var left int64 = 65536
	for (y >= 0.125) && (left > 0) {
		var hd float64 = math.Min(h, (20.0 - x))
		var p Triple = rk_pair(x, y, v, hd, sigma, 0.0)
		if (p[2] > 4e-13) || (p[0] <= 0.0) || (p[0] > y) || (p[1] < v) {
			h = (0.5 * hd)
		} else {
			x = (x + hd)
			y = p[0]
			v = p[1]
			if p[2] < 1.25e-14 {
				h = (2.0 * hd)
			} else {
				h = hd
			}
		}
		left = (left - 1)
	}
	var z float64 = 1.0
	h = 0.0625
	for (z > 0.0) && (left > 0) {
		var d float64 = math.Min(h, z)
		var q Triple = rk_pair(z, x, v, (-d), sigma, y)
		if (q[2] > 4e-13) || (q[0] < x) || (q[1] < v) {
			h = (0.5 * d)
		} else {
			z = (z - d)
			x = q[0]
			v = q[1]
			if q[2] < 1.25e-14 {
				h = (2.0 * d)
			} else {
				h = d
			}
		}
		left = (left - 1)
	}
	if (left == 0) || (x > 20.0) {
		fail()
	}
	var a float64 = (0.28209479177387814 * (math.Sqrt(sn) / math.Sqrt(rho)))
	h0 = hash_lane(h0, (a * x), 1000000.0)
	h0 = hash_lane(h0, (a * (sn * v)), 1000000.0)
	h0 = hash_lane(h0, ((2.0 * sn) * (v / x)), 1000000.0)
	h0 = hash_lane(h0, x, 1000000.0)
	return hash_lane(h0, v, 1000000.0)
}

func core(a float64, x float64) float64 {
	var dr float64 = (5.825901260487881 + a)
	var sw bool = (dr < x)
	var r float64
	if sw {
		r = ((-dr) / x)
	} else {
		r = ((-x) / dr)
	}
	var u0 float64
	if sw {
		u0 = ((-1.0) / x)
	} else {
		u0 = (1.0 / dr)
	}
	var den float64 = (1.0 + (r * r))
	var ar float64
	if sw {
		ar = ((u0 * r) / den)
	} else {
		ar = (u0 / den)
	}
	var ai float64
	if sw {
		ai = ((-u0) / den)
	} else {
		ai = (((-u0) * r) / den)
	}
	var u float64 = ((11.651802520975762 * ar) - 1.0)
	var v float64 = (11.651802520975762 * ai)
	var p float64 = 0.0
	var q float64 = 0.0
	var i int64 = 0
	for i < 48 {
		var s float64 = ((v * p) + (u * q))
		p = (((u * p) - (v * q)) + COEF[i])
		q = s
		i = (i + 1)
	}
	var wr float64 = ((p * ((ar * ar) - (ai * ai))) - (q * (2.0 * (ar * ai))))
	return math.Max(0.0, (0.5641895835477563 * (ar + (3.544907701811032 * wr))))
}

func wing(a float64, u float64) float64 {
	var s float64 = math.Max(a, u)
	var x float64 = (u / s)
	var y float64 = (a / s)
	var d float64 = ((x * x) + (y * y))
	var b float64 = ((x / d) / s)
	var a0 float64 = ((y / d) / s)
	var w float64 = (0.5 * ((b * b) - (a0 * a0)))
	var w0 float64 = (-(a0 * (a0 * b)))
	var re float64 = 1.0
	var im float64 = 0.0
	var total float64 = 1.0
	var i int64 = 1
	for i < 13 {
		var mul float64 = float64(((2 * i) - 1))
		var p float64 = (mul * ((re * w) - (im * w0)))
		var q float64 = (mul * ((im * w) - (re * b)))
		re = p
		im = q
		total = (total + (p - (b * q)))
		i = (i + 1)
	}
	return (a0 * (0.5641895835477563 * total))
}

func spectrum_row(i int64, h int64) int64 {
	var k int64 = (1 + (i / 1000))
	var a float64
	if (k % 8) != 0 {
		a = (float64(k) / 256.0)
	} else {
		a = float64(k)
	}
	var x float64
	if (i % 2) == 0 {
		x = (float64((i % 1000)) / 80.0)
	} else {
		x = float64((i % 1000))
	}
	var p float64
	if math.Max(a, x) > 12.0 {
		p = wing(a, x)
	} else {
		p = core(a, x)
	}
	return hash_lane(h, p, 10000000.0)
}

func catalog() int64 {
	var h int64 = 2166136261
	var i int64 = 0
	for i < 25000 {
		h = catalog_row(i, h)
		i = (i + 1)
	}
	return h
}

func stars() int64 {
	var h int64 = 2166136261
	var i int64 = 0
	for i < 200 {
		h = star_row(i, h)
		i = (i + 1)
	}
	return h
}

func spectrum() int64 {
	var h int64 = 2166136261
	var i int64 = 0
	for i < 100000 {
		h = spectrum_row(i, h)
		i = (i + 1)
	}
	return h
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var work func() int64
	switch os.Args[1] {
	case "catalog":
		work = catalog
	case "stars":
		work = stars
	case "spectrum":
		work = spectrum
	default:
		os.Exit(2)
	}
	start := time.Now()
	digest := work()
	fmt.Printf("%.9f %d\n", float64(time.Since(start).Nanoseconds())/1e6, digest)
}
