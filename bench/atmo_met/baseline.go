// Scalar binary64 atmospheric comparison arm. See baseline.py for the common algorithm.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

// Only the selected branch is evaluated, notably for the shorter absorption array.
func pick(t bool, yes, no func() float64) float64 {
	if t {
		return yes()
	}
	return no()
}

var E = [...]float64{2.6264836340240917e-11, 1.8232522867668653e-08, 3.0290772846152594e-06, 0.0001835837919508657, 0.005316161392268461, 0.0881144041618458, 0.9423699642551805, 6.965760091147332, 37.666998017875926, 159.95360331809957, 561.9822563330814, 1689.4688985265, 4458.44710914939, 10545.480905921286}
var K = [...]float64{-1.004399951265423, -0.5554980596814857, -0.28801300488756165, -0.13430897486099905, -0.05376054445420236, -0.02089051273796311, -0.019170950383433413, -0.03758806693420663, -0.06864517791747653, -0.10715447892169788, -0.149481027111531, -0.19305588246110725, -0.23605471404782422, -0.2771810191012113}

func sat(temp float64) (float64, float64) {
	var i int = (int((temp * 0.0625)) - 7)
	var base float64 = float64((112 + (16 * i)))
	var d float64 = (temp - base)
	var v float64 = (d / (base * temp))
	var z float64 = ((d / base) / (2.0 + (d / base)))
	var z2 float64 = (z * z)
	var l float64 = ((2.0 * z) * (1.0 + (z2 * (0.3333333333333333 + (z2 * (0.2 + (z2 * (0.14285714285714285 + (z2 * (0.1111111111111111 + (z2 * (0.09090909090909091 + (z2 / 13)))))))))))))
	var h0 float64 = math.Tanh((0.0415 * (base - 218.8)))
	var hd float64 = math.Tanh((0.0415 * d))
	var dh float64 = ((hd * ((1.0 - h0) * (1.0 + h0))) / (1.0 + (h0 * hd)))
	var h float64 = (h0 + dh)
	var db float64 = (((1331.22 * v) - (9.44523 * l)) + (0.014025 * d))
	var da float64 = (((6763.22 * v) - (4.21 * l)) + (0.000367 * d))
	var inv float64 = (1.0 / temp)
	var inv2 float64 = (inv * inv)
	var ap float64 = (((6763.22 * inv2) - (4.21 * inv)) + 0.000367)
	var bp float64 = (((1331.22 * inv2) - (9.44523 * inv)) + 0.014025)
	var hp float64 = (0.0415 * ((1.0 - h) * (1.0 + h)))
	var e float64 = pick((temp == 273.16), func() float64 { return 611.657 }, func() float64 { return (E[i] * math.Exp((da + ((dh * K[i]) + (h * db))))) })
	return e, (e * (ap + ((h * bp) + (hp * (K[i] + db)))))
}

func press(t0 float64) float64 {
	e, _ := sat(t0)
	return e
}

func ratio(p float64, e float64) float64 {
	return (0.621945 * (e / (p - e)))
}

func residual(x float64, kind int, temp float64, p float64, e0 float64, w float64) (float64, float64) {
	e, de := sat(x)
	if kind == 0 {
		return (e - e0), de
	}
	if kind == 1 {
		var ep float64 = (e0 * math.Pow((x/temp), 3.497648493293851))
		return (e - ep), (de - (ep * (3.497648493293851 / x)))
	}
	var c float64 = (1004.0 + (1860.0 * w))
	var latent float64 = (2501000.0 - (2326.0 * (x - 273.15)))
	var gap float64 = (p - e)
	var dw float64 = (0.621945 * (((p / (p - e0)) * (e - e0)) / gap))
	var der float64 = ((0.621945 / gap) * ((p / gap) * de))
	return ((x - temp) + (dw * (latent / c))), (1.0 + (((latent * der) - (2326.0 * dw)) / c))
}

func root(kind int, temp float64, p float64, e float64, w float64) float64 {
	var lo float64 = 123.0
	var hi float64 = temp
	fl, _ := residual(lo, kind, temp, p, e, w)
	fh, _ := residual(hi, kind, temp, p, e, w)
	if fl == 0.0 {
		return lo
	}
	if fh == 0.0 {
		return hi
	}
	if !((fl < 0.0) && (fh > 0.0)) {
		panic("invalid fixture")
	}
	var x float64 = (0.5 * (lo + hi))
	for i := 0; i < 81; i++ {
		f, df := residual(x, kind, temp, p, e, w)
		if f == 0.0 {
			return x
		}
		if f < 0.0 {
			lo = x
		} else {
			hi = x
		}
		var mid float64 = (lo + (0.5 * (hi - lo)))
		var y float64 = (x - (f / df))
		if (mid == lo) || (mid == hi) || (i == 80) {
			fl, _ = residual(lo, kind, temp, p, e, w)
			fh, _ = residual(hi, kind, temp, p, e, w)
			return pick(((-fl) < fh), func() float64 { return lo }, func() float64 { return hi })
		}
		x = pick(((lo < y) && (y < hi)), func() float64 { return y }, func() float64 { return mid })
	}
	return x
}

func psychro_cell(i int) float64 {
	var temp float64 = (268.0 + (0.067 * float64((i % 811))))
	var p float64 = (70000.0 + (137.0 * float64((i % 251))))
	var rh float64 = (0.15 + (0.001 * float64((i % 850))))
	var es float64 = press(temp)
	if !((p > es) && (0.0 <= rh) && (rh <= 1.0)) {
		panic("invalid fixture")
	}
	var e float64 = (rh * es)
	var w float64 = ratio(p, e)
	var tw float64 = root(2, temp, p, e, w)
	var tl float64 = root(1, temp, p, e, 0.0)
	var pl float64 = (p * math.Pow((tl/temp), 3.497648493293851))
	var td float64 = root(0, temp, p, e, 0.0)
	var bl float64 = (56.0 + (1.0 / ((1.0 / (td - 56.0)) + (math.Log((temp / td)) / 800.0))))
	var th float64 = (temp * math.Pow((100000.0/(p-e)), 0.2854))
	var x float64 = (((0.28 * w) * math.Log((temp / bl))) + ((((3036.0 / bl) - 1.78) * w) * (1.0 + (0.448 * w))))
	return (((0.001 * es) + tw) + ((0.001 * pl) + (tl + (th * math.Exp(x)))))
}

func logdepth(p float64, q float64) float64 {
	var x float64 = ((p - q) / q)
	var z float64 = (1.0 + x)
	if z == 1.0 {
		return x
	}
	return pick((x < 0.5), func() float64 { return (math.Log(z) * (x / (z - 1.0))) }, func() float64 { return math.Log((p / q)) })
}

func slope(temp float64, p float64) float64 {
	var e float64 = press(temp)
	if !((0.0 < e) && (e < p)) {
		panic("invalid fixture")
	}
	var wt float64 = (0.621945 * (e / p))
	var dt float64 = ((p - e) / p)
	return ((((287.05 * temp) * dt) + (2500000.0 * wt)) / ((1004.0 * dt) + ((13541739244.03414 / (temp * temp)) * wt)))
}

func rk4(x float64, p float64, pm float64, pe float64, h float64) float64 {
	var half float64 = (0.5 * h)
	var k1 float64 = slope(x, p)
	var k2 float64 = slope((x + (half * k1)), pm)
	var k3 float64 = slope((x + (half * k2)), pm)
	var k4 float64 = slope((x + (h * k3)), pe)
	return (x + ((h / 6.0) * ((k1 + k4) + (2.0 * (k2 + k3)))))
}

func advance(temp float64, p float64, q float64, h float64) float64 {
	var h2 float64 = (0.5 * h)
	var h4 float64 = (0.25 * h)
	var e8 float64 = math.Exp((0.125 * h))
	var p1 float64 = (p * e8)
	var p2 float64 = (p1 * e8)
	var p3 float64 = (p2 * e8)
	var p4 float64 = (p3 * e8)
	var p5 float64 = (p4 * e8)
	var p6 float64 = (p5 * e8)
	var p7 float64 = (p6 * e8)
	var v1 float64 = rk4(temp, p, p4, q, h)
	var v2 float64 = rk4(rk4(temp, p, p2, p4, h2), p4, p6, q, h2)
	var v3 float64 = rk4(rk4(rk4(rk4(temp, p, p1, p2, h4), p2, p3, p4, h4), p4, p5, p6, h4), p6, p7, q, h4)
	var a float64 = ((v2 - v1) / 15.0)
	var b float64 = ((v3 - v2) / 15.0)
	return (v3 + (((47.0 * b) - a) / 31.0))
}

func moist(temp float64, p float64, q float64) float64 {
	var d float64 = logdepth(p, q)
	var n int = (1 + int((64.0 * d)))
	var h float64 = ((-d) / float64(n))
	for i := 0; i < n; i++ {
		var x float64 = pick((i == 0), func() float64 { return p }, func() float64 { return (p * math.Exp((float64(i) * h))) })
		var y float64 = pick(((i + 1) == n), func() float64 { return q }, func() float64 { return (p * math.Exp((float64((i + 1)) * h))) })
		temp = advance(temp, x, y, h)
	}
	return temp
}

func virtual_temp(temp float64, p float64, e float64) float64 {
	return (temp / (1.0 - (0.378055 * (e / p))))
}

func split(a float64, b float64) float64 {
	var aa float64 = math.Abs(a)
	var bb float64 = math.Abs(b)
	if aa > bb {
		return (1.0 / (1.0 + (bb / aa)))
	}
	var u float64 = (aa / bb)
	return (u / (1.0 + u))
}

func areas(a float64, b float64, d float64) (float64, float64) {
	var half float64 = (143.525 * d)
	var pa bool = (a > 0.0)
	var pb bool = (b > 0.0)
	if pa == pb {
		var v float64 = ((half * a) + (half * b))
		if pa {
			return v, 0.0
		}
		return 0.0, v
	}
	var x float64 = split(a, b)
	var lo float64 = (half * (x * a))
	var hi float64 = (half * ((1.0 - x) * b))
	if pa {
		return lo, hi
	}
	return hi, lo
}

func sounding_cell(i int) float64 {
	var p0 float64 = (100000.0 + (9.0 * float64((i % 71))))
	var src float64 = (302.0 + (0.012 * float64((i % 73))))
	var p [40]float64
	var ts [40]float64
	var rh [40]float64
	var tv [40]float64
	var parcel [40]float64
	for k := 0; k < 40; k++ {
		p[k] = (p0 - (2300.0 * float64(k)))
		ts[k] = pick((k < 3), func() float64 { return (src + (0.3 * float64(k))) }, func() float64 {
			return ((src - (2.78 * float64(k))) + ((0.55 * float64(((k % 7) - 3))) + pick((k >= 35), func() float64 { return 13.0 }, func() float64 { return 0.0 })))
		})
		rh[k] = pick((k == 0), func() float64 { return 1.0 }, func() float64 { return (0.4 + (0.05 * float64((k % 6)))) })
		if !((p[k] > press(ts[k])) && (0.0 <= rh[k]) && (rh[k] <= 1.0)) {
			panic("invalid fixture")
		}
	}
	parcel[0] = src
	tv[0] = virtual_temp(src, p0, press(src))
	for k := 1; k < 40; k++ {
		parcel[k] = moist(parcel[(k-1)], p[(k-1)], p[k])
		tv[k] = virtual_temp(parcel[k], p[k], press(parcel[k]))
	}
	var a float64 = 0.0
	var cape float64 = 0.0
	var cin float64 = 0.0
	var lfc float64 = 0.0
	var el float64 = 0.0
	for k := 1; k < 40; k++ {
		var b float64 = (tv[k] - virtual_temp(ts[k], p[k], (rh[k]*press(ts[k]))))
		var d float64 = logdepth(p[(k-1)], p[k])
		var pa bool = (a > 0.0)
		var pb bool = (b > 0.0)
		var cross float64 = pick((pa != pb), func() float64 { return (p[(k-1)] * math.Exp(((-d) * split(a, b)))) }, func() float64 { return 0.0 })
		pos, neg := areas(a, b, d)
		cape += pos
		if lfc == 0.0 {
			cin += pick(pa, func() float64 { return 0.0 }, func() float64 { return neg })
			if pa || pb {
				lfc = pick(pa, func() float64 { return p[(k - 1)] }, func() float64 { return cross })
			}
		}
		if pb {
			el = 0.0
		} else {
			if pa {
				el = cross
			}
		}
		a = b
	}
	return pick((lfc > 0.0), func() float64 { return ((0.001 * (cape - cin)) + (0.0001 * (lfc + el))) }, func() float64 { return 0.0 })
}

func extinct(y float64) float64 {
	if y < 0.01 {
		return (y * (1.0 + (y * ((-0.5) + (y * (0.16666666666666666 + (y * ((-1.0 / 24.0) + (y * (0.008333333333333333 + (y * ((-1.0 / 720.0) + (y / 5040)))))))))))))
	}
	return (1.0 - math.Exp((-y)))
}

func thin(x float64, y float64, loss float64, back float64, up float64, down float64) (float64, float64, float64, float64, float64, float64) {
	var l float64 = (x * loss)
	var b float64 = (x * back)
	var a float64 = (l + b)
	var k2 float64 = (l * (a + b))
	var s float64 = (1.0 + (k2 * (0.16666666666666666 + (k2 * (0.008333333333333333 + (k2 / 5040))))))
	var c1 float64 = (0.5 + (k2 * (0.041666666666666664 + (k2 * (0.001388888888888889 + (k2 / 40320))))))
	var cm float64 = (k2 * c1)
	var tr float64 = (1.0 / (1.0 + (cm + (a * s))))
	var re float64 = (tr * (b * s))
	var ab float64 = (tr * (cm + (l * s)))
	var d float64 = (y * down)
	var u float64 = (y * up)
	var cx float64 = d
	var cy float64 = (-u)
	var cb float64 = (-y)
	var sd float64 = cx
	var su float64 = cy
	var integral float64 = (0.5 * (d - u))
	for n := 2; n < 11; n++ {
		var ni float64 = (1.0 / float64(n))
		var nx float64 = (ni * (((b * cy) - (a * cx)) + (d * cb)))
		var ny float64 = (ni * (((a * cy) - (b * cx)) - (u * cb)))
		cb = (ni * ((-y) * cb))
		sd += nx
		su += ny
		integral += ((nx + ny) / float64((n + 1)))
		cx = nx
		cy = ny
	}
	var ur float64 = ((-su) * tr)
	var path float64 = ((ur * (s + ((a + b) * c1))) + integral)
	var ad float64 = (((0.5 * loss) * extinct(y)) + (l * path))
	return re, tr, ab, ur, (sd + (re * (-su))), ad
}

func scaled(x float64, y float64, loss float64, back float64, up float64, down float64) (float64, float64, float64, float64, float64, float64) {
	if (x <= 0.015625) && (y <= 0.03125) {
		return thin(x, y, loss, back, up, down)
	}
	r, t, a, br, bd, ad := scaled((0.5 * x), (0.5 * y), loss, back, up, down)
	var b float64 = math.Exp(((-0.5) * y))
	var s float64 = (t + a)
	var v float64 = ((t / s) / (1.0 + r))
	var t2 float64 = (t * v)
	var rb float64 = (br * b)
	var ad2 float64 = ((ad * (1.0 + b)) + ((a / s) * (bd + rb)))
	return (r + (t2 * r)), t2, (a * (1.0 + (t / s))), (br + (v * ((r * bd) + rb))), ((b * bd) + (v * (bd + (r * rb)))), ad2
}

func response(tau float64, w float64, g float64, mu float64) (float64, float64, float64, float64, float64, float64, float64) {
	if !((tau > 0.0) && (w > 0.0) && (w <= 1.0) && (g > 0.0) && (g < 1.0)) {
		panic("invalid fixture")
	}
	var df float64 = ((1.0 - g) * (1.0 + g))
	var gt float64 = (g / (1.0 + g))
	var ow float64 = (w * df)
	var los float64 = (1.0 - w)
	var s float64 = (ow + los)
	var v float64 = (ow / s)
	var l float64 = (los / s)
	var b float64 = ((0.75 * (v * (1.0 - gt))) - (0.25 * l))
	var f float64 = (0.5 - (0.75 * (gt * mu)))
	var x float64 = (tau * s)
	var y float64 = (x / mu)
	rr, tt, aa, rd, td, ad := scaled(x, y, (2.0 * l), pick((b > 0.0), func() float64 { return b }, func() float64 { return 0.0 }), (v * f), (v * (1.0 - f)))
	return rr, tt, aa, rd, td, ad, math.Exp((-y))
}

func radiation_cell(i int, band int) float64 {
	var mu float64 = (0.47 + (0.004 * float64((i % 19))))
	var albedo float64 = (0.08 + (0.02 * float64((i % 13))))
	var rho [61]float64
	var lose [61]float64
	var beta [61]float64
	var tab [360]float64
	var up [61]float64
	var down [61]float64
	var beam [61]float64
	var absorp [60]float64
	rho[60] = albedo
	lose[60] = (1.0 - albedo)
	beta[60] = albedo
	for j0 := 0; j0 < 60; j0++ {
		var j int = (59 - j0)
		var x float64 = (0.02 + (0.008 * float64((((j + i) + (3 * band)) % 40))))
		var w float64 = (0.72 + (0.045 * float64((j % 6))))
		var g float64 = (0.49 + (0.045 * float64(((j + band) % 7))))
		rr, tt, aa, rd, td, ad, b := response(x, w, g, mu)
		var rb float64 = rho[(j + 1)]
		var lb float64 = lose[(j + 1)]
		var bb float64 = beta[(j + 1)]
		var den float64 = ((tt + aa) + (rr * lb))
		var v float64 = (tt / den)
		rho[j] = (rr + ((tt * rb) * v))
		lose[j] = (aa + (v * (lb + (rb * aa))))
		beta[j] = (rd + (v * ((rb * td) + (bb * b))))
		var k int = (6 * j)
		tab[k] = rr
		tab[(k + 1)] = tt
		tab[(k + 2)] = aa
		tab[(k + 3)] = td
		tab[(k + 4)] = b
		tab[(k + 5)] = ad
	}
	beam[0] = 1.0
	for j := 0; j < 61; j++ {
		up[j] = ((rho[j] * down[j]) + (beta[j] * beam[j]))
		if j < 60 {
			var k int = (6 * j)
			beam[(j + 1)] = (beam[j] * tab[(k+4)])
			var bs float64 = (beta[(j+1)] * beam[(j+1)])
			var aa float64 = tab[(k + 2)]
			var den float64 = ((tab[(k+1)] + aa) + (tab[k] * lose[(j+1)]))
			var d float64 = (((tab[(k+1)] * down[j]) + ((tab[(k+3)] * beam[j]) + (tab[k] * bs))) / den)
			var u float64 = ((rho[(j+1)] * d) + bs)
			absorp[j] = ((tab[(k+5)] * beam[j]) + ((aa * down[j]) + (aa * u)))
			down[(j + 1)] = d
		}
	}
	var total float64 = 0.0
	for j := 0; j < 61; j++ {
		var ab float64 = pick((j < 60), func() float64 { return absorp[j] }, func() float64 { return 0.0 })
		total += (up[j] + ((0.5 * (down[j] + beam[j])) + (2.0 * ab)))
	}
	return total
}

func work(mode int) int {
	var total float64 = 0.0
	if mode == 0 {
		for i := 0; i < 25000; i++ {
			total += psychro_cell(i)
		}
	} else {
		if mode == 1 {
			for i := 0; i < 2000; i++ {
				total += sounding_cell(i)
			}
		} else {
			for i := 0; i < 500; i++ {
				for band := 0; band < 3; band++ {
					total += radiation_cell(i, band)
				}
			}
		}
	}
	return int((0.5 + (1000.0 * total)))
}

func main() {
	name := os.Args[1]
	mode := 0
	switch name {
	case "psychro":
		mode = 0
	case "sounding":
		mode = 1
	case "radiation":
		mode = 2
	default:
		panic("unknown workload")
	}
	warm := work(mode)
	start := time.Now()
	checksum := work(mode)
	elapsed := time.Since(start).Nanoseconds()
	if warm != checksum {
		panic("unstable checksum")
	}
	fmt.Println(name, elapsed, checksum)
}
