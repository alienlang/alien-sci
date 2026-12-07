// Matched scalar photovoltaic benchmark baseline. See README.md for the fixture contract.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type pair64 struct{ x, y float64 }
type Cell struct{ il, i0, rs, g, a float64 }

// Newton in the log domain; no exponentiation of large positive inputs.
func omega(y float64) float64 {
	if y < (-38.0) {
		return math.Exp(y)
	}
	var w float64 = func() float64 {
		if y < 1.0 {
			return math.Exp(y)
		}
		return (y - math.Log(y))
	}()
	var j int = 0
	for j <= 7 {
		var r float64 = ((y - w) - math.Log(w))
		var v float64 = (w + (r * (w / (w + 1.0))))
		if w == v {
			return v
		}
		w = v
		j += 1
	}
	return w
}

// Inversion of x + exp(x+l) = b without subtracting large, nearly equal values.
func elin(b float64, l float64) float64 {
	var y float64 = (b + l)
	var w float64 = omega(y)
	return func() float64 {
		if y > 1.0 {
			return (math.Log(w) - l)
		}
		return (b - w)
	}()
}

// Photocurrent less dark diode and shunt loss, and minus dI/dx.
func junction(p Cell, x float64) pair64 {
	var ga float64 = (p.g * p.a)
	return pair64{((p.il - (p.i0 * math.Expm1(x))) - (ga * x)), (ga + (p.i0 * math.Exp(x)))}
}

// Lambert solution followed by one junction-residual correction.
func direct(p Cell, v float64) float64 {
	var den float64 = (p.a * (1.0 + (p.rs * p.g)))
	var l float64 = ((math.Log(p.rs) + math.Log(p.i0)) - math.Log(den))
	var b float64 = ((v + (p.rs * (p.il + p.i0))) / den)
	var x float64 = elin(b, l)
	var j pair64 = junction(p, x)
	return (x + (((v - (p.a * x)) + (p.rs * j.x)) / (p.a + (p.rs * j.y))))
}

// Select the less cancellation-prone equation for terminal current.
func terminal(p Cell, v float64, x float64) float64 {
	var j pair64 = junction(p, x)
	if (p.rs * j.y) > p.a {
		return (((p.a * x) - v) / p.rs)
	}
	return j.x
}

// Inverse voltage and analytic slope along the single-diode curve.
func vslope(p Cell, i float64) pair64 {
	var d float64 = (p.il - i)
	var ga float64 = (p.g * p.a)
	var x float64 = elin(((d + p.i0) / ga), (math.Log(p.i0) - math.Log(ga)))
	var z float64 = ((d - (p.i0 * math.Expm1(x))) - (ga * x))
	x += (z / (ga + (p.i0 * math.Exp(x))))
	var v float64 = ((p.a * x) - (p.rs * i))
	return pair64{v, (((-p.a) / (ga + (p.i0 * math.Exp(x)))) - p.rs)}
}

// Bisect terminal power stationarity in the junction coordinate.
func sde_mpp(p Cell) float64 {
	var oc float64 = vslope(p, 0.0).x
	var lo float64 = direct(p, 0.0)
	var sc float64 = terminal(p, 0.0, lo)
	var hi float64 = (oc / p.a)
	var n int = 90
	var x float64 = lo
	for n >= 0 {
		x = (lo + (0.5 * (hi - lo)))
		if (n == 0) || (x == lo) || (x == hi) {
			break
		}
		var j pair64 = junction(p, x)
		var v float64 = ((p.a * x) - (p.rs * j.x))
		var sign float64 = (j.x - (v * (j.y / (p.a + (p.rs * j.y)))))
		if sign > 0.0 {
			lo = x
		} else {
			if sign < 0.0 {
				hi = x
			} else {
				break
			}
		}
		n -= 1
	}
	var i float64 = junction(p, x).x
	return ((((p.a * x) - (p.rs * i)) * i) + (oc + sc))
}

// Five terminal voltages and one MPP per operating point.
func diode(k int) float64 {
	var u float64 = (float64((k % 257)) / 256.0)
	var q float64 = (float64((k % 97)) / 96.0)
	var p Cell = Cell{(4.3 + (4.6 * u)), 2e-09, (0.15 + (0.3 * q)), (1.0 / 250.0), 0.9}
	var total float64 = sde_mpp(p)
	var j int = 0
	for j < 5 {
		var v float64 = (4.0 + (4.0 * float64(j)))
		total += terminal(p, v, direct(p, v))
		j += 1
	}
	return total
}

// Spencer sun position, Kasten-Young absolute mass and Hay-Davies POA.
func solar(k int) float64 {
	var site float64 = float64((k / 8760))
	var j int = (k % 8760)
	var x float64 = (0.01721420632103996 * float64((j / 24)))
	var hour float64 = float64((j % 24))
	var lat float64 = ((-37.6) + (16.4 * site))
	var lon float64 = ((-121.4) + (50.3 * site))
	var c float64 = math.Cos(x)
	var s float64 = math.Sin(x)
	var c2 float64 = math.Cos((2.0 * x))
	var s2 float64 = math.Sin((2.0 * x))
	var e float64 = (229.1831180523293 * (7.5e-06 + ((0.001868 * c) + (((-0.032077) * s) + (((-0.014615) * c2) - (0.040849 * s2))))))
	var decl float64 = (0.006918 + (((-0.399912) * c) + ((0.070257 * s) + (((-0.006758) * c2) + ((0.000907 * s2) + (((-0.002697) * math.Cos((3.0 * x))) + (0.00148 * math.Sin((3.0 * x)))))))))
	var ha float64 = (((15.0 * (hour - 12.0)) + lon) + (0.25 * e))
	if ha > 180.0 {
		ha -= 360.0
	} else {
		if ha < (-180.0) {
			ha += 360.0
		}
	}
	var rad float64 = 0.017453292519943295
	var deg float64 = 57.29577951308232
	var sl float64 = math.Sin((rad * lat))
	var cl float64 = math.Cos((rad * lat))
	var sd float64 = math.Sin(decl)
	var cd float64 = math.Cos(decl)
	var east float64 = ((-math.Sin((rad * ha))) * cd)
	var h float64 = (math.Cos((rad * ha)) * cd)
	var north float64 = ((cl * sd) - (sl * h))
	var up float64 = ((sl * sd) + (cl * h))
	var z float64 = (deg * math.Atan2(math.Sqrt(((east*east)+(north*north))), up))
	var az float64 = (deg * math.Atan2(east, north))
	if az < 0.0 {
		az += 360.0
	}
	var out float64 = (z + (0.1 * az))
	if z >= 90.0 {
		return out
	}
	var cz float64 = math.Cos((rad * z))
	var am float64 = ((1.0 / (cz + (0.50572 * math.Pow((96.07995-z), (-1.6364))))) * (100000.0 / 101325.0))
	var extra float64 = (1366.1 * (1.00011 + ((0.034221 * c) + ((0.00128 * s) + ((0.000719 * c2) + (7.7e-05 * s2))))))
	var tilt float64 = (rad * (18.0 + (4.0 * site)))
	var mu float64 = ((cz * math.Cos(tilt)) + ((math.Sin((rad * z)) * math.Sin(tilt)) * math.Cos((rad * (az - 179.0)))))
	if mu < 0.0 {
		mu = 0.0
	}
	if mu > 1.0 {
		mu = 1.0
	}
	var ai float64 = (740.0 / extra)
	var rb float64 = (mu / func() float64 {
		if cz > 0.0174524064372836 {
			return cz
		}
		return 0.0174524064372836
	}())
	var sky float64 = (0.5 * (1.0 + math.Cos(tilt)))
	var poa float64 = (((740.0 * mu) + (140.0 * ((ai * rb) + ((1.0 - ai) * sky)))) + ((((740.0 * cz) + 140.0) * 0.22) * (1.0 - sky)))
	return (out + (am + poa))
}

// Evaluate both active groups, including one-sided tangents at activation.
func curve(p Cell, q Cell, kp float64, kq float64, i float64, right bool) pair64 {
	var vb float64 = (-0.5)
	var db float64 = 0.0
	var vd float64 = (-0.5)
	var dd float64 = 0.0
	if (i < kp) || ((i == kp) && (!right)) {
		var b pair64 = vslope(p, i)
		vb = b.x
		db = b.y
	}
	if (i < kq) || ((i == kq) && (!right)) {
		var d pair64 = vslope(q, i)
		vd = d.x
		dd = d.y
	}
	return pair64{((vb + vb) + vd), ((db + db) + dd)}
}

// Bracketed Newton for the short-circuit current under bypass clamping.
func string_sc(p Cell, q Cell, kp float64, kq float64, hi0 float64) float64 {
	var lo float64 = 0.0
	var hi float64 = hi0
	var x float64 = (0.5 * hi)
	var n int = 100
	for (n > 0) && (x != lo) && (x != hi) {
		var z pair64 = curve(p, q, kp, kq, x, false)
		var v float64 = z.x
		var d float64 = z.y
		if (v == 0.0) && (d < 0.0) {
			return x
		}
		if v > 0.0 {
			lo = x
		} else {
			hi = x
		}
		var nx float64 = func() float64 {
			if d != 0.0 {
				return (x - (v / d))
			}
			return lo
		}()
		x = func() float64 {
			if (nx > lo) && (nx < hi) && (math.Abs((nx - x)) < (0.75 * (hi - lo))) {
				return nx
			}
			return (lo + (0.5 * (hi - lo)))
		}()
		n -= 1
	}
	return hi
}

// Power stationarity on the selected string active set.
func d_power(p Cell, q Cell, kp float64, kq float64, i float64, right bool) float64 {
	var j pair64 = curve(p, q, kp, kq, i, right)
	return (j.x + (i * j.y))
}

// Identify and bisect the unique local peak on an active set.
func peak(p Cell, q Cell, kp float64, kq float64, low float64, high float64) float64 {
	if (d_power(p, q, kp, kq, low, true) <= 0.0) || (d_power(p, q, kp, kq, high, false) >= 0.0) {
		return 0.0
	}
	var x float64 = low
	var lo float64 = low
	var hi float64 = high
	var n int = 82
	for n >= 0 {
		x = (lo + (0.5 * (hi - lo)))
		if (n == 0) || (x == lo) || (x == hi) {
			break
		}
		if d_power(p, q, kp, kq, x, false) > 0.0 {
			lo = x
		} else {
			hi = x
		}
		n -= 1
	}
	return (x * curve(p, q, kp, kq, x, false).x)
}

// Geometric Planck tail and its derivative for the fixture domain (z >= 0.5).
func photons(x float64, z float64) pair64 {
	var e float64 = math.Exp((-z))
	var t float64 = e
	var s float64 = 0.0
	var ds float64 = 0.0
	var j int = 1
	for j <= 88 {
		var n float64 = (1.0 / float64(j))
		var d float64 = (t * ((x * x) + ((2.0 * n) * (x + n))))
		var u float64 = (s + (d * n))
		var du float64 = (ds + d)
		if (u == s) && (du == ds) {
			return pair64{u, du}
		}
		s = u
		ds = du
		t *= e
		j += 1
	}
	return pair64{s, ds}
}

// Generalized Bose-Einstein detailed balance at 6000 K and 300 K.
func sq(eg float64) float64 {
	var kc float64 = (8.617333262145179e-05 * 300.0)
	var area float64 = (2.16e-05 * (20.0 * (20.0 * 20.0)))
	var x float64 = (eg / kc)
	var xs float64 = (x / 20.0)
	var sun float64 = photons(xs, xs).x
	var dark float64 = photons(x, x).x
	var light float64 = (2.16e-05 * ((8000.0 * sun) - dark))
	var lo float64 = 0.0
	var hi float64 = x
	var n int = 64
	for n > 0 {
		var v float64 = (lo + (0.5 * (hi - lo)))
		if (v == lo) || (v == hi) {
			break
		}
		var p pair64 = photons(x, (x - v))
		if (light - (p.x - dark)) > (v * p.y) {
			lo = v
		} else {
			hi = v
		}
		n -= 1
	}
	var emit float64 = photons(x, (x - lo)).x
	return (((lo * (light - (emit - dark))) / ((area * 20.0) * 6.493939402266829)) + (lo * kc))
}

// Three 20-cell groups; the bright bypass knees are above short circuit.
func shade(k int) float64 {
	var u float64 = (float64((k % 251)) / 250.0)
	var il float64 = (7.0 + (1.2 * u))
	var g float64 = (0.32 + (0.12 * u))
	var p Cell = Cell{il, 2e-09, 0.12, (1.0 / 300.0), 0.8}
	var q Cell = Cell{(il * g), 2e-09, 0.12, (1.0 / (300.0 / g)), 0.8}
	var kp float64 = terminal(p, (-0.5), direct(p, (-0.5)))
	var kq float64 = terminal(q, (-0.5), direct(q, (-0.5)))
	var ip float64 = terminal(p, 0.0, direct(p, 0.0))
	var iq float64 = terminal(q, 0.0, direct(q, 0.0))
	var oc float64 = ((vslope(p, 0.0).x + vslope(p, 0.0).x) + vslope(q, 0.0).x)
	var hi float64 = string_sc(p, q, kp, kq, func() float64 {
		if ip > iq {
			return ip
		}
		return iq
	}())
	if oc == 0.0 {
		hi = 0.0
	}
	var a float64 = peak(p, q, kp, kq, 0.0, kq)
	var b float64 = peak(p, q, kp, kq, kq, hi)
	return (func() float64 {
		if a > b {
			return a
		}
		return b
	}() + (100.0 * sq((0.5 + (1.5 * u)))))
}

func work(k func(int) float64, n int) int64 {
	sum := 0.0
	for i := 0; i < n; i++ {
		sum += k(i)
	}
	return int64(0.5 + sum*1000.0)
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var k func(int) float64
	var n int
	job := os.Args[1]
	switch job {
	case "solar":
		k, n = solar, 52560
	case "diode":
		k, n = diode, 20000
	case "shade-sq":
		k, n = shade, 500
	default:
		os.Exit(2)
	}
	w := work(k, n)
	start := time.Now()
	hash := work(k, n)
	ns := time.Since(start).Nanoseconds()
	if hash != w {
		os.Exit(1)
	}
	fmt.Printf("%s %d %d\n", job, ns, hash)
}
