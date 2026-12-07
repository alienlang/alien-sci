// Scalar reference. Keep numerical kernels in sync with baseline.py.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func filled(n int, v float64) []float64 {
	out := make([]float64, n)
	for i := range out {
		out[i] = v
	}
	return out
}

func reference(x float64, h int64) int64 {
	return (((h * 127) + int64(((x * 100000.0) + 0.5))) % 2147483647)
}

func kval(a int, temp float64, prop []float64) float64 {
	return math.Exp(((2.302585092994046 * prop[a]) - ((2.302585092994046 * prop[(a+1)]) / (temp + prop[(a+2)]))))
}

func bubble(x []float64, row int, temp float64, prop []float64) float64 {
	lo := 320.0
	hi := (1600.0 / 4.2)
	for it := 0; it < 65; it++ {
		val := 0.0
		deriv := 0.0
		for i := 0; i < 5; i++ {
			a := (i * 5)
			den := (temp + prop[(a+2)])
			y := (x[(row+i)] * kval(a, temp, prop))
			val = (val + y)
			deriv = (deriv + (y * (((2.302585092994046 * prop[(a+1)]) / den) / den)))
		}
		f := (val - 1.0)
		if (math.Abs(f) < 4e-16) || (lo == hi) || (it == 64) {
			return temp
		}
		if f < 0.0 {
			lo = temp
		}
		if f > 0.0 {
			hi = temp
		}
		z := (temp - (f / deriv))
		if !((z > lo) && (z < hi)) {
			z = (lo + (0.5 * (hi - lo)))
		}
		if z == temp {
			return temp
		}
		temp = z
	}
	return temp
}

func certified(x []float64, y []float64, ls []float64, vs []float64, feed []float64) int64 {
	err := 0.0
	for j := 0; j < 20; j++ {
		sx := 0.0
		sy := 0.0
		for i := 0; i < 5; i++ {
			n := ((j * 5) + i)
			inflow := 0.0
			outflow := (vs[1] * x[n])
			vf := 0.0
			vfout := 0.0
			f := 0.0
			if j < 19 {
				vf = (vs[(j+1)] * y[(n+5)])
			}
			if j > 0 {
				inflow = (ls[(j-1)] * x[(n-5)])
				outflow = (ls[j] * x[n])
				vfout = (vs[j] * y[n])
			}
			if j == 9 {
				f = feed[i]
			}
			err = math.Max(err, math.Abs(((inflow - outflow) + ((vf - vfout) + f))))
			sx = (sx + x[n])
			sy = (sy + y[n])
		}
		if !((math.Abs((sx - 1.0)) < 5e-14) && (math.Abs((sy - 1.0)) < 5e-14)) {
			return 0
		}
	}
	for i := 0; i < 5; i++ {
		err = math.Max(err, math.Abs(((feed[i] - (0.43 * x[i])) - ((1.0 - 0.43) * x[(95+i)]))))
	}
	if err < 8e-14 {
		return 1
	}
	return 0
}

func column(index int, h int64, prop []float64) int64 {
	feed := filled(5, 0.0)
	dz := (float64((index % 17)) / 1000.0)
	feed[0] = (0.23 + dz)
	feed[1] = (0.18 - dz)
	feed[2] = 0.31
	feed[3] = 0.19
	feed[4] = 0.09
	xd := 0.43
	rr := (2.4 + (float64((index % 23)) / 40.0))
	x := filled(100, 0.0)
	k := filled(100, 0.0)
	y := filled(100, 0.0)
	nx := filled(100, 0.0)
	ts := filled(20, (320.0 + (0.5 * ((1600.0 / 4.2) - 320.0))))
	hl := filled(20, 0.0)
	hv := filled(20, 0.0)
	ls := filled(20, 0.0)
	vs := filled(20, 0.0)
	cs := filled(20, 0.0)
	ds := filled(20, 0.0)
	for i := 0; i < 100; i++ {
		x[i] = feed[(i % 5)]
	}
	for it := 0; it < 4096; it++ {
		for j := 0; j < 20; j++ {
			row := (j * 5)
			ts[j] = bubble(x, row, ts[j], prop)
			hl[j] = 0.0
			hv[j] = 0.0
			for i := 0; i < 5; i++ {
				n := (row + i)
				a := (i * 5)
				k[n] = kval(a, ts[j], prop)
				y[n] = (x[n] * k[n])
				s := (prop[(a+3)] * (ts[j] - 298.15))
				hl[j] = (hl[j] + (x[n] * s))
				hv[j] = (hv[j] + (y[n] * (s + prop[(a+4)])))
			}
		}
		ls[0] = (xd * rr)
		vs[1] = (ls[0] + xd)
		for j := 1; j < 19; j++ {
			f := 0.0
			hf := 0.0
			if j >= 9 {
				f = 1.0
			}
			if j == 9 {
				hf = 0.095
			}
			off := (f - xd)
			vs[(j + 1)] = ((((vs[j] * hv[j]) - (ls[(j-1)] * hl[(j-1)])) + ((off * hl[j]) - hf)) / (hv[(j+1)] - hl[j]))
			ls[j] = (vs[(j+1)] + off)
		}
		ls[19] = (1.0 - xd)
		for i := 0; i < 5; i++ {
			cs[0] = -k[(5 + i)]
			ds[0] = 0.0
			for j := 1; j < 20; j++ {
				n := ((j * 5) + i)
				low := -ls[(j - 1)]
				up := 0.0
				source := 0.0
				if j < 19 {
					up = -(vs[(j+1)] * k[(n+5)])
				}
				if j == 9 {
					source = feed[i]
				}
				den := ((ls[j] + (vs[j] * k[n])) - (low * cs[(j-1)]))
				cs[j] = (up / den)
				ds[j] = ((source - (low * ds[(j-1)])) / den)
			}
			nxt := 0.0
			for j := 19; j > -1; j-- {
				nxt = (ds[j] - (cs[j] * nxt))
				nx[((j * 5) + i)] = nxt
			}
		}
		defect := 0.0
		for j := 0; j < 20; j++ {
			total := 0.0
			row := (j * 5)
			for i := 0; i < 5; i++ {
				total = (total + nx[(row+i)])
			}
			defect = math.Max(defect, math.Abs((total - 1.0)))
			for i := 0; i < 5; i++ {
				n := (row + i)
				nx[n] = (nx[n] / total)
			}
		}
		if (defect < 2e-14) && (certified(x, y, ls, vs, feed) != 0) {
			for i := 0; i < 100; i++ {
				h = reference(x[i], h)
				h = reference(y[i], h)
			}
			for j := 0; j < 20; j++ {
				h = reference((ts[j] / 1000.0), h)
				h = reference(ls[j], h)
				h = reference(vs[j], h)
			}
			h = reference((vs[1] * (hv[1] - hl[0])), h)
			h = reference((((ls[19] * hl[19]) - (ls[18] * hl[18])) + (vs[19] * hv[19])), h)
			return h
		}
		for i := 0; i < 100; i++ {
			x[i] = nx[i]
		}
	}
	return -1
}

func ergun(eps float64, dp float64, rho float64, mu float64, u float64, length float64) float64 {
	solid := (1.0 - eps)
	geom := ((solid / dp) / (eps * (eps * eps)))
	a := (((150.0 * mu) / dp) * (solid * geom))
	b := ((1.75 * rho) * geom)
	return (length * (u * (a + (b * u))))
}

func rates(order int, t0 float64, rise float64, cool float64, logda float64, drop float64, x float64, u float64, p2 float64, d []float64, off int) {
	temp := ((t0 + (rise * x)) + u)
	tr := (temp / t0)
	c := ((1.0 - x) * (math.Sqrt(p2) / tr))
	if order == 2 {
		c = (c * c)
	}
	d[off] = (math.Exp((logda - (620.0 / temp))) * c)
	d[(off + 1)] = (cool * (295.0 - temp))
	d[(off + 2)] = (drop * tr)
}

func reactor(i int, h int64) int64 {
	t0 := (310.0 + float64((i % 7)))
	rise := (120.0 + float64((i % 31)))
	a := (2.0 + (float64((i % 23)) * 0.07))
	tau := (1.2 + (float64((i % 13)) * 0.04))
	u0 := (0.12 + (float64((i % 17)) * 0.004))
	order := ((i % 2) + 1)
	cool := (tau * 0.08)
	logda := (math.Log(tau) + math.Log(a))
	drop := (-2.0 * (3.0 * (ergun(0.4, 0.004, 3.0, 1.8e-05, u0, 1.0) / 480000.0)))
	x := 0.0
	u := 0.0
	p := 1.0
	dt := (1.0 / 500.0)
	hh := (dt * 0.5)
	dd := (dt / 6.0)
	d := filled(12, 0.0)
	for it := 0; it < 500; it++ {
		rates(order, t0, rise, cool, logda, drop, x, u, p, d, 0)
		rates(order, t0, rise, cool, logda, drop, (x + (hh * d[0])), (u + (hh * d[1])), (p + (hh * d[2])), d, 3)
		rates(order, t0, rise, cool, logda, drop, (x + (hh * d[3])), (u + (hh * d[4])), (p + (hh * d[5])), d, 6)
		rates(order, t0, rise, cool, logda, drop, (x + (dt * d[6])), (u + (dt * d[7])), (p + (dt * d[8])), d, 9)
		x = (x + (dd * ((d[0] + d[9]) + (2.0 * (d[3] + d[6])))))
		u = (u + (dd * ((d[1] + d[10]) + (2.0 * (d[4] + d[7])))))
		p = (p + (dd * ((d[2] + d[11]) + (2.0 * (d[5] + d[8])))))
	}
	return reference(math.Sqrt(p), reference((((t0+(rise*x))+u)/1000.0), reference(x, h)))
}

func decay(x float64) float64 {
	if x < 0.0001 {
		return (x * (1.0 + (x * (-0.5 + (x * (0.16666666666666666 + (x * -0.041666666666666664)))))))
	}
	return (1.0 - math.Exp(-x))
}

func packed(i int, h int64) int64 {
	eps := (0.36 + (float64((i % 61)) * 0.001))
	dp := (0.002 + (float64((i % 79)) * 5e-05))
	rho := (1.1 + (float64((i % 41)) * 0.025))
	mu := (1.8e-05 + (float64((i % 23)) * 5e-08))
	u := (0.05 + (float64((i % 97)) * 0.002))
	loss := ergun(eps, dp, rho, mu, u, 2.5)
	ar := ((((((9.81 * dp) * dp) * dp) * rho) * (2400.0 - rho)) / (mu * mu))
	w := (0.0408 * ar)
	re := (w / (33.7 + math.Sqrt((1135.69 + w))))
	a := (0.6 + (float64((i % 81)) * 0.01))
	n := float64((2 + (i % 17)))
	frac := (n / (n + 1.0))
	if a != 1.0 {
		lh := math.Abs(math.Log1p((a - 1.0)))
		frac = (decay((n * lh)) / decay(((n + 1.0) * lh)))
		if a < 1.0 {
			frac = (frac * a)
		}
	}
	return reference(frac, reference((re/100.0), reference((loss/10000.0), h)))
}

func main() {
	prop := []float64{5.0, 1600.0, 0.0, 0.002, 1.0, 4.8, 1600.0, 0.0, 0.0021, 1.05, 4.6, 1600.0, 0.0, 0.0022, 1.1, 4.4, 1600.0, 0.0, 0.0023, 1.15, 4.2, 1600.0, 0.0, 0.0024, 1.2}
	work := os.Args[1]
	h := int64(1)
	begin := time.Now()
	switch work {
	case "mesh":
		for i := 0; i < 100; i++ {
			h = column(i, h, prop)
			if h < 0 {
				panic("MESH did not converge")
			}
		}
	case "pbr":
		for i := 0; i < 100; i++ {
			h = reactor(i, h)
		}
	case "packed":
		for i := 0; i < 50000; i++ {
			h = packed(i, h)
		}
	default:
		panic("unknown workload")
	}
	fmt.Printf("%s %d %d\n", work, time.Since(begin).Nanoseconds(), h)
}
