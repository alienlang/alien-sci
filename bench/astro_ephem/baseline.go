// Matched scalar astronomy baseline. See README.md for workloads and coefficient sources.
package main

import (
	"bufio"
	"fmt"
	"math"
	"os"
	"time"
)

const PI = 3.141592653589793
const TAU = 6.283185307179586
const D2R = 0.017453292519943295

func weight(v [9]float64, n int) float64 {
	acc := 0.0
	for i := 0; i < n; i++ {
		acc += float64(i+1) * v[i]
	}
	return acc
}
func escale(v [9]float64, c float64) float64 { return v[int(math.Abs(c))] }

func wrap(x float64) float64 {
	return x - TAU*math.Floor(x/TAU)
}

func asrad(x float64) float64 {
	return x * 4.84813681109536e-6
}

func fa(u float64, a float64, b float64, c float64, d float64, e float64) float64 {
	return TAU * ((((a*u+b)*u+c)*u+d)*u + e) / 1296000.0
}

func nutation(tb []float64, u float64) [9]float64 {
	l := wrap(asrad(485868.249036 + 1717915923.2178*u))
	lp := wrap(asrad(1287104.79305 + 129596581.0481*u))
	f := wrap(asrad(335779.526232 + 1739527262.8478*u))
	d := wrap(asrad(1072260.70369 + 1602961601.2090*u))
	om := wrap(asrad(450160.398036 - 6962890.5431*u))
	p := 0.0
	e := 0.0
	for j := 0; j < 77; j++ {
		i := (76 - j) * 11
		a := (((tb[i]*l + tb[i+1]*lp) + tb[i+2]*f) + tb[i+3]*d) + tb[i+4]*om
		s := math.Sin(a)
		c := math.Cos(a)
		p += (tb[i+5]+tb[i+6]*u)*s + tb[i+7]*c
		e += (tb[i+8]+tb[i+9]*u)*c + tb[i+10]*s
	}
	return [9]float64{asrad(p*1e-7 - 0.000135), asrad(e*1e-7 + 0.000388)}
}

func obliquity(u float64) float64 {
	return asrad(((((-0.0000000434*u-0.000000576)*u+0.00200340)*u-0.0001831)*u-46.836769)*u + 84381.406)
}

func matrix(u float64, n [9]float64) [9]float64 {
	ga := asrad(((((0.0000000260*u-0.000002788)*u-0.00031238)*u+0.4932044)*u+10.556378)*u - 0.052928)
	ph := asrad(((((-0.0000000176*u-0.000000440)*u+0.00053289)*u+0.0511268)*u-46.811016)*u + 84381.412819)
	ps := n[0] + asrad(((((-0.0000000148*u-0.000026452)*u-0.00018522)*u+1.5584175)*u+5038.481484)*u-0.041775)
	eps := obliquity(u) + n[1]
	cg := math.Cos(ga)
	sg := math.Sin(ga)
	cp := math.Cos(ph)
	sp := math.Sin(ph)
	cs := math.Cos(ps)
	ss := math.Sin(ps)
	q := math.Cos(eps)
	s := math.Sin(eps)
	k := cp * sg
	l := cp * cg
	a := cs*cg + ss*k
	b := cs*sg - ss*l
	c := -ss * sp
	d := ss*cg - cs*k
	e := ss*sg + cs*l
	f := cs * sp
	g := sp * sg
	h := -sp * cg
	return [9]float64{a, b, c, q*d - s*g, q*e - s*h, q*f - s*cp, s*d + q*g, s*e + q*h, s*f + q*cp}
}

func gast(tb []float64, days float64, u float64, n [9]float64) float64 {
	l := wrap(fa(u, -0.00024470, 0.051635, 31.8792, 1717915923.2178, 485868.249036))
	lp := wrap(fa(u, -0.00001149, 0.000136, -0.5532, 129596581.0481, 1287104.793048))
	f := wrap(fa(u, 0.00000417, -0.001037, -12.7512, 1739527262.8478, 335779.526232))
	d := wrap(fa(u, -0.00003169, 0.006593, -6.3706, 1602961601.2090, 1072260.703692))
	om := wrap(fa(u, -0.00005939, 0.0077022, 7.4722, -6962890.5431, 450160.398036))
	ve := 3.176146697 + 1021.3285546211*u
	ea := 1.753470314 + 628.3075849991*u
	pa := u * (0.024381750 + 0.00000538691*u)
	eq := 0.0
	for j := 0; j < 33; j++ {
		i := 847 + (32-j)*10
		a := ((((((tb[i]*l + tb[i+1]*lp) + tb[i+2]*f) + tb[i+3]*d) + tb[i+4]*om) + tb[i+5]*ve) + tb[i+6]*ea) + tb[i+7]*pa
		eq += tb[i+8]*math.Sin(a) + tb[i+9]*math.Cos(a)
	}
	corr := asrad(eq-0.00000087*u*math.Sin(om)) + n[0]*math.Cos(obliquity(u))
	gm := ((((-0.0000000368*u-0.000029956)*u-0.00000044)*u+1.3915817)*u+4612.156534)*u + 0.014506
	era := days - math.Floor(days) + 0.7790572732640 + 0.00273781191135448*days
	return wrap(TAU*(era+gm/1296000.0) + corr)
}

func vsop(tb []float64, off int, count int, tau float64) float64 {
	acc := 0.0
	for j := 0; j < count; j++ {
		i := off + 3*(count-1-j)
		acc += tb[i] * math.Cos(tb[i+1]+tb[i+2]*tau)
	}
	return acc
}

func sun_l(tb []float64, tau float64) float64 {
	return (vsop(tb, 1837, 95, tau) + vsop(tb, 2122, 95, tau) + vsop(tb, 2407, 95, tau) + vsop(tb, 2692, 31, tau)) + tau*((vsop(tb, 2785, 32, tau))+tau*(vsop(tb, 2881, 2, tau)))
}

func sun_b(tb []float64, tau float64) float64 {
	return vsop(tb, 2887, 61, tau)
}

func sun_r(tb []float64, tau float64) float64 {
	return (vsop(tb, 3070, 95, tau) + vsop(tb, 3355, 95, tau) + vsop(tb, 3640, 57, tau)) + tau*((vsop(tb, 3811, 9, tau))+tau*(vsop(tb, 3838, 1, tau)))
}

func sun(tb []float64, days float64) [9]float64 {
	tau := days / 365250.0
	radius := sun_r(tb, tau)
	lon := wrap(sun_l(tb, tau) + PI - asrad(0.09033+20.4898/radius))
	q := lon - D2R*tau*(13.97+0.031*tau)
	lat := -sun_b(tb, tau) + 1.8980311632237755e-7*(math.Cos(q)-math.Sin(q))
	return [9]float64{lon, lat, radius}
}

func moon(tb []float64, u float64) [9]float64 {
	ll := wrap(D2R * ((((-1.5338834862103876e-8*u+0.0000018558350236893465)*u-0.0015786)*u+481267.88123421)*u + 218.3164477))
	d := wrap(D2R * ((((-8.8444699951351e-9*u+0.0000018319447192367393)*u-0.0018819)*u+445267.1114034)*u + 297.8501921))
	sm := wrap(D2R * (((4.083299306104533e-8*u-0.0001535)*u+35999.0502909)*u + 357.5291092))
	mm := wrap(D2R * ((((-6.797172376291463e-8*u+0.000014347406705978565)*u+0.0087414)*u+477198.8675055)*u + 134.9633964))
	f := wrap(D2R * ((((1.1583324641197253e-9*u-0.0000002836074872376631)*u-0.0036539)*u+483202.0175233)*u + 93.272095))
	a1 := D2R * (119.75 + 131.849*u)
	a2 := D2R * (53.09 + 479264.29*u)
	a3 := D2R * (313.45 + 481266.484*u)
	ecc := (-0.0000074*u-0.002516)*u + 1.0
	es := [9]float64{1.0, ecc, ecc * ecc}
	sl := 3958.0*math.Sin(a1) + 1962.0*math.Sin(ll-f) + 318.0*math.Sin(a2)
	sr := 0.0
	sb := (-2235.0*math.Sin(ll) + 382.0*math.Sin(a3)) + (175.0*math.Sin(a1-f) + 175.0*math.Sin(a1+f)) + (127.0*math.Sin(ll-mm) - 115.0*math.Sin(ll+mm))
	for j := 0; j < 60; j++ {
		i := 1177 + j*6
		a := ((tb[i]*d + tb[i+1]*sm) + tb[i+2]*mm) + tb[i+3]*f
		e := escale(es, tb[i+1])
		sl += e * (tb[i+4] * math.Sin(a))
		sr += e * (tb[i+5] * math.Cos(a))
	}
	for j := 0; j < 60; j++ {
		i := 1537 + j*5
		a := ((tb[i]*d + tb[i+1]*sm) + tb[i+2]*mm) + tb[i+3]*f
		sb += escale(es, tb[i+1]) * (tb[i+4] * math.Sin(a))
	}
	return [9]float64{wrap(ll + D2R*(1e-6*sl)), D2R * (1e-6 * sb), 385000.56 + 1e-3*sr}
}

func apparent(u float64, p [9]float64, n [9]float64) [9]float64 {
	lon := wrap(p[0] + n[0])
	b := p[1]
	eps := obliquity(u) + n[1]
	x := math.Cos(b) * math.Cos(lon)
	y0 := math.Cos(b) * math.Sin(lon)
	z0 := math.Sin(b)
	y := math.Cos(eps)*y0 - math.Sin(eps)*z0
	z := math.Cos(eps)*z0 + math.Sin(eps)*y0
	return [9]float64{lon, b, p[2], wrap(math.Atan2(y, x)), math.Atan2(z, math.Sqrt(x*x+y*y))}
}

func orient_checksum(tb []float64, days float64) float64 {
	u := days / 36525.0
	n := nutation(tb, u)
	p := matrix(u, nutation(tb, u))
	return 10000.0*(n[0]+2.0*n[1]) + weight(p, 9)
}

func ephem_checksum(tb []float64, days float64) float64 {
	u := days / 36525.0
	s := apparent(u, sun(tb, days), nutation(tb, u))
	l := apparent(u, moon(tb, u), nutation(tb, u))
	return weight(s, 5) + (weight(l, 5) - 2.999997*l[2])
}

func bend(x float64) float64 {
	d := x * 57.29577951308232
	a := D2R * (d + 10.3/(d+5.11))
	return 0.000296705972839036 * (math.Cos(a) / math.Sin(a))
}

func horizontal(ra float64, dec float64, p [9]float64, site [9]float64) [9]float64 {
	x := math.Cos(dec) * math.Cos(ra)
	y := math.Cos(dec) * math.Sin(ra)
	z := math.Sin(dec)
	xx := (p[0]*x + p[1]*y) + p[2]*z
	yy := (p[3]*x + p[4]*y) + p[5]*z
	zz := (p[6]*x + p[7]*y) + p[8]*z
	mer := site[1]*xx + site[0]*yy
	e := site[1]*yy - site[0]*xx
	n := site[3]*zz - site[2]*mer
	u := site[3]*mer + site[2]*zz
	a := math.Atan2(u, math.Sqrt(n*n+e*e))
	if a <= -0.05235987755982989 || a == 1.5707963267948966 {
		return [9]float64{wrap(math.Atan2(e, n)), a}
	}
	w := math.Min(1.0, math.Max(0.0, (a+0.05235987755982989)/0.03490658503988659))
	b := bend(math.Max(a, -0.017453292519943295)) - bend(1.5707963267948966)
	return [9]float64{wrap(math.Atan2(e, n)), a + w*b}
}

func orient_sweep(tb []float64, count int) float64 {
	acc := 0.0
	for i := 0; i < count; i++ {
		acc += orient_checksum(tb, (float64(i)-25000.0)*1.375+0.125)
	}
	return acc
}

func ephem_sweep(tb []float64, count int) float64 {
	acc := 0.0
	for i := 0; i < count; i++ {
		acc += ephem_checksum(tb, float64(i)*4.0-70000.0+0.25)
	}
	return acc
}

func horiz_sweep(tb []float64, rows []float64, count int) float64 {
	for i := 0; i < count; i++ {
		if !(rows[2*i] >= -TAU && rows[2*i] <= TAU && rows[2*i+1] >= -PI/2 && rows[2*i+1] <= PI/2) {
			panic("invalid star")
		}
	}
	out := make([]float64, 2*count)
	days := 8000.125
	u := days / 36525.0
	pn := matrix(u, nutation(tb, u))
	lst := gast(tb, days, u, nutation(tb, u)) - 1.2
	site := [9]float64{math.Sin(lst), math.Cos(lst), math.Sin(0.73), math.Cos(0.73)}
	for i := 0; i < count; i++ {
		v := horizontal(rows[2*i], rows[2*i+1], pn, site)
		out[2*i] = v[0]
		out[2*i+1] = v[1]
	}
	acc := 0.0
	for i := 0; i < count; i++ {
		acc += out[2*i] + 2.0*out[2*i+1]
	}
	return acc
}

func quant(sum, n float64) uint32 { return uint32(0.5 + 1e6*(sum/n)) }
func main() {
	if len(os.Args) != 2 {
		panic("expected coefficient path")
	}
	f, err := os.Open(os.Args[1])
	if err != nil {
		panic(err)
	}
	defer f.Close()
	r := bufio.NewReader(f)
	tb := make([]float64, 3841)
	for i := range tb {
		if _, err := fmt.Fscan(r, &tb[i]); err != nil {
			panic(err)
		}
	}
	rows := make([]float64, 200000)
	for i := 0; i < 100000; i++ {
		rows[2*i] = float64((i*73)%628318) / 100000.0
		rows[2*i+1] = float64((i*137)%314150-157075) / 100000.0
	}
	warm := orient_sweep(tb, 50000) + ephem_sweep(tb, 20000) + horiz_sweep(tb, rows, 100000)
	if math.IsNaN(warm) {
		panic("invalid warmup")
	}
	t0 := time.Now()
	a := quant(orient_sweep(tb, 50000), 50000.0)
	t1 := time.Now()
	b := quant(ephem_sweep(tb, 20000), 20000.0)
	t2 := time.Now()
	c := quant(horiz_sweep(tb, rows, 100000), 100000.0)
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c)
}
