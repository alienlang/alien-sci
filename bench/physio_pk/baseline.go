package main

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"time"
)

func quant(x float64) int64 { return int64(math.Floor(x*10000 + .5)) }

func pk() int64 {
	doses := [4]float64{10, 12, 9, 11}
	var sum int64
	for i := 0; i < 2000; i++ {
		v1, v2 := 6+.05*float64(i%31), 12+.1*float64(i%37)
		cl, q := .9+.025*float64(i%19), 1.6+.03*float64(i%23)
		k, u, v := cl/v1, q/v1, q/v2
		scale := math.Max(k, math.Max(u, v))
		x := k / scale
		u, v = u/scale, v/scale
		y := x + u - v
		r := math.Sqrt(u) * math.Sqrt(v)
		d2 := 2 * r
		gap := math.Sqrt(y*y + d2*d2)
		ar := .5 * (x + u + v + gap)
		a, b := scale*ar, k*(v/ar)
		small := (d2 / gap) * (r / (gap + math.Abs(y)))
		w, w2 := 1-small, small
		if y < 0 {
			w, w2 = small, 1-small
		}
		for j := 0; j < 64; j++ {
			c := 0.0
			for z := 0; z < 4 && 16*z <= j; z++ {
				t := .25*float64(j) - 4*float64(z)
				c += doses[z] / v1 * (w*math.Exp(-a*t) + w2*math.Exp(-b*t))
			}
			above := c >= .7
			ratio := c / .7
			if above {
				ratio = .7 / c
			}
			e := ratio * ratio
			pd := e / (1 + e)
			if above {
				pd = 1 / (1 + e)
			}
			sum += quant(c + pd)
		}
	}
	return sum
}

func flow(j int) float64 {
	if j < 128 {
		return .07 + float64(j)/128
	}
	if j < 256 {
		return .07 + float64(256-j)/128
	}
	return .07
}

func wind() int64 {
	const dt = 1.0 / 512
	var sum int64
	for i := 0; i < 500; i++ {
		rd, c, rp := 1.8+.002*float64(i%65), .75+.005*float64(i%57), .15+.002*float64(i%17)
		d, p := math.Expm1(-(dt/c)/rd), 0.0
		for j := 0; j < 512; j++ {
			p += d * (p - rd*flow(j))
		}
		p /= -math.Expm1(-(1 / c) / rd)
		avg, carry := 0.0, 0.0
		for j := 0; j < 512; j++ {
			q := flow(j)
			add := q/512 - carry
			next := avg + add
			carry = (next - avg) - add
			avg = next
			sum += quant(p + rp*q)
			p += d * (p - rd*q)
		}
		sum += quant(p+rp*flow(0)) + quant((rp+rd)*avg)
	}
	return sum
}

func trap(x float64) float64 {
	if x == 0 {
		return 1
	}
	return x / -math.Expm1(-x)
}
func gate(x, a, b float64) float64 {
	k := a + b
	return x - math.Expm1(-.005*k)*(a/k-x)
}

type state struct{ v, m, h, n float64 }

func half(s state) state {
	v := s.v
	s.m = gate(s.m, trap(.1*(v+40)), 4*math.Exp((-65-v)/18))
	s.h = gate(s.h, .07*math.Exp(.05*(-65-v)), 1/(1+math.Exp(.1*(-35-v))))
	s.n = gate(s.n, .1*trap(.1*(v+55)), .125*math.Exp(.0125*(-65-v)))
	return s
}
func hh() int64 {
	var sum int64
	for i := 0; i < 40; i++ {
		s := state{-64.99637933119206, .052955086813008125, .5959941247398638, .31773239976086576}
		sum += quant(s.v + 100)
		for j := 0; j < 4000; j++ {
			v := s.v
			s = half(s)
			na, n2 := 120*s.h*(s.m*(s.m*s.m)), s.n*s.n
			k := 36 * n2 * n2
			ion := na*(v-50) + k*(v+77) + .3*(v+54.387)
			s.v += (.5*float64(i) - ion) / (100 + .5*(na+k+.3))
			s = half(s)
			sum += quant(s.v + 100)
			if v < 0 && s.v >= 0 {
				sum += 10000000
			}
		}
	}
	return sum
}

func main() {
	if len(os.Args) != 4 {
		os.Exit(2)
	}
	job := os.Args[1]
	fn := map[string]func() int64{"pk": pk, "wind": wind, "hh": hh}[job]
	reps, e := strconv.Atoi(os.Args[2])
	warm, f := strconv.Atoi(os.Args[3])
	if fn == nil || e != nil || f != nil || reps < 1 || warm < 0 {
		os.Exit(2)
	}
	var sum int64
	for i := 0; i < warm; i++ {
		sum = fn()
	}
	start := time.Now()
	for i := 0; i < reps; i++ {
		sum = fn()
	}
	fmt.Printf("WORKLOAD %s MS %.9f CHECKSUM %d\n", job, float64(time.Since(start).Nanoseconds())/1e6/float64(reps), sum)
}
