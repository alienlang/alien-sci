package main

import (
	"fmt"
	"math"
	"time"
)

type z struct{ re, im float64 }

func realz(x float64) z      { return z{x, 0} }
func add(a, b z) z           { return z{a.re + b.re, a.im + b.im} }
func sub(a, b z) z           { return z{a.re - b.re, a.im - b.im} }
func scale(a z, x float64) z { return z{a.re * x, a.im * x} }
func mul(a, b z) z           { return z{a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re} }
func mag(a z) float64        { return math.Max(math.Abs(a.re), math.Abs(a.im)) }
func divz(a, b z) z {
	m := mag(b)
	u, v, x, y := b.re/m, b.im/m, a.re/m, a.im/m
	q := u*u + v*v
	return z{(x*u + y*v) / q, (y*u - x*v) / q}
}
func hash(h uint32, a z, j uint32) uint32 {
	x := uint32(int64(math.Floor(a.re*100000 + 0.5)))
	y := uint32(int64(math.Floor(a.im*100000 + 0.5)))
	return h + x*(2*j%1021+1) + y*((2*j+1)%1021+1)
}
func star(a, b [4]z) [4]z {
	d := sub(realz(1), mul(a[3], b[0]))
	u, v := divz(a[2], d), divz(b[1], d)
	return [4]z{add(a[0], mul(a[1], mul(b[0], u))), mul(a[1], v), mul(b[2], u), add(b[3], mul(b[2], mul(a[3], v)))}
}
func cascade(size int) uint32 {
	var h uint32
	for i := 0; i < size; i++ {
		a, b := .04*.14, (.3+.0004*float64(i))*.14
		e, s, c, u := math.Exp(-2*a), math.Sin(b), math.Cos(b), 50.0/64.0
		g, f := (1-u)/(1+u), 4*u/((1+u)*(1+u))
		q := z{1 - e + e*(2*(s*s)), e * (2 * (s * c))}
		d, p := add(realz(f), scale(q, g*g)), z{math.Exp(-a) * c, -math.Exp(-a) * s}
		r, t := divz(scale(q, g), d), divz(scale(p, f), d)
		base := [4]z{r, t, t, r}
		cur := base
		for j := 0; j < 9; j++ {
			cur = star(cur, base)
		}
		for j, q := range cur {
			h = hash(h, q, uint32(j))
		}
	}
	return h
}

const (
	sz = iota
	inv
	ys
	renorm
)

func convert(in [16]z, old, now [4]float64, mode int) (out [16]z) {
	var aug [4][8]z
	for i := 0; i < 4; i++ {
		for j := 0; j < 4; j++ {
			a, id := in[4*j+i], realz(0)
			if i == j {
				id = realz(1)
			}
			switch mode {
			case sz:
				aug[i][j], aug[i][j+4] = sub(id, a), add(a, id)
			case inv:
				aug[i][j], aug[i][j+4] = a, id
			case ys:
				a = scale(a, math.Sqrt(old[i])*math.Sqrt(old[j]))
				aug[i][j], aug[i][j+4] = add(a, id), sub(id, a)
			case renorm:
				q := math.Sqrt(old[j]) / math.Sqrt(now[j])
				c, d := .5*q+.5/q, .5*q-.5/q
				aug[i][j], aug[i][j+4] = add(scale(id, c), scale(a, d)), add(scale(id, d), scale(a, c))
			}
		}
	}
	var scales [4]float64
	for k := 0; k < 4; k++ {
		for i := 0; i < 4; i++ {
			scales[k] = math.Max(scales[k], mag(aug[i][k]))
		}
	}
	for k := 0; k < 4; k++ {
		p := k
		for i := k + 1; i < 4; i++ {
			if mag(aug[i][k]) > mag(aug[p][k]) {
				p = i
			}
		}
		for j := k; j < 8; j++ {
			aug[p][j], aug[k][j] = aug[k][j], aug[p][j]
		}
		d := aug[k][k]
		if !(mag(d) > 1e-15*scales[k]) {
			panic("singular pivot")
		}
		for j := k + 1; j < 8; j++ {
			aug[k][j] = divz(aug[k][j], d)
		}
		for i := 0; i < 4; i++ {
			if i != k && mag(aug[i][k]) != 0 {
				m := aug[i][k]
				for j := k + 1; j < 8; j++ {
					aug[i][j] = sub(aug[i][j], mul(m, aug[k][j]))
				}
			}
		}
	}
	for i := 0; i < 4; i++ {
		for j := 0; j < 4; j++ {
			a := aug[j][i+4]
			if mode == sz {
				a = scale(a, math.Sqrt(old[i])*math.Sqrt(old[j]))
			}
			out[4*i+j] = a
		}
	}
	return
}
func matrix(size int) uint32 {
	old, now := [4]float64{40, 50, 60, 70}, [4]float64{52, 43, 77, 53}
	var h uint32
	for i := 0; i < size; i++ {
		var a [16]z
		for j := 0; j < 16; j++ {
			u, v, f := j/4, j%4, float64(i)
			x := .012 * float64(1+(u+2*v)%5)
			if u == v {
				x = .21 + .00002*f + .025*float64(u)
			}
			a[j] = z{x, .006*float64(u-v) + .000003*f + .0000007}
		}
		b := convert(a, old, now, sz)
		y := convert(b, old, now, inv)
		s := convert(y, old, now, ys)
		r := convert(s, old, now, renorm)
		for i := uint32(0); i < 16; i++ {
			h = hash(hash(hash(hash(h, b[i], i), y[i], i), s[i], i), r[i], i)
		}
	}
	return h
}

var weights [256]float64
var theta, phi [8100]float64

func setup() {
	for i := range weights {
		weights[i] = .8 + .005*float64((i*29)%71)
	}
	for i := range theta {
		theta[i] = 3.141592653589793 * (float64(i/180) / 44)
		phi[i] = 6.283185307179586 * (float64(i%180) / 180)
	}
}
func planar() uint32 {
	var h uint32
	for i := range theta {
		s := math.Sin(theta[i])
		x, y := (6.283185307179586*.47)*(s*math.Cos(phi[i])-.18), (6.283185307179586*.52)*(s*math.Sin(phi[i])+.13)
		px, py := z{math.Cos(x), math.Sin(x)}, z{math.Cos(y), math.Sin(y)}
		row, a := realz(1), realz(0)
		for j := 0; j < 256; j += 16 {
			p := row
			for k := 0; k < 16; k++ {
				a = add(a, scale(p, weights[j+k]))
				p = mul(p, px)
			}
			row = mul(row, py)
		}
		h = hash(h, a, uint32(i))
	}
	return h
}

var warm uint32

func main() {
	setup()
	warm = cascade(5000) + matrix(2000) + planar()
	t0 := time.Now()
	a := cascade(5000)
	t1 := time.Now()
	b := matrix(2000)
	t2 := time.Now()
	c := planar()
	t3 := time.Now()
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c)
}
