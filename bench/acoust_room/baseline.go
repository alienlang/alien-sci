// Independent native-word baseline for the matched acoustics workloads.
package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"time"
)

const pi = math.Pi

func abs(i int) int {
	if i < 0 {
		return -i
	}
	return i
}

func rir() []float64 {
	l, src, mic := [3]float64{8, 6, 4}, [3]float64{1.27, 2.31, 1.89}, [3]float64{5.31, 3.81, 2.3}
	walls := [3][2]float64{{.71, .87}, {.66, .74}, {.70, .82}}
	var delta, g [3][25]float64
	for ax := 0; ax < 3; ax++ {
		var a, b [8]float64
		a[0], b[0] = 1, 1
		for j := 1; j < 8; j++ {
			a[j], b[j] = a[j-1]*walls[ax][0], b[j-1]*walls[ax][1]
		}
		for i := -12; i <= 12; i++ {
			n, j := abs(i), abs(i)/2
			if i < 0 {
				j = (n + 1) / 2
			}
			g[ax][i+12] = a[j] * b[n-j]
			if i&1 != 0 {
				delta[ax][i+12] = float64(i+1)*l[ax] - (src[ax] + mic[ax])
			} else {
				delta[ax][i+12] = float64(i)*l[ax] + (src[ax] - mic[ax])
			}
		}
	}
	h := make([]float64, 16384)
	for i := -12; i <= 12; i++ {
		for j := abs(i) - 12; j <= 12-abs(i); j++ {
			for k := abs(i) + abs(j) - 12; k <= 12-abs(i)-abs(j); k++ {
				x, y, z := delta[0][i+12], delta[1][j+12], delta[2][k+12]
				scale := math.Max(math.Abs(x), math.Max(math.Abs(y), math.Abs(z)))
				x, y, z = x/scale, y/scale, z/scale
				d := scale * math.Sqrt(x*x+y*y+z*z)
				delay := d / 343 * 48000
				if delay > 16383 {
					continue
				}
				gain := g[0][i+12] * g[1][j+12] * g[2][k+12] / (4 * pi * d)
				base := int(delay)
				u := delay - float64(base)
				s := math.Sin(pi*math.Min(u, 1-u)) / pi
				if u == 0 {
					h[base] += gain
					continue
				}
				for j := -7; j <= 8; j++ {
					if base+j >= 0 && base+j < len(h) {
						x := float64(j) - u
						y := -s
						if j&1 != 0 {
							y = s
						}
						h[base+j] += gain * (y / x) * (.5 * (1 + math.Cos(pi*x/8)))
					}
				}
			}
		}
	}
	return h
}

func duct() []float64 {
	out := make([]float64, 4000)
	const z0 = 343 / .02
	for i := range out {
		f := 50 + .75*float64(i)
		a, b, c, d, scale := 1., 0., 0., 1., 1.
		for j := 0; j < 8; j++ {
			l, area := .075+.011*float64(j), .02+.001*float64(j)
			if j == 3 {
				l, area = .217, .009
			}
			z := 343 / area
			y, x := math.Sincos(f / (343 / (4 * l)) * (pi / 2))
			aa, bb, cc := x, z*y, y/z
			if j == 3 {
				aa, bb = math.Abs(x), 0
				if x < 0 {
					cc = -cc
				}
				scale *= aa
			}
			a, b, c, d = a*aa-b*cc, a*bb+b*aa, c*aa+d*cc, -c*bb+d*aa
		}
		out[i] = 20 * math.Log10(.5*math.Hypot(a+d, b/z0+c*z0)/scale)
	}
	return out
}

func fft(x []complex128, inv bool) {
	n := len(x)
	for i, j := 1, 0; i < n; i++ {
		b := n >> 1
		for j&b != 0 {
			j ^= b
			b >>= 1
		}
		j ^= b
		if i < j {
			x[i], x[j] = x[j], x[i]
		}
	}
	for l := 2; l <= n; l *= 2 {
		z := -2 * pi / float64(l)
		if inv {
			z = -z
		}
		s, c := math.Sincos(z)
		w := complex(c, s)
		for i := 0; i < n; i += l {
			q := complex(1, 0)
			for j := 0; j < l/2; j++ {
				k := i + j
				m := k + l/2
				a, b := x[k], x[m]*q
				x[k], x[m] = a+b, a-b
				q *= w
			}
		}
	}
}

func sample(i, f int) float64 { return float64(((i*11939)^(i*i*733+f*517))&1023)/512 - 1 }
func gcc(f, ch int) float64 {
	var a, b [1024]complex128
	var p [4096]complex128
	d := 5 + (3*f+2*ch)%13
	for i := range a {
		a[i] = complex(sample(i, f), 0)
		b[i] = complex(.74*sample((i-d)&1023, f)+.26*sample((i-d-1)&1023, f), 0)
	}
	fft(a[:], false)
	fft(b[:], false)
	mx := 0.
	for i := 0; i <= 512; i++ {
		mx = math.Max(mx, cmplx.Abs(a[i])*cmplx.Abs(b[i]))
	}
	for i := 0; i <= 512; i++ {
		z := cmplx.Conj(a[i]) * b[i]
		m := cmplx.Abs(z)
		if m <= mx*1e-12 {
			continue
		}
		p[i] = z / complex(m, 0)
		if i == 512 {
			p[i] = complex(real(p[i])*.5, 0)
		}
		if i > 0 {
			p[4096-i] = cmplx.Conj(p[i])
		}
	}
	fft(p[:], true)
	j := -128
	for i := -127; i <= 128; i++ {
		if real(p[i&4095]) > real(p[j&4095]) {
			j = i
		}
	}
	if abs(j) == 128 {
		return float64(j) / 4
	}
	l, m, r := real(p[(j-1)&4095]), real(p[j&4095]), real(p[(j+1)&4095])
	return (float64(j) + .5*(l-r)/((l-m)+(r-m))) / 4
}

type steering [8]complex128

func steer(f, d float64) steering {
	var out steering
	for i := range out {
		s, c := math.Sincos((2 * pi * (f / 343)) * (.085 * float64(i) * d))
		out[i] = complex(c, s)
	}
	return out
}
func hdot(a, b *steering) complex128 {
	z := complex(0, 0)
	for i := range a {
		z += cmplx.Conj(a[i]) * b[i]
	}
	return z
}
func orthogonalize(p, q *steering) {
	z := hdot(p, q)
	for i := range q {
		q[i] -= p[i] * z
	}
}
func unit(a *steering) {
	z := complex(math.Sqrt(real(hdot(a, a))), 0)
	for i := range a {
		a[i] /= z
	}
}
func music(out []float64, f int, freq float64) {
	a, b := steer(freq, -.194+.001*float64(f%7)), steer(freq, .257-.001*float64(f%5))
	var p, q steering
	for i := range p {
		p[i] = a[i] + .25*b[i]
		q[i] = .4*a[i] - .7*b[i]
	}
	unit(&p)
	orthogonalize(&p, &q)
	unit(&q)
	for i := 0; i < 41; i++ {
		a = steer(freq, -.5+.025*float64(i))
		orthogonalize(&p, &a)
		orthogonalize(&q, &a)
		out[i] = 1 / math.Max(1e-28, real(hdot(&a, &a)))
	}
}
func array() []float64 {
	out := make([]float64, 4450)
	for i := 0; i < 50; i++ {
		for ch := 0; ch < 7; ch++ {
			out[89*i+ch] = gcc(i, ch)
		}
		music(out[89*i+7:], i, 950)
		music(out[89*i+48:], i, 1700)
	}
	return out
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	start := time.Now()
	var out []float64
	switch os.Args[1] {
	case "rir":
		out = rir()
	case "duct":
		out = duct()
	case "array":
		out = array()
	default:
		os.Exit(2)
	}
	elapsed := float64(time.Since(start).Nanoseconds()) * 1e-6
	h := uint32(2166136261)
	for _, x := range out {
		if math.IsNaN(x) || math.IsInf(x, 0) {
			os.Exit(3)
		}
		q := int32(math.Round(x / (1 + math.Abs(x)) * 1e7))
		h = (h ^ uint32(q)) * 16777619
	}
	fmt.Printf("%.9f %d\n", elapsed, h)
}
