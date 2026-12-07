// Native Go baseline with the same indexed heap and explicit spatial discretizations.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const unreachable = 1e100

func sq(x float64) float64 { return x * x }
func fixture(w int, level bool) []float64 {
	f := make([]float64, w*w)
	for i := range f {
		x, y := i%w, i/w
		if level {
			f[i] = sq(1-sq(float64(x-64)*0.015625))*sq(1-sq(float64(y-64)*0.015625)) - 0.25
		} else if !(x > 0 && x%37 == 0 && y%56 < 40) {
			f[i] = 1 + 0.125*float64((13*x+7*y)&7)
		}
	}
	return f
}
func near(w, i, ax, d int) int {
	j, s := i%w, 1
	if ax == 1 {
		j, s = i/w, w
	}
	if j+d < 0 || j+d >= w {
		return -1
	}
	return i + d*s
}
func accepted(v []float64, p []int32, j int) float64 {
	if j < 0 || (p != nil && p[j] != -2) {
		return unreachable
	}
	return v[j]
}
func axis(v []float64, p []int32, w, i, ax int, second bool) (float64, float64) {
	a, b := accepted(v, p, near(w, i, ax, -1)), accepted(v, p, near(w, i, ax, 1))
	d := -2
	if b < a {
		a, d = b, 2
	}
	if second {
		z := accepted(v, p, near(w, i, ax, d))
		if z < a && a < unreachable {
			return a + (a-z)/3, 2.25
		}
	}
	return a, 1
}
func update(v []float64, p []int32, w, i int, f float64, second bool) float64 {
	a, wa := axis(v, p, w, i, 0, second)
	b, wb := axis(v, p, w, i, 1, second)
	if b < a {
		a, b, wa, wb = b, a, wb, wa
	}
	if a == unreachable {
		return unreachable
	}
	s, d := (1/float64(w))/f, b-a
	c := sq(s) - wa*sq(d)
	if c <= 0 {
		return a + s/math.Sqrt(wa)
	}
	z := wa * d
	return b + c/(z+math.Sqrt(sq(z)+(wa+wb)*c))
}

type heap struct {
	ids  []int
	pos  []int32
	size int
}

func prior(v []float64, i, j int) bool { return v[i] < v[j] || (v[i] == v[j] && i < j) }
func (h heap) place(k, i int)          { h.ids[k], h.pos[i] = i, int32(k) }
func (h heap) up(v []float64, k, i int) {
	for k > 0 {
		j := (k - 1) / 2
		a := h.ids[j]
		if !prior(v, i, a) {
			break
		}
		h.place(k, a)
		k = j
	}
	h.place(k, i)
}
func (h heap) down(v []float64, k, i int) {
	for l := 2*k + 1; l < h.size; l = 2*k + 1 {
		j := l
		if l+1 < h.size && prior(v, h.ids[l+1], h.ids[l]) {
			j = l + 1
		}
		a := h.ids[j]
		if !prior(v, a, i) {
			break
		}
		h.place(k, a)
		k = j
	}
	h.place(k, i)
}
func march(f []float64, w int) []float64 {
	v := make([]float64, len(f))
	h := heap{make([]int, len(f)), make([]int32, len(f)), 1}
	for i := 1; i < len(f); i++ {
		v[i], h.pos[i] = unreachable, -1
	}
	for h.size > 0 {
		i := h.ids[0]
		h.size--
		h.pos[i] = -2
		if h.size > 0 {
			h.down(v, 0, h.ids[h.size])
		}
		for k := 0; k < 4; k++ {
			j := near(w, i, k/2, 2*(k&1)-1)
			if j < 0 || h.pos[j] == -2 || f[j] == 0 {
				continue
			}
			a, old, pos := update(v, h.pos, w, j, f[j], true), v[j], int(h.pos[j])
			if a == old {
				continue
			}
			v[j] = a
			if pos == -1 {
				h.up(v, h.size, j)
				h.size++
			} else if a < old {
				h.up(v, pos, j)
			} else {
				h.down(v, pos, j)
			}
		}
	}
	return v
}
func sweep(f []float64, w int) []float64 {
	v := make([]float64, len(f))
	for i := 1; i < len(v); i++ {
		v[i] = unreachable
	}
	for pass := 0; pass < 2; pass++ {
		changed := false
		for dir := 0; dir < 4; dir++ {
			for k := range v {
				x, y := k%w, k/w
				if dir&1 != 0 {
					x = w - 1 - x
				}
				if dir&2 != 0 {
					y = w - 1 - y
				}
				i := y*w + x
				if i == 0 || f[i] == 0 {
					continue
				}
				a := update(v, nil, w, i, f[i], false)
				if a < v[i] {
					v[i] = a
					changed = true
				}
			}
		}
		if !changed {
			break
		}
	}
	return v
}
func weno(a, b, c, d, e float64) float64 {
	eps := 1e-99 + 1e-6*max(sq(a), sq(b), sq(c), sq(d), sq(e))
	s0 := eps + (1.0833333333333333*sq((a-2*b)+c) + 0.25*sq((a-4*b)+3*c))
	s1 := eps + (1.0833333333333333*sq((b-2*c)+d) + 0.25*sq(b-d))
	s2 := eps + (1.0833333333333333*sq((c-2*d)+e) + 0.25*sq((3*c-4*d)+e))
	m := min(s0, s1, s2)
	w0, w1, w2 := 0.1*sq(m/s0), 0.6*sq(m/s1), 0.3*sq(m/s2)
	p0, p1, p2 := (2*a-7*b)+11*c, (-b+5*c)+2*d, (2*c+5*d)-e
	return ((w0*p0 + w1*p1) + w2*p2) / (6 * ((w0 + w1) + w2))
}
func sample(u []float64, i, j, s, w, d int) float64 {
	if j+d < 0 {
		d += w
	} else if j+d >= w {
		d -= w
	}
	return u[i+s*d]
}
func flux(u []float64, i, j, s, w int, speed float64) float64 {
	d := 1
	if speed < 0 {
		d = -1
	}
	m := float64(d * w)
	a, b, c := sample(u, i, j, s, w, -3*d), sample(u, i, j, s, w, -2*d), sample(u, i, j, s, w, -d)
	z, p, q := u[i], sample(u, i, j, s, w, d), sample(u, i, j, s, w, 2*d)
	return speed * weno(m*(b-a), m*(c-b), m*(z-c), m*(p-z), m*(q-p))
}
func stage(b, u []float64, w int, mix float64) []float64 {
	v := make([]float64, len(u))
	for i := range v {
		f := 0 - (flux(u, i, i%w, 1, w, 0.625) + flux(u, i, i/w, w, w, -0.375))
		v[i] = b[i] + mix*((u[i]-b[i])+0.00390625*f)
	}
	return v
}
func advect(v []float64, w int) []float64 {
	for j := 0; j < 40; j++ {
		a := stage(v, v, w, 1)
		b := stage(v, a, w, 0.25)
		v = stage(v, b, w, 0.6666666666666666)
	}
	return v
}
func checksum(v []float64) uint32 {
	h := uint32(2166136261)
	for _, x := range v {
		if math.IsInf(x, 0) || math.IsNaN(x) {
			panic("nonfinite output")
		}
		q := int32(math.MinInt32)
		if x != unreachable {
			q = int32(math.Floor(1e6*x + 0.5))
		}
		h = (h ^ uint32(q)) * 16777619
	}
	return h
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	job := os.Args[1]
	w := 256
	solve := march
	switch job {
	case "fmm":
	case "fsm":
		solve = sweep
	case "weno":
		w, solve = 128, advect
	default:
		os.Exit(2)
	}
	f := fixture(w, w == 128)
	expected := checksum(solve(f, w))
	start := time.Now()
	v := solve(f, w)
	elapsed := time.Since(start)
	got := checksum(v)
	if got != expected {
		panic("timed checksum drift")
	}
	fmt.Printf("%s %.9f %d\n", job, float64(elapsed.Nanoseconds())/1e6, got)
}
