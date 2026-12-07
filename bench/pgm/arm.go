package main

import (
	"fmt"
	"math"
	"time"
)

const offset uint32 = 2166136261

func mix(z uint32, x float64) uint32 { return (z ^ uint32(int64(math.Round(x*1000000)))) * 16777619 }
func packed(z uint32, x []float64) uint32 {
	for _, v := range x {
		z = mix(z, v)
	}
	return z
}
func normalize(x []float64, linear bool) float64 {
	peak, sum := math.Inf(-1), 0.0
	for _, v := range x {
		if v > peak {
			peak = v
		}
	}
	for i, v := range x {
		q := math.Exp(v - peak)
		sum += q
		if linear {
			x[i] = q
		}
	}
	norm := math.Log(sum)
	for i, v := range x {
		if linear {
			x[i] = v / sum
		} else {
			x[i] = (v - peak) - norm
		}
	}
	return peak + norm
}
func link(v, a []float64, stride int) float64 {
	peak, sum := math.Inf(-1), 0.0
	for i, x := range v {
		if s := x + a[i*stride]; s > peak {
			peak = s
		}
	}
	if math.IsInf(peak, -1) {
		return peak
	}
	for i, x := range v {
		sum += math.Exp(x + a[i*stride] - peak)
	}
	return peak + math.Log(sum)
}
func smooth(n, k int, s, a, e, g, x []float64) float64 {
	f, b, rhs := make([]float64, n*k), make([]float64, n*k), make([]float64, k)
	total, err := 0.0, 0.0
	for j := 0; j < k; j++ {
		f[j] = s[j] + e[j]
	}
	for t := 0; t < n; t++ {
		off := t * k
		if t > 0 {
			for j := 0; j < k; j++ {
				f[off+j] = link(f[off-k:off], a[j:], k) + e[off+j]
			}
		}
		y := normalize(f[off:off+k], false) - err
		next := total + y
		err = (next - total) - y
		total = next
	}
	for t := n - 2; t >= 0; t-- {
		off := t * k
		for j := 0; j < k; j++ {
			rhs[j] = e[off+k+j] + b[off+k+j]
		}
		for i := 0; i < k; i++ {
			b[off+i] = link(rhs, a[i*k:], 1)
		}
		normalize(b[off:off+k], false)
	}
	for t := 0; t < n; t++ {
		off := t * k
		for i := 0; i < k; i++ {
			g[off+i] = f[off+i] + b[off+i]
		}
		normalize(g[off:off+k], true)
		if t+1 == n {
			continue
		}
		for j := 0; j < k; j++ {
			rhs[j] = e[off+k+j] + b[off+k+j]
		}
		row := x[off*k : off*k+k*k]
		for i := 0; i < k; i++ {
			for j := 0; j < k; j++ {
				row[i*k+j] = (f[off+i] + a[i*k+j]) + rhs[j]
			}
		}
		normalize(row, true)
	}
	return total
}
func viterbi(n, k int, a, e []float64, path []int) float64 {
	x, y, prev := make([]float64, k), make([]float64, k), make([]int, n*k)
	copy(x, e[:k])
	for t := 1; t < n; t++ {
		for j := 0; j < k; j++ {
			peak, who := math.Inf(-1), 0
			for i := 0; i < k; i++ {
				if v := x[i] + a[i*k+j]; v > peak {
					peak, who = v, i
				}
			}
			y[j] = peak + e[t*k+j]
			prev[t*k+j] = who
		}
		x, y = y, x
	}
	best := 0
	for j := 1; j < k; j++ {
		if x[j] > x[best] {
			best = j
		}
	}
	val := x[best]
	for t := n - 1; t >= 0; t-- {
		path[t] = best
		if t > 0 {
			best = prev[t*k+best]
		}
	}
	return val
}
func stochastic(x []float64, d int) {
	for i := 0; i < len(x); i += d {
		z := 0.0
		for _, q := range x[i : i+d] {
			z += q
		}
		for j := i; j < i+d; j++ {
			x[j] /= z
		}
	}
}
func hmm() uint32 {
	const n, k, d = 10000, 16, 8
	var ids [n]int
	var pi, lp [k]float64
	var a, la [k * k]float64
	var b, lb [k * d]float64
	var hist [11]float64
	e, g, x := make([]float64, n*k), make([]float64, n*k), make([]float64, (n-1)*k*k)
	for t := range ids {
		ids[t] = (5*t + t/13 + t/41) % d
	}
	for i := 0; i < k; i++ {
		pi[i] = float64(1 + (7*i+3)%17)
		for j := 0; j < k; j++ {
			a[i*k+j] = float64(1 + (5*i+3*j+i*j)%17)
		}
		for j := 0; j < d; j++ {
			b[i*d+j] = float64(1 + (5*i+7*j+i*j)%11)
		}
	}
	stochastic(pi[:], k)
	stochastic(a[:], k)
	stochastic(b[:], d)
	for q := range hist {
		for i, v := range pi {
			lp[i] = math.Log(v)
		}
		for i, v := range a {
			la[i] = math.Log(v)
		}
		for i, v := range b {
			lb[i] = math.Log(v)
		}
		for t := 0; t < n; t++ {
			for j := 0; j < k; j++ {
				e[t*k+j] = lb[j*d+ids[t]]
			}
		}
		hist[q] = smooth(n, k, lp[:], la[:], e, g, x)
		if q > 0 && hist[q] < hist[q-1] {
			panic("decreasing likelihood")
		}
		if q == 10 {
			break
		}
		copy(pi[:], g[:k])
		a = [k * k]float64{}
		b = [k * d]float64{}
		for t := 0; t < n-1; t++ {
			for j := 0; j < k*k; j++ {
				a[j] += x[t*k*k+j]
			}
		}
		for t := 0; t < n; t++ {
			for j := 0; j < k; j++ {
				b[j*d+ids[t]] += g[t*k+j]
			}
		}
		stochastic(pi[:], k)
		stochastic(a[:], k)
		stochastic(b[:], d)
	}
	return packed(packed(packed(packed(offset, hist[:]), pi[:]), a[:]), b[:])
}
func crf() uint32 {
	const n, k = 64, 12
	var s [k]float64
	var a [k * k]float64
	var e, g [n * k]float64
	var x [(n - 1) * k * k]float64
	var path [n]int
	z := offset
	for i := 0; i < k; i++ {
		for j := 0; j < k; j++ {
			a[i*k+j] = float64((7*i+5*j+i*j)%19-9) / 17
		}
	}
	for q := 0; q < 200; q++ {
		for t := 0; t < n; t++ {
			for j := 0; j < k; j++ {
				e[t*k+j] = float64((7*q+3*t+13*j)%29-14) / 13
			}
		}
		z = mix(z, smooth(n, k, s[:], a[:], e[:], g[:], x[:]))
		z = mix(z, viterbi(n, k, a[:], e[:], path[:]))
		z = mix(z, g[q*53%(n*k)])
		z = mix(z, x[q*137%((n-1)*k*k)])
		for _, j := range path {
			z = mix(z, float64(j))
		}
	}
	return z
}

const vCount, aCount = 256, 1216

type arc struct {
	v, sib int
	h      float64
}
type grid struct {
	arcs   [aCount]arc
	adj    [vCount][5]int
	degree [vCount]int
	n      int
}

func (g *grid) add(v, sib int, h float64) {
	g.adj[v][g.degree[v]] = g.n
	g.degree[v]++
	g.arcs[g.n] = arc{v, sib, h}
	g.n++
}
func (g *grid) variable(fv []float64, v, skip int) [2]float64 {
	var row [2]float64
	for i := g.degree[v] - 1; i >= 0; i-- {
		q := g.adj[v][i]
		if q != skip {
			row[0] += fv[2*q]
			row[1] += fv[2*q+1]
		}
	}
	return row
}
func ladd(a, b float64) float64 {
	if a < b {
		a, b = b, a
	}
	return a + math.Log1p(math.Exp(b-a))
}
func damp(row [2]float64, old []float64) {
	normalize(row[:], false)
	for j := 0; j < 2; j++ {
		old[j] = ladd(math.Log(0.35)+old[j], math.Log(0.65)+row[j])
	}
}
func ising() uint32 {
	var g grid
	var fv, vf [2 * aCount]float64
	for i := 0; i < vCount; i++ {
		h, j := float64((7*i)%19-9)/90, float64(12+i%5)/50
		g.add(i, -1, h)
		if i%16 != 15 {
			q := g.n
			g.add(i, q+1, j)
			g.add(i+1, q, j)
		}
		if i < 240 {
			q := g.n
			g.add(i, q+1, j)
			g.add(i+16, q, j)
		}
	}
	for i := range fv {
		fv[i], vf[i] = -math.Ln2, -math.Ln2
	}
	for t := 0; t < 25; t++ {
		for i, a := range g.arcs {
			damp(g.variable(fv[:], a.v, i), vf[2*i:])
		}
		for i, a := range g.arcs {
			row := [2]float64{a.h, -a.h}
			if a.sib >= 0 {
				j := 2 * a.sib
				row = [2]float64{ladd(a.h+vf[j], -a.h+vf[j+1]), ladd(-a.h+vf[j], a.h+vf[j+1])}
			}
			damp(row, fv[2*i:])
		}
	}
	z := offset
	for i := 0; i < vCount; i++ {
		row := g.variable(fv[:], i, -1)
		normalize(row[:], true)
		z = packed(z, row[:])
	}
	return z
}
func main() {
	a := time.Now()
	h := hmm()
	b := time.Now()
	c := crf()
	d := time.Now()
	i := ising()
	e := time.Now()
	fmt.Println(b.Sub(a).Nanoseconds(), d.Sub(b).Nanoseconds(), e.Sub(d).Nanoseconds(), h, c, i)
}
