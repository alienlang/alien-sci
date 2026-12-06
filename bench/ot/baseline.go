// Go reference for the same solver, stopping rules and fixtures as the Alien arm.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const s, e, g, z, k = 256, 96, 64, 64 * 64, 4

func check(ok bool) {
	if !ok {
		panic("OT benchmark certificate failed")
	}
}
func finite(x float64) bool { return !math.IsInf(x, 0) && !math.IsNaN(x) }
func abs(x int) int {
	if x < 0 {
		return -x
	}
	return x
}
func mass(v []float64) float64 {
	var s, c float64
	for _, x := range v {
		y := x - c
		t := s + y
		c = (t - s) - y
		s = t
	}
	return s
}
func update(mat, w, op, out []float64) {
	for i := 0; i < s; i++ {
		row := mat[i*s : (i+1)*s]
		peak, sum := math.Inf(-1), 0.0
		for j, x := range row {
			if d := op[j] - x; d > peak {
				peak = d
			}
		}
		for j, x := range row {
			sum += math.Exp(((op[j] - x) - peak) / 0.05)
		}
		out[i] = 0.05*math.Log(w[i]) - (peak + 0.05*math.Log(sum))
	}
}
func sinkhorn(a, b, c []float64) ([]float64, float64) {
	ct, p := make([]float64, s*s), make([]float64, s*s)
	var f, g, cols [s]float64
	for i := 0; i < s; i++ {
		for j := 0; j < s; j++ {
			ct[j*s+i] = c[i*s+j]
		}
	}
	for it := 0; it < 100; it++ {
		update(c, a, g[:], f[:])
		update(ct, b, f[:], g[:])
	}
	var cost, ent, er, ec float64
	for i := 0; i < s; i++ {
		row := 0.0
		for j := 0; j < s; j++ {
			h := i*s + j
			z := ((f[i] - c[h]) + g[j]) / 0.05
			x := math.Exp(z)
			p[h] = x
			row += x
			cols[j] += x
			cost += x * c[h]
			if x != 0 {
				ent += x * (z - 1)
			}
		}
		er += math.Abs(row - a[i])
	}
	for j := 0; j < s; j++ {
		ec += math.Abs(cols[j] - b[j])
	}
	check(finite(cost+0.05*ent) && finite(er) && finite(ec))
	return p, cost
}
func emd(a, b, c []float64) ([]float64, float64) {
	scale := 0.0
	for _, x := range c {
		scale = math.Max(scale, math.Abs(x))
	}
	if scale > 0 && scale != 1 {
		scaled := make([]float64, len(c))
		for i, x := range c {
			scaled[i] = x / scale
		}
		c = scaled
	}
	const v, l = 2 * e, 2*e - 1
	var ids [l]int
	var head, par, slots, depth, queue, path [v]int
	var next [2 * l]int
	var flow [l]float64
	var dual [v]float64
	i, j, u, w := 0, 0, a[0], b[0]
	for k := 0; k < l; k++ {
		x := math.Min(u, w)
		ids[k], flow[k] = i*e+j, x
		if k+1 == l {
			break
		}
		if i+1 < e && (j+1 == e || u <= w) {
			i++
			u, w = a[i], w-x
		} else {
			j++
			u, w = u-x, b[j]
		}
	}
	bland := false
	for it := 0; ; it++ {
		for j := range head {
			head[j] = -1
		}
		for k, h := range ids {
			i, j := h/e, e+h%e
			next[2*k], head[i] = head[i], 2*k
			next[2*k+1], head[j] = head[j], 2*k+1
		}
		par[0], dual[0], depth[0], queue[0] = -1, 0, 0, 0
		for q, t := 0, 1; q < t; q++ {
			v := queue[q]
			for arc := head[v]; arc >= 0; arc = next[arc] {
				k := arc / 2
				h := ids[k]
				w := h / e
				if v < e {
					w = e + h%e
				}
				if w == par[v] {
					continue
				}
				par[w], slots[w], depth[w], dual[w], queue[t] = v, k, depth[v]+1, c[h]-dual[v], w
				t++
			}
		}
		enter, best := -1, -2.5e-14
		for i := 0; i < e && !(bland && enter >= 0); i++ {
			for j := 0; j < e; j++ {
				k, v := i*e+j, e+j
				rc := c[k] - (dual[i] + dual[v])
				if rc < best && par[i] != v && par[v] != i {
					enter, best = k, rc
					if bland {
						break
					}
				}
			}
		}
		if enter < 0 {
			break
		}
		check(it < 20000)
		i, j, leave, len := enter/e, e+enter%e, -1, 0
		step := 0.0
		for i != j {
			left := depth[i] >= depth[j]
			v := j
			if left {
				v = i
			}
			k := slots[v]
			minus := (left && v < e) || (!left && v >= e)
			path[len] = k + 1
			if minus {
				path[len] = -k - 1
			}
			len++
			if minus && (leave < 0 || flow[k] < step || (flow[k] == step && ids[k] < ids[leave])) {
				leave, step = k, flow[k]
			}
			if left {
				i = par[v]
			} else {
				j = par[v]
			}
		}
		for _, h := range path[:len] {
			if h < 0 {
				flow[-h-1] -= step
			} else {
				flow[h-1] += step
			}
		}
		ids[leave], flow[leave] = enter, step
		bland = step < 1e-16
	}
	p := make([]float64, e*e)
	var totals [v]float64
	var terms [l]float64
	var du, dv [e]float64
	for k, h := range ids {
		p[h] = flow[k]
		totals[h/e] += flow[k]
		totals[e+h%e] += flow[k]
		terms[k] = flow[k] * c[h]
	}
	var er, ec float64
	for i := 0; i < e; i++ {
		er += math.Abs(totals[i] - a[i])
		ec += math.Abs(totals[e+i] - b[i])
		du[i], dv[i] = a[i]*dual[i], b[i]*dual[e+i]
		for j := 0; j < e; j++ {
			check(dual[i]+dual[e+j]-c[i*e+j] < 1e-12)
		}
	}
	cost := mass(terms[:])
	check(er < 1e-12 && ec < 1e-12 && math.Abs(cost-(mass(du[:])+mass(dv[:]))) < 1e-11)
	return p, cost * scale
}
func filter(k, v, tmp, out []float64) {
	for y := 0; y < g; y++ {
		for x := 0; x < g; x++ {
			s := 0.0
			for j := 0; j < g; j++ {
				s += k[abs(j-x)] * v[y*g+j]
			}
			tmp[y*g+x] = s
		}
	}
	for y := 0; y < g; y++ {
		for x := 0; x < g; x++ {
			s := 0.0
			for j := 0; j < g; j++ {
				s += k[abs(j-y)] * tmp[j*g+x]
			}
			out[y*g+x] = s
		}
	}
}
func barycenter(a [][]float64) []float64 {
	var kernel [g]float64
	for i := range kernel {
		kernel[i] = math.Exp(-float64(i*i) / 48)
	}
	v, out := make([]float64, k*z), make([]float64, k*z)
	tmp, u, q := make([]float64, z), make([]float64, z), make([]float64, z)
	for i := range v {
		v[i] = 1
	}
	for it := 0; it < 40; it++ {
		for i := range q {
			q[i] = 0
		}
		for j := 0; j < k; j++ {
			filter(kernel[:], v[j*z:(j+1)*z], tmp, u)
			for i := range u {
				u[i] = a[j][i] / u[i]
			}
			block := out[j*z : (j+1)*z]
			filter(kernel[:], u, tmp, block)
			for i := range q {
				q[i] += 0.25 * math.Log(block[i])
			}
		}
		for i, x := range q {
			q[i] = math.Exp(x)
		}
		sum := mass(q)
		check(finite(sum) && sum > 0)
		if it == 39 {
			inv := 1 / sum
			for i := range q {
				q[i] *= inv
			}
			check(math.Abs(mass(q)-1) < 5e-14)
		} else {
			for j := 0; j < k; j++ {
				for i := range q {
					v[j*z+i] = q[i] / out[j*z+i]
				}
			}
		}
	}
	return q
}
func fixture(mode string) func() ([]float64, float64) {
	switch mode {
	case "sinkhorn":
		a, c := make([]float64, s), make([]float64, s*s)
		for i := range a {
			a[i] = 1.0 / s
			for j := 0; j < s; j++ {
				c[i*s+j] = float64((i-j)*(i-j)+(17*i+13*j)%29) / 65536
			}
		}
		return func() ([]float64, float64) { return sinkhorn(a, a, c) }
	case "emd":
		a, b, c := make([]float64, e), make([]float64, e), make([]float64, e*e)
		for i := range a {
			a[i], b[i] = float64(i+1)/4656, float64(1+13*(i+83)%e)/4656
			for j := 0; j < e; j++ {
				c[i*e+j] = float64(abs(j-(37*i+13)%e)) + float64((11*i+7*j)%31)/256
			}
		}
		return func() ([]float64, float64) { return emd(a, b, c) }
	case "barycenter":
		a := make([][]float64, k)
		for j, center := range [k][2]int{{19, 22}, {39, 25}, {27, 43}, {46, 40}} {
			a[j] = make([]float64, z)
			for i := range a[j] {
				x, y := i%g-center[0], i/g-center[1]
				a[j][i] = math.Exp(-float64(x*x+y*y) / 24)
			}
			inv := 1 / mass(a[j])
			for i := range a[j] {
				a[j][i] *= inv
			}
		}
		return func() ([]float64, float64) { return barycenter(a), 0 }
	}
	panic("unknown workload")
}
func digest(v []float64, cost float64, includeCost bool) uint32 {
	h := uint32(2166136261)
	for _, x := range v {
		h = (h ^ uint32(uint64(x*1e9+0.5))) * 16777619
	}
	if includeCost {
		h = (h ^ uint32(uint64(cost*1e9+0.5))) * 16777619
	}
	return h
}
func main() {
	mode := os.Args[1]
	solve := fixture(mode)
	p, c := solve()
	want := digest(p, c, mode != "barycenter")
	best := int64(1<<63 - 1)
	for i := 0; i < 3; i++ {
		t := time.Now()
		p, c := solve()
		elapsed := time.Since(t).Nanoseconds()
		if elapsed < best {
			best = elapsed
		}
		check(digest(p, c, mode != "barycenter") == want)
	}
	fmt.Printf("CHECK %d %d\n", want, best)
}
