// Go comparison arm for scaled HMM, exact binary elimination, and Gaussian HMC.
package main

import (
	"fmt"
	"math"
	"math/bits"
	"os"
	"sync"
)

const K, T, D = 32, 50000, 10

func quant(x float64) int64 { return int64(x * 100000) }
func obs(i int) int         { return (7*i + i/13) % 8 }

func table(n int, em bool) []float64 {
	a := make([]float64, K*n)
	for i := 0; i < K; i++ {
		sum := 0
		for j := 0; j < n; j++ {
			w := 1 + (i*17+j*13)%31
			if em && i%8 == j {
				w += 100
			}
			if !em && i == j {
				w += 200
			}
			a[i*n+j], sum = float64(w), sum+w
		}
		for j := 0; j < n; j++ {
			a[i*n+j] /= float64(sum)
		}
	}
	return a
}

func hmm() string {
	a, e := table(K, false), table(8, true)
	la, le := make([]float64, K*K), make([]float64, K*8)
	for i, x := range a {
		la[i] = math.Log(x)
	}
	for i, x := range e {
		le[i] = math.Log(x)
	}
	alpha, w, path := make([]float64, T*K), make([]byte, T*K), make([]byte, T)
	var score, next, b, bn [K]float64
	ll, gamma := 0.0, 0.0
	for t := 0; t < T; t++ {
		y, z := obs(t), 0.0
		for j := 0; j < K; j++ {
			sum, best, old := 1.0/K, math.Log(1.0/K), 0
			if t > 0 {
				sum, best = 0, math.Inf(-1)
				for i := 0; i < K; i++ {
					sum += alpha[(t-1)*K+i] * a[i*K+j]
					s := score[i] + la[i*K+j]
					if s > best {
						best, old = s, i
					}
				}
			}
			alpha[t*K+j] = sum * e[j*8+y]
			z += alpha[t*K+j]
			next[j], w[t*K+j] = best+le[j*8+y], byte(old)
		}
		for j := 0; j < K; j++ {
			alpha[t*K+j] /= z
		}
		score, next = next, score
		ll += math.Log(z)
	}
	max := 0
	for j := 1; j < K; j++ {
		if score[j] > score[max] {
			max = j
		}
	}
	best := score[max]
	for j := range b {
		b[j] = 1
	}
	for t := T - 1; t >= 0; t-- {
		path[t], max = byte(max), int(w[t*K+max])
		if t%127 == 0 {
			z := 0.0
			for j := 0; j < K; j++ {
				z += alpha[t*K+j] * b[j]
			}
			gamma += alpha[t*K+t%K] * b[t%K] / z
		}
		if t > 0 {
			y, z := obs(t), 0.0
			for i := 0; i < K; i++ {
				s := 0.0
				for j := 0; j < K; j++ {
					s += a[i*K+j] * e[j*8+y] * b[j]
				}
				bn[i] = s
				z += s
			}
			for i := 0; i < K; i++ {
				b[i] = bn[i] / z
			}
		}
	}
	var ph uint64
	for _, x := range path {
		ph = (131*ph + uint64(x)) % 1000000007
	}
	return fmt.Sprintf("%d:%d:%d:%d", quant(ll), quant(best), quant(gamma), ph)
}

type factor struct {
	mask  uint
	cells []float64
}

func spread(idx, m uint) uint {
	var s uint
	for ; m != 0; m &= m - 1 {
		if idx&1 != 0 {
			s |= m & -m
		}
		idx >>= 1
	}
	return s
}
func pack(s, m uint) uint {
	var idx uint
	j := uint(1)
	for ; m != 0; m &= m - 1 {
		if s&(m&-m) != 0 {
			idx |= j
		}
		j <<= 1
	}
	return idx
}
func family(i, pos, val int) factor {
	c, e := uint(1)<<i, uint(1)<<pos
	var p, q uint
	if i > 0 {
		p = c >> 1
	}
	if i%4 == 3 {
		q = c >> 3
	}
	m := (c | p | q) &^ e
	a := make([]float64, 1<<bits.OnesCount(m))
	for j := range a {
		s := spread(uint(j), m)
		if val != 0 {
			s |= e
		}
		k := 0
		if s&p != 0 {
			k++
		}
		if s&q != 0 {
			k += 2
		}
		z := float64(4+(i*11+k*7)%25) / 32
		if s&c != 0 {
			a[j] = z
		} else {
			a[j] = 1 - z
		}
	}
	return factor{m, a}
}
func bn() string {
	sum, mass := 0.0, 0.0
	for qi := 0; qi < 200; qi++ {
		x, pos, val := qi%20, (7*qi+13)%20, (qi/3)%2
		fs := make([]factor, 20)
		for i := range fs {
			fs[i] = family(i, pos, val)
		}
		for i := 0; i < 20; i++ {
			if i == x || i == pos {
				continue
			}
			bit, m := uint(1)<<i, uint(0)
			var bucket [20]factor
			n := 0
			left := fs[:0]
			for _, f := range fs {
				if f.mask&bit != 0 {
					bucket[n] = f
					n++
					m |= f.mask
				} else {
					left = append(left, f)
				}
			}
			m &^= bit
			a := make([]float64, 1<<bits.OnesCount(m))
			for j := range a {
				s := spread(uint(j), m)
				x, y := 1.0, 1.0
				for _, f := range bucket[:n] {
					x *= f.cells[pack(s, f.mask)]
					y *= f.cells[pack(s|bit, f.mask)]
				}
				a[j] = x + y
			}
			fs = append(left, factor{m, a})
		}
		a, b := 1.0, 1.0
		for _, f := range fs {
			a *= f.cells[0]
			if f.mask != 0 {
				b *= f.cells[1]
			} else {
				b *= f.cells[0]
			}
		}
		sum += b / (a + b)
		mass += math.Log(a + b)
	}
	return fmt.Sprintf("%d:%d", quant(sum), quant(mass))
}

const gamma64 uint64 = 0x9e3779b97f4a7c15

func mix(z uint64) uint64 {
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return z ^ (z >> 31)
}
func eval(q, g *[D]float64) float64 {
	lp := 0.0
	for j, x := range q {
		l, r, d := 0.0, 0.0, 1.2025
		if j > 0 {
			l = q[j-1]
		}
		if j < D-1 {
			r = q[j+1]
		}
		if j == 0 || j == D-1 {
			d = 1
		}
		g[j] = (0.45*(l+r) - d*x) / 0.7975
		lp += (0.5 * x) * g[j]
	}
	return lp
}
func kinetic(v *[D]float64) float64 {
	s := 0.0
	for _, x := range v {
		s += (0.5 * x) * x
	}
	return s
}
func chain(id int) string {
	s := mix(713 + gamma64*uint64(id+1))
	unit := func() float64 { s += gamma64; return 1 - float64(mix(s)>>11)/9007199254740992 }
	var x, q, g, gg, p, v [D]float64
	for j := range x {
		x[j] = float64(id - 1)
	}
	lp, yes := eval(&x, &g), 0
	draws := make([]float64, 5000*D)
	for i := 0; i < 5200; i++ {
		for j := 0; j < D; j++ {
			v[j] = math.Sqrt(-2*math.Log(unit())) * math.Cos(6.283185307179586*unit())
			p[j] = v[j] + (0.5*0.29)*g[j]
			q[j] = x[j]
		}
		next := 0.0
		for k := 0; k < 5; k++ {
			for j := 0; j < D; j++ {
				q[j] += 0.29 * p[j]
			}
			next = eval(&q, &gg)
			eps := 0.29
			if k == 4 {
				eps *= 0.5
			}
			for j := 0; j < D; j++ {
				p[j] += eps * gg[j]
			}
		}
		delta, u := (next-lp)+(kinetic(&v)-kinetic(&p)), unit()
		if delta >= 0 || math.Log(u) < delta {
			if i >= 200 {
				yes++
			}
			lp = next
			x = q
			g = gg
		}
		if i >= 200 {
			copy(draws[(i-200)*D:], x[:])
		}
	}
	sum := 0.0
	for i, v := range draws {
		sum += float64(1+i%D) * v
	}
	return fmt.Sprintf(":%d:%d", yes, quant(sum))
}
func hmc(parallel bool) string {
	var wg sync.WaitGroup
	var out [4]string
	for i := range out {
		if parallel {
			wg.Add(1)
			go func(j int) { defer wg.Done(); out[j] = chain(j) }(i)
		} else {
			out[i] = chain(i)
		}
	}
	wg.Wait()
	return "HMC" + out[0] + out[1] + out[2] + out[3]
}
func main() {
	var s string
	switch os.Args[1] {
	case "hmm":
		s = hmm()
	case "bn":
		s = bn()
	case "hmc1":
		s = hmc(false)
	case "hmc4":
		s = hmc(true)
	default:
		os.Exit(2)
	}
	fmt.Println("CHECK", s)
}
