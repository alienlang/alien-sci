// Dense cone projection ADMM reference (the same equations as baseline.c).
package main

import (
	"bufio"
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
	"time"
)

type problem struct {
	n, m, ne, nl, count int
	soc                 []int
	p, q, a, b          []float64
}

type answer struct {
	obj float64
	x   []float64
}

func fixture(path string) problem {
	f, err := os.Open(path)
	if err != nil {
		panic(err)
	}
	defer f.Close()
	r := bufio.NewReader(f)
	var p problem
	var nc int
	_, err = fmt.Fscan(r, &p.n, &p.m, &p.ne, &p.nl, &nc, &p.count)
	if err != nil || p.n < 1 || p.n > 64 || p.m < 1 || p.m > 832 || p.count < 1 || p.count > 20 ||
		p.ne < 0 || p.ne > p.m || p.nl < 0 || p.nl > p.m-p.ne || nc < 0 || nc > p.m/2 {
		panic("invalid benchmark fixture shape")
	}
	p.soc = make([]int, nc)
	left := p.m - p.ne - p.nl
	for i := range p.soc {
		if _, err := fmt.Fscan(r, &p.soc[i]); err != nil || p.soc[i] < 2 || p.soc[i] > left {
			panic("invalid SOC width")
		}
		left -= p.soc[i]
	}
	if left != 0 {
		panic("invalid cone partition")
	}
	read := func(n int) []float64 {
		v := make([]float64, n)
		for i := range v {
			if _, err := fmt.Fscan(r, &v[i]); err != nil || math.IsNaN(v[i]) || math.IsInf(v[i], 0) {
				panic("invalid benchmark data")
			}
		}
		return v
	}
	p.p, p.q, p.a, p.b = read(p.n*p.n), read(p.n), read(p.m*p.n), read(p.m)
	return p
}

func dot(x, y []float64) float64 {
	s := 0.0
	for i, v := range x {
		s += v * y[i]
	}
	return s
}

func project(p problem, s []float64) {
	for i := 0; i < p.ne; i++ {
		s[i] = 0
	}
	off := p.ne + p.nl
	for i := p.ne; i < off; i++ {
		s[i] = math.Max(0, s[i])
	}
	for _, w := range p.soc {
		v := s[off : off+w]
		norm, h := math.Sqrt(dot(v[1:], v[1:])), v[0]
		if norm <= -h {
			for i := range v {
				v[i] = 0
			}
		} else if norm > h {
			v[0] = 0.5 * (norm + h)
			f := v[0] / norm
			for i := 1; i < w; i++ {
				v[i] *= f
			}
		}
		off += w
	}
}

func factor(p problem) []float64 {
	n, m := p.n, p.m
	l := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			v := p.p[i*n+j]
			if i == j {
				v += 1e-8
			}
			for k := 0; k < m; k++ {
				v += p.a[k*n+i] * p.a[k*n+j]
			}
			v -= dot(l[i*n:i*n+j], l[j*n:j*n+j])
			if i == j {
				if !(v > 0) {
					panic("non-positive Cholesky pivot")
				}
				l[i*n+j] = math.Sqrt(v)
			} else {
				l[i*n+j] = v / l[j*n+j]
			}
		}
	}
	return l
}

func triangular(l, x []float64, n int) {
	for i := 0; i < n; i++ {
		x[i] = (x[i] - dot(l[i*n:i*n+i], x[:i])) / l[i*n+i]
	}
	for i := n - 1; i >= 0; i-- {
		for j := i + 1; j < n; j++ {
			x[i] -= l[j*n+i] * x[j]
		}
		x[i] /= l[i*n+i]
	}
}

func kkt(p problem, x, s, z, ax []float64) (float64, bool) {
	n, m := p.n, p.m
	for i := 0; i < m; i++ {
		if !(math.Abs(ax[i]+s[i]-p.b[i]) <= 2e-10) {
			return 0, false
		}
	}
	xpx := 0.0
	for j := 0; j < n; j++ {
		px := dot(p.p[j*n:(j+1)*n], x)
		xpx += x[j] * px
		d := px + p.q[j]
		for i := 0; i < m; i++ {
			d += p.a[i*n+j] * z[i]
		}
		if !(math.Abs(d) <= 2e-10) {
			return 0, false
		}
	}
	qx := dot(p.q, x)
	return 0.5*xpx + qx, math.Abs(xpx+qx+dot(p.b, z)) <= 2e-10 && math.Abs(dot(s, z)) <= 2e-10
}

func solve(p problem) answer {
	n, m := p.n, p.m
	l, x := factor(p), make([]float64, n)
	s, z, ax, t := make([]float64, m), make([]float64, m), make([]float64, m), make([]float64, m)
	for it := 1; it <= 20000; it++ {
		for i := 0; i < m; i++ {
			t[i] = p.b[i] - s[i] - z[i]
		}
		for j := 0; j < n; j++ {
			x[j] = 1e-8*x[j] - p.q[j]
		}
		for i := 0; i < m; i++ {
			for j := 0; j < n; j++ {
				x[j] += p.a[i*n+j] * t[i]
			}
		}
		triangular(l, x, n)
		for i := 0; i < m; i++ {
			ax[i] = dot(p.a[i*n:(i+1)*n], x)
			t[i] = 1.6*ax[i] - 0.6*(p.b[i]-s[i]) - p.b[i] + z[i]
			s[i] = -t[i]
		}
		project(p, s)
		for i := 0; i < m; i++ {
			z[i] = t[i] + s[i]
		}
		if it%5 == 0 {
			if o, ok := kkt(p, x, s, z, ax); ok {
				return answer{o, x}
			}
		}
	}
	panic("ADMM did not meet the KKT tolerance")
}

func fingerprint(a answer) string {
	var b strings.Builder
	q := func(x float64) string { return strconv.FormatInt(int64(math.Round(x*1e7)), 10) }
	b.WriteString(q(a.obj))
	for _, x := range a.x {
		b.WriteByte(':')
		b.WriteString(q(x))
	}
	return b.String()
}

func main() {
	p := fixture(os.Args[1])
	solve(p)
	out := make([]answer, p.count)
	t := time.Now()
	for i := range out {
		out[i] = solve(p)
	}
	ms := float64(time.Since(t).Nanoseconds()) * 1e-6
	key := fingerprint(out[0])
	for _, r := range out[1:] {
		if fingerprint(r) != key {
			panic("nondeterministic quantized solution")
		}
	}
	fmt.Printf("%.9f %s\n", ms, key)
}
