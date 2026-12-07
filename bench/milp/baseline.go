// Contiguous row-major two-phase and dual-simplex baseline for the MILP benchmark.
package main

import (
	"bufio"
	"container/heap"
	"fmt"
	"math"
	"os"
	"strconv"
	"time"
)

const eps = 1e-12

type dict struct {
	h, w        int
	d           []float64
	basic, free []int
}
type model struct {
	h, w, k int
	a, b, c []float64
}
type face struct {
	j         int
	sign, cap float64
}
type path struct {
	f      face
	parent *path
}
type job struct {
	lb     float64
	ticket int
	basis  *dict
	path   *path
}

func newDict(h, w int) *dict {
	return &dict{h, w, make([]float64, (h+2)*(w+2)), make([]int, h), make([]int, w+1)}
}
func (d *dict) row(i int) []float64     { w := d.w + 2; return d.d[i*w : (i+1)*w] }
func first(labels []int, i, j int) bool { return j < 0 || labels[i] < labels[j] }

func (d *dict) pivot(r, s int) {
	p := d.row(r)
	div := p[s]
	for i := 0; i < d.h+2; i++ {
		if i == r {
			continue
		}
		q := d.row(i)
		if q[s] == 0 {
			continue
		}
		f := q[s] / div
		for j := range q {
			if j != s {
				q[j] -= f * p[j]
			}
		}
		q[s] = -f
	}
	p[s] = 1
	for j := range p {
		p[j] /= div
	}
	d.basic[r], d.free[s] = d.free[s], d.basic[r]
}
func (d *dict) primal(obj, left int) {
	h, w := d.h, d.w
	rhs := w + 1
	for ; left >= 0; left-- {
		s := -1
		for j, id := range d.free {
			if id >= 0 && d.row(obj)[j] < -eps && first(d.free, j, s) {
				s = j
			}
		}
		if s < 0 {
			return
		}
		if left == 0 {
			panic("primal budget")
		}
		theta, dust := math.Inf(1), 1.0
		for i := 0; i < h; i++ {
			dust = math.Max(dust, math.Abs(d.row(i)[s]))
		}
		dust *= eps
		for i := 0; i < h; i++ {
			q := d.row(i)
			if q[s] > dust {
				theta = math.Min(theta, math.Max(0, q[rhs]+eps)/q[s])
			}
		}
		r, pick := -1, 0.0
		for i := 0; i < h; i++ {
			q := d.row(i)
			p := q[s]
			if p <= dust {
				continue
			}
			v := math.Max(0, q[rhs]) / p
			if left&63 != 0 {
				if v <= theta && (p > pick || (p == pick && first(d.basic, i, r))) {
					r, pick = i, p
				}
			} else if r < 0 || v < pick || (v == pick && first(d.basic, i, r)) {
				r, pick = i, v
			}
		}
		if r < 0 {
			panic("unexpected primal ray")
		}
		d.pivot(r, s)
	}
}
func (d *dict) dual() bool {
	for left := 10000; left >= 0; left-- {
		r, s := -1, -1
		for i := range d.basic {
			if d.row(i)[d.w+1] < -eps && first(d.basic, i, r) {
				r = i
			}
		}
		if r < 0 {
			return true
		}
		best, dust := 0.0, 1.0
		for j, id := range d.free {
			if id >= 0 {
				dust = math.Max(dust, math.Abs(d.row(r)[j]))
			}
		}
		dust *= eps
		for j, id := range d.free {
			if id >= 0 && d.row(r)[j] < -dust {
				q := math.Max(0, d.row(d.h)[j]) / -d.row(r)[j]
				if s < 0 || q < best || (q == best && first(d.free, j, s)) {
					s, best = j, q
				}
			}
		}
		if s < 0 || left == 0 {
			return false
		}
		d.pivot(r, s)
	}
	return false
}
func (d *dict) append(f face) *dict {
	h, w := d.h, d.w
	for _, id := range d.basic {
		if id == -1 {
			return nil
		}
	}
	e := newDict(h+1, w)
	copy(e.d, d.d[:h*(w+2)])
	copy(e.row(h+1), d.row(h))
	copy(e.basic, d.basic)
	copy(e.free, d.free)
	e.basic[h] = w + h
	r := e.row(h)
	r[w+1] = f.sign * f.cap
	for j, id := range e.free {
		if id == f.j {
			r[j] = f.sign
		}
	}
	for i, id := range d.basic {
		if id == f.j {
			p := d.row(i)
			for j := range r {
				if j == w+1 || d.free[j] >= 0 {
					r[j] -= f.sign * p[j]
				}
			}
		}
	}
	if e.dual() {
		return e
	}
	return nil
}
func cold(m *model, tail *path) *dict {
	w, h := m.w, m.h
	for p := tail; p != nil; p = p.parent {
		h++
	}
	d := newDict(h, w)
	for i := 0; i < m.h; i++ {
		q := d.row(i)
		copy(q, m.a[i*w:(i+1)*w])
		q[w+1] = m.b[i]
	}
	for p, i := tail, h-1; p != nil; p, i = p.parent, i-1 {
		f := p.f
		q := d.row(i)
		q[f.j] = f.sign
		q[w+1] = f.sign * f.cap
	}
	copy(d.row(h), m.c)
	d.row(h + 1)[w] = 1
	r := 0
	for i := 0; i < h; i++ {
		d.basic[i] = w + i
		d.row(i)[w] = -1
		if d.row(i)[w+1] < d.row(r)[w+1] {
			r = i
		}
	}
	for j := 0; j < w; j++ {
		d.free[j] = j
	}
	d.free[w] = -1
	if d.row(r)[w+1] < 0 {
		d.pivot(r, w)
		d.primal(h+1, 9999)
		if d.row(h + 1)[w+1] < -eps {
			return nil
		}
		for i, id := range d.basic {
			if id == -1 {
				s, z := -1, eps
				p := d.row(i)
				for j, id := range d.free {
					if id >= 0 && math.Abs(p[j]) > z {
						s, z = j, math.Abs(p[j])
					}
				}
				if s >= 0 {
					p[w+1] = 0
					d.pivot(i, s)
				}
			}
		}
	}
	d.primal(h, 10000)
	return d
}

type queue []job

func (q queue) Len() int { return len(q) }
func (q queue) Less(i, j int) bool {
	a, b := q[i], q[j]
	return a.lb < b.lb || (a.lb == b.lb && a.ticket < b.ticket)
}
func (q queue) Swap(i, j int) { q[i], q[j] = q[j], q[i] }
func (q *queue) Push(x any)   { *q = append(*q, x.(job)) }
func (q *queue) Pop() any {
	p := *q
	n := len(p) - 1
	v := p[n]
	p[n] = job{}
	*q = p[:n]
	return v
}

func dot(a, x []float64) float64 {
	v := 0.0
	for j, k := range x {
		v += a[j] * k
	}
	return v
}
func closed(lb, best float64) bool {
	return !math.IsInf(best, 1) && best-lb <= 1e-9*math.Max(1, math.Abs(best))
}
func solve(m *model) (int64, int) {
	q := queue{{lb: math.Inf(-1)}}
	best, nodes, ticket := math.Inf(1), 0, 1
	for q.Len() > 0 {
		j := heap.Pop(&q).(job)
		if closed(j.lb, best) {
			continue
		}
		nodes++
		if nodes > 4096 {
			panic("node budget")
		}
		var d *dict
		if j.basis != nil {
			d = j.basis.append(j.path.f)
		}
		if d == nil {
			d = cold(m, j.path)
		}
		if d == nil {
			continue
		}
		x := make([]float64, m.w)
		for i, k := range d.basic {
			if k >= 0 && k < m.w {
				x[k] = math.Max(0, d.row(i)[m.w+1])
			}
		}
		z := append([]float64(nil), x...)
		k, frac := -1, 0.0
		for i := 0; i < m.k; i++ {
			z[i] = math.Floor(x[i] + 0.5)
			gap := math.Min(x[i]-math.Floor(x[i]), math.Ceil(x[i])-x[i])
			if gap > frac {
				k, frac = i, gap
			}
		}
		ok := true
		for i := 0; i < m.h && ok; i++ {
			ok = dot(m.a[i*m.w:], z) <= m.b[i]+1e-7
		}
		if ok {
			best = math.Min(best, dot(m.c, z))
		}
		lb := math.Max(j.lb, dot(m.c, x))
		if closed(lb, best) {
			continue
		}
		if k < 0 {
			panic("invalid integral candidate")
		}
		f := math.Floor(x[k])
		a, b := face{k, 1, f}, face{k, -1, f + 1}
		if x[k]-f > 0.5 {
			a, b = b, a
		}
		heap.Push(&q, job{lb, ticket, d, &path{a, j.path}})
		heap.Push(&q, job{lb, ticket + 1, d, &path{b, j.path}})
		ticket += 2
	}
	if math.IsInf(best, 1) || math.Abs(best-math.Round(best)) > 1e-9 {
		panic("nonintegral or absent objective")
	}
	return int64(math.Round(best)), nodes
}
func load(path string) model {
	f, err := os.Open(path)
	if err != nil {
		panic(err)
	}
	defer f.Close()
	r := bufio.NewReader(f)
	var h, w, k int
	if _, err = fmt.Fscanf(r, "(%d %d %d\n", &h, &w, &k); err != nil {
		panic(err)
	}
	a, b, c := make([]float64, (h+w)*w), make([]float64, h+w), make([]float64, w)
	for _, xs := range [][]float64{c, b[:h], a[:h*w]} {
		for j := range xs {
			if _, err := fmt.Fscan(r, &xs[j]); err != nil {
				panic(err)
			}
		}
	}
	for j := 0; j < w; j++ {
		a[(h+j)*w+j], b[h+j] = 1, 1
	}
	return model{h + w, w, k, a, b, c}
}
func main() {
	m := load(os.Args[1])
	reps, err := strconv.Atoi(os.Args[2])
	if err != nil || reps < 1 {
		panic("repetition count")
	}
	var want int64
	var expected int
	for i := 0; i < 12; i++ {
		want, expected = solve(&m)
	}
	start := time.Now()
	var v int64
	var n int
	for i := 0; i < reps; i++ {
		v, n = solve(&m)
		if v != want || n != expected {
			panic("unstable solve")
		}
	}
	fmt.Printf("%.6f %d:%d\n", float64(time.Since(start).Nanoseconds())/float64(reps)/1e6, v, n)
}
