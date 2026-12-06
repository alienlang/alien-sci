// Independent Go baselines using the same deterministic integer fixtures as Alien.
package main

import (
	"bytes"
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
	"time"
)

type item struct {
	key float64
	id  int
}
type queue []item

func before(a, b item) bool { return a.key < b.key || (a.key == b.key && a.id < b.id) }
func (q *queue) push(x item) {
	i := len(*q)
	*q = append(*q, x)
	for i > 0 && before(x, (*q)[(i-1)/2]) {
		(*q)[i] = (*q)[(i-1)/2]
		i = (i - 1) / 2
	}
	(*q)[i] = x
}
func (q *queue) pop() item {
	h := *q
	end := len(h) - 1
	out, x := h[0], h[end]
	i := 0
	for 2*i+1 < end {
		j := 2*i + 1
		if j+1 < end && before(h[j+1], h[j]) {
			j++
		}
		if !before(h[j], x) {
			break
		}
		h[i], i = h[j], j
	}
	h[i] = x
	*q = h[:end]
	return out
}

type inputEdge struct{ from, to, cap, cost int }
type arc struct{ to, next, cap, cost int }
type graph struct {
	head []int
	arcs []arc
}

func residual(n int, edges []inputEdge) graph {
	g := graph{make([]int, n), make([]arc, 2*len(edges))}
	for i := range g.head {
		g.head[i] = -1
	}
	for i := len(edges) - 1; i >= 0; i-- {
		e := edges[i]
		g.arcs[2*i+1] = arc{e.from, g.head[e.to], 0, -e.cost}
		g.head[e.to] = 2*i + 1
		g.arcs[2*i] = arc{e.to, g.head[e.from], e.cap, e.cost}
		g.head[e.from] = 2 * i
	}
	return g
}
func dinic(n int, input []inputEdge) int {
	g := residual(n, input)
	level, next, bfs := make([]int, n), make([]int, n), make([]int, n)
	sink, value := n-1, 0
	var send func(int, int) int
	send = func(u, limit int) int {
		if u == sink {
			return limit
		}
		for i := next[u]; i >= 0; i = g.arcs[i].next {
			next[u] = i
			e := g.arcs[i]
			if e.cap != 0 && level[e.to] == level[u]+1 {
				if delta := send(e.to, min(limit, e.cap)); delta > 0 {
					g.arcs[i].cap -= delta
					g.arcs[i^1].cap += delta
					return delta
				}
			}
		}
		next[u] = -1
		return 0
	}
	for {
		for i := range level {
			level[i] = -1
		}
		level[0], bfs[0] = 0, 0
		for i, stop := 0, 1; i < stop; i++ {
			u := bfs[i]
			for j := g.head[u]; j >= 0; j = g.arcs[j].next {
				e := g.arcs[j]
				if e.cap != 0 && level[e.to] < 0 {
					level[e.to], bfs[stop] = level[u]+1, e.to
					stop++
				}
			}
		}
		if level[sink] < 0 {
			return value
		}
		copy(next, g.head)
		for delta := send(0, 1<<29); delta > 0; delta = send(0, 1<<29) {
			value += delta
		}
	}
}
func minCost(n int, input []inputEdge) (int, int) {
	g := residual(n, input)
	p, d, parent := make([]int, n), make([]int, n), make([]int, n)
	for k := 0; ; k++ {
		changed := false
		for _, e := range input {
			if cand := p[e.from] + e.cost; e.cap > 0 && cand < p[e.to] {
				p[e.to], changed = cand, true
			}
		}
		if !changed {
			break
		}
		if k >= n-1 {
			panic("negative cycle")
		}
	}
	q := make(queue, 0, len(input))
	inf, sink, amount, total := 1<<29, n-1, 0, 0
	for {
		q = q[:0]
		for i := range d {
			d[i] = inf
		}
		d[0] = 0
		q.push(item{0, 0})
		for len(q) > 0 {
			x := q.pop()
			u := x.id
			if int(x.key) != d[u] {
				continue
			}
			if u == sink {
				break
			}
			key := d[u] + p[u]
			for i := g.head[u]; i >= 0; i = g.arcs[i].next {
				e := g.arcs[i]
				if val := key + e.cost - p[e.to]; e.cap > 0 && val < d[e.to] {
					d[e.to], parent[e.to] = val, i
					q.push(item{float64(val), e.to})
				}
			}
		}
		if d[sink] == inf {
			return amount, total
		}
		for i := range p {
			p[i] += min(d[i], d[sink])
		}
		delta := inf
		for v := sink; v != 0; v = g.arcs[parent[v]^1].to {
			delta = min(delta, g.arcs[parent[v]].cap)
		}
		for v := sink; v != 0; v = g.arcs[parent[v]^1].to {
			a := parent[v]
			g.arcs[a].cap -= delta
			g.arcs[a^1].cap += delta
			total += delta * g.arcs[a].cost
		}
		amount += delta
	}
}

func hungarian(n int, cost []int) int {
	size := n + 1
	u, v, p := make([]int, size), make([]int, size), make([]int, size)
	way, slack, used := make([]int, size), make([]int, size), make([]int, size)
	for i := 1; i <= n; i++ {
		p[0] = i
		j := 0
		for {
			used[j] = i
			r, delta, k := p[j], 1<<30, 0
			off := (r-1)*n - 1
			for c := 1; c <= n; c++ {
				if used[c] != i {
					x := cost[off+c] - u[r] - v[c]
					if j == 0 || x < slack[c] {
						slack[c], way[c] = x, j
					}
					if slack[c] < delta {
						delta, k = slack[c], c
					}
				}
			}
			for c := 0; c <= n; c++ {
				if used[c] == i {
					u[p[c]] += delta
					v[c] -= delta
				} else {
					slack[c] -= delta
				}
			}
			j = k
			if p[j] == 0 {
				break
			}
		}
		for j != 0 {
			p[j], j = p[way[j]], way[j]
		}
	}
	value := 0
	for j := 1; j <= n; j++ {
		value += cost[(p[j]-1)*n+j-1]
	}
	return value
}

const eps = 1e-9

type model struct {
	a    [][]int
	b, c []int
}
type tableau struct {
	m, n       int
	basic, non []int
	d          [][]float64
}

func (t tableau) pivot(r, s int) {
	pr := t.d[r]
	inv := 1 / pr[s]
	for i, row := range t.d {
		if i != r && row[s] != 0 {
			factor := row[s] * inv
			for j := range row {
				if j != s {
					row[j] -= pr[j] * factor
				}
			}
			row[s] = -factor
		}
	}
	for j := range pr {
		if j != s {
			pr[j] *= inv
		}
	}
	pr[s] = inv
	t.basic[r], t.non[s] = t.non[s], t.basic[r]
}
func (t tableau) simplex(phase int) bool {
	obj := t.d[t.m]
	if phase == 1 {
		obj = t.d[t.m+1]
	}
	for step := 0; step < 10000; step++ {
		s, r, ratio := -1, -1, math.Inf(1)
		for j := 0; j <= t.n; j++ {
			if (phase == 1 || t.non[j] >= 0) && obj[j] < -eps && (s < 0 || t.non[j] < t.non[s]) {
				s = j
			}
		}
		if s < 0 {
			return true
		}
		for i := 0; i < t.m; i++ {
			if row := t.d[i]; row[s] > eps {
				q := row[t.n+1] / row[s]
				if r < 0 || q < ratio-eps || (math.Abs(q-ratio) <= eps && t.basic[i] < t.basic[r]) {
					r, ratio = i, q
				}
			}
		}
		if r < 0 {
			return false
		}
		t.pivot(r, s)
	}
	panic("pivot budget")
}
func relax(prog model, zeros, ones int) ([]float64, float64, bool) {
	n, orig := len(prog.c), len(prog.b)
	m, rhs := orig+n, n+1
	t := tableau{m, n, make([]int, m), make([]int, n+1), make([][]float64, m+2)}
	store := make([]float64, (m+2)*(n+2))
	for i := range t.d {
		t.d[i] = store[i*(n+2) : (i+1)*(n+2)]
	}
	x := make([]float64, n)
	for j := range x {
		x[j], t.non[j], t.d[m][j] = float64((ones>>j)&1), j, float64(prog.c[j])
	}
	t.non[n], t.d[m+1][n] = -1, 1
	r := 0
	for i := 0; i < m; i++ {
		row := t.d[i]
		row[n], t.basic[i] = -1, n+i
		if i < orig {
			row[rhs] = float64(prog.b[i])
			for j, a := range prog.a[i] {
				row[j] = float64(a)
				row[rhs] -= row[j] * x[j]
			}
		} else {
			j := i - orig
			row[j], row[rhs] = 1, float64(1-(((ones|zeros)>>j)&1))
		}
		if row[rhs] < t.d[r][rhs] {
			r = i
		}
	}
	if t.d[r][rhs] < -eps {
		t.pivot(r, n)
		if !t.simplex(1) || t.d[m+1][rhs] < -eps {
			return nil, 0, false
		}
		for i, k := range t.basic {
			if k < 0 {
				for j := 0; j <= n; j++ {
					if math.Abs(t.d[i][j]) > eps {
						t.pivot(i, j)
						break
					}
				}
			}
		}
	}
	if !t.simplex(2) {
		panic("unbounded binary relaxation")
	}
	for i, k := range t.basic {
		if k >= 0 && k < n {
			x[k] += t.d[i][rhs]
		}
	}
	value := 0.0
	for j, a := range prog.c {
		value += float64(a) * x[j]
	}
	return x, value, true
}

func branchAndBound(prog model) int {
	type task struct{ zeros, ones int }
	q, tasks, best := queue{{math.Inf(-1), 0}}, []task{{0, 0}}, 1<<30
	for len(q) > 0 {
		job := q.pop()
		if job.key > float64(best)+eps {
			break
		}
		b := tasks[job.id]
		x, bound, ok := relax(prog, b.zeros, b.ones)
		if !ok || bound > float64(best)+eps {
			continue
		}
		j, frac := -1, eps
		for k, v := range x {
			if gap := math.Abs(v - math.Round(v)); gap > frac {
				j, frac = k, gap
			}
		}
		if j < 0 {
			best = min(best, int(math.Round(bound)))
		} else {
			q.push(item{bound, len(tasks)})
			tasks = append(tasks, task{b.zeros | (1 << j), b.ones})
			q.push(item{bound, len(tasks)})
			tasks = append(tasks, task{b.zeros, b.ones | (1 << j)})
		}
	}
	if best == 1<<30 {
		panic("missing binary optimum")
	}
	return best
}

func main() {
	kind, path := os.Args[1], os.Args[2]
	raw, err := os.ReadFile(path)
	if err != nil {
		panic(err)
	}
	fields := bytes.Fields(raw)
	x := make([]int, len(fields))
	for i, b := range fields {
		x[i], err = strconv.Atoi(string(b))
		if err != nil {
			panic(err)
		}
	}
	var start time.Time
	var value []int
	switch kind {
	case "assignment":
		start = time.Now()
		value = []int{hungarian(x[0], x[1:])}
	case "milp":
		models, k := make([]model, x[0]), 1
		for i := range models {
			n, m := x[k], x[k+1]
			k += 2
			a := make([][]int, m)
			for j := range a {
				a[j], k = x[k:k+n], k+n
			}
			models[i], k = model{a, x[k : k+m], x[k+m : k+m+n]}, k+m+n
		}
		value = make([]int, len(models))
		start = time.Now()
		for i, prog := range models {
			value[i] = branchAndBound(prog)
		}
	case "max-flow", "min-cost":
		n, m := x[0], x[1]
		edges := make([]inputEdge, m)
		for i := range edges {
			k := 2 + 4*i
			edges[i] = inputEdge{x[k], x[k+1], x[k+2], x[k+3]}
		}
		start = time.Now()
		if kind == "max-flow" {
			value = []int{dinic(n, edges)}
		} else {
			a, b := minCost(n, edges)
			value = []int{a, b}
		}
	default:
		panic("unknown workload")
	}
	elapsed := time.Since(start).Nanoseconds()
	sig := make([]string, len(value))
	for i, v := range value {
		sig[i] = strconv.Itoa(v)
	}
	fmt.Println(elapsed, strings.Join(sig, ","))
}
