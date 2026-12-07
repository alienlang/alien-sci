// Native Go port of the bounded dyadic benchmark, without cgo.
package main

import (
	"fmt"
	"sort"
	"time"
)

type point [3]float64
type cell [4]int

type mesh struct {
	cells []cell
	adj   []int32
}

func step(s uint32) uint32 { return 1664525*s + 1013904223 }
func abs(x int) int {
	if x < 0 {
		return -x
	}
	return x
}
func cloud(n int, s uint32, mix, query bool) []point {
	p := make([]point, 0, n)
	lane := func() int { s = step(s); return int(s>>23) - 256 }
	for len(p) < n {
		x, y, z := lane(), lane(), lane()
		box := abs(x) <= 212 && abs(y) <= 130 && abs(z) <= 100
		if mix && ((len(p)%4 == 0 && !box) || (len(p)%4 != 0 && 4*x*x+9*y*y+16*z*z > 200000)) {
			continue
		}
		a, b, c := float64(x), float64(y), float64(z)
		if query {
			a, b, c = a*.625+.03125, b*.625+.03125, c*.625+.03125
		}
		p = append(p, point{a, b, c})
	}
	return p
}
func sub(a, b point) point { return point{a[0] - b[0], a[1] - b[1], a[2] - b[2]} }
func cross(a, b point) point {
	return point{a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}
}
func dot(a, b point) float64    { return (a[0]*b[0] + a[1]*b[1]) + a[2]*b[2] }
func det(a, b, c point) float64 { return dot(a, cross(b, c)) }
func orient(p []point, a, b, c int, q point) float64 {
	return det(sub(p[b], p[a]), sub(p[c], p[a]), sub(q, p[a]))
}
func sign(x float64) int {
	if x > 0 {
		return 1
	}
	if x < 0 {
		return -1
	}
	return 0
}
func seed(p []point) cell {
	b, c, d := 1, 1, 1
	for p[b] == p[0] {
		b++
	}
	for cross(sub(p[b], p[0]), sub(p[c], p[0])) == (point{}) {
		c++
	}
	for orient(p, 0, b, c, p[d]) == 0 {
		d++
	}
	if orient(p, 0, b, c, p[d]) > 0 {
		return cell{0, b, c, d}
	}
	return cell{0, c, b, d}
}
func side(t cell, i int) cell {
	a, b, c, d := t[0], t[1], t[2], t[3]
	switch i {
	case 0:
		return cell{b, c, d, -1}
	case 1:
		return cell{a, d, c, -1}
	case 2:
		return cell{a, b, d, -1}
	default:
		return cell{a, c, b, -1}
	}
}
func edge(a, b int) int64 { return int64(a)*524288 + int64(b) }
func face(t cell) int64 {
	a, b, c := t[0], t[1], t[2]
	if a > b {
		a, b = b, a
	}
	if b > c {
		b, c = c, b
	}
	if a > b {
		a, b = b, a
	}
	return int64(a)*274877906944 + edge(b, c)
}
func reverse(v []cell) {
	for i, j := 0, len(v)-1; i < j; i, j = i+1, j-1 {
		v[i], v[j] = v[j], v[i]
	}
}
func rimOrder(r map[int64]cell) []int64 {
	keys := make([]int64, 0, len(r))
	for k := range r {
		keys = append(keys, k)
	}
	sort.Slice(keys, func(i, j int) bool { return keys[i] > keys[j] })
	return keys
}
func in(t cell, q int) bool { return t[0] == q || t[1] == q || t[2] == q || t[3] == q }
func assign(p []point, fs []cell, link []int, xs, pivot int) {
	for j := range fs {
		f := &fs[j]
		rest := -1
		for xs >= 0 {
			i := xs
			xs = link[i]
			if i == pivot {
				continue
			}
			if orient(p, f[0], f[1], f[2], p[i]) > 0 {
				link[i] = f[3]
				f[3] = i
			} else {
				link[i] = rest
				rest = i
			}
		}
		xs = rest
		if xs < 0 {
			break
		}
	}
	reverse(fs)
}
func hull(p []point) mesh {
	s := seed(p)
	fs := []cell{side(s, 3), side(s, 2), side(s, 1), side(s, 0)}
	link := make([]int, len(p))
	xs := -1
	for i := range p {
		if !in(s, i) {
			link[i] = xs
			xs = i
		}
	}
	assign(p, fs, link, xs, -1)
	for {
		pivot := -1
		for _, f := range fs {
			if f[3] >= 0 {
				pivot = f[3]
				break
			}
		}
		if pivot < 0 {
			return mesh{fs, nil}
		}
		keep := make([]cell, 0, len(fs))
		r := make(map[int64]cell)
		orphans := -1
		addEdge := func(a, b int) {
			k := edge(b, a)
			if _, ok := r[k]; ok {
				delete(r, k)
			} else {
				r[edge(a, b)] = cell{a, b, pivot, -1}
			}
		}
		for _, f := range fs {
			a, b, c := f[0], f[1], f[2]
			if orient(p, a, b, c, p[pivot]) <= 0 {
				keep = append(keep, f)
				continue
			}
			addEdge(a, b)
			addEdge(b, c)
			addEdge(c, a)
			for j := f[3]; j >= 0; {
				next := link[j]
				link[j] = orphans
				orphans = j
				j = next
			}
		}
		fs = fs[:0]
		for _, k := range rimOrder(r) {
			fs = append(fs, r[k])
		}
		reverse(keep)
		fs = append(fs, keep...)
		assign(p, fs, link, orphans, pivot)
	}
}
func priority(ids, sgn []int) int {
	best, s := int(^uint(0)>>1), 0
	for i, v := range sgn {
		if v != 0 && ids[i] < best {
			best, s = ids[i], v
		}
	}
	return s
}
func disk(p []point, t cell, q int) int {
	i, j, k := t[0], t[1], t[2]
	a, b, c := sub(p[i], p[q]), sub(p[j], p[q]), sub(p[k], p[q])
	normal := cross(sub(b, a), sub(c, a))
	axis := 2
	if normal[0] != 0 {
		axis = 0
	} else if normal[1] != 0 {
		axis = 1
	}
	ab, bc, ca := cross(a, b)[axis], cross(b, c)[axis], cross(c, a)[axis]
	w := sign(ab + bc + ca)
	v := sign(dot(a, a)*bc + dot(b, b)*ca + dot(c, c)*ab)
	if v == 0 {
		v = priority([]int{i, j, k, q}, []int{sign(bc), sign(ca), sign(ab), -w})
	}
	return w * v
}

// The fixture bounds guarantee every degree-five partial sum is an exact integer in binary64.
func conflict(p []point, t cell, q int) bool {
	i, j, k, l := t[0], t[1], t[2], t[3]
	o := p[q]
	if l < 0 {
		s := orient(p, i, j, k, o)
		return s > 0 || (s == 0 && disk(p, t, q) > 0)
	}
	a, b, c, d := sub(p[i], o), sub(p[j], o), sub(p[k], o), sub(p[l], o)
	v := (dot(a, a)*det(b, c, d) - dot(b, b)*det(a, c, d)) + (dot(c, c)*det(a, b, d) - dot(d, d)*det(a, b, c))
	if v != 0 {
		return v > 0
	}
	return priority([]int{i, j, k, l, q}, []int{-sign(orient(p, j, k, l, o)), sign(orient(p, i, k, l, o)),
		-sign(orient(p, i, j, l, o)), sign(orient(p, i, j, k, o)), -sign(orient(p, i, j, k, p[l]))}) > 0
}
func join(p []point, f cell, q int) cell {
	a, b, c := f[0], f[1], f[2]
	if a < 0 {
		return cell{c, q, b, -1}
	}
	if b < 0 {
		return cell{q, c, a, -1}
	}
	if c < 0 {
		return cell{q, a, b, -1}
	}
	if orient(p, a, c, b, p[q]) <= 0 {
		panic("nonpositive cavity cone")
	}
	return cell{a, c, b, q}
}
func delaunay(p []point) mesh {
	s := seed(p)
	ts := []cell{s, side(s, 0), side(s, 1), side(s, 2), side(s, 3)}
	ids := make([]int, 0, len(p))
	seen := make(map[point]bool)
	state := uint32(73244475)
	for i, q := range p {
		if !seen[q] {
			seen[q] = true
			ids = append(ids, i)
		}
	}
	for i := len(ids) - 1; i > 0; i-- {
		state = step(state)
		j := int(state % uint32(i+1))
		ids[i], ids[j] = ids[j], ids[i]
	}
	keep := make([]cell, 0, len(p)*8)
	for _, q := range ids {
		if in(s, q) {
			continue
		}
		r := make(map[int64]cell)
		keep = keep[:0]
		for _, t := range ts {
			if !conflict(p, t, q) {
				keep = append(keep, t)
				continue
			}
			for j := 0; j < 4; j++ {
				f := side(t, j)
				k := face(f)
				if _, ok := r[k]; ok {
					delete(r, k)
				} else {
					r[k] = f
				}
			}
		}
		if len(r) == 0 {
			panic("empty cavity")
		}
		ts = ts[:0]
		for _, k := range rimOrder(r) {
			ts = append(ts, join(p, r[k], q))
		}
		reverse(keep)
		ts = append(ts, keep...)
	}
	reverse(ts)
	n := 0
	for _, t := range ts {
		if t[3] >= 0 {
			ts[n] = t
			n++
		}
	}
	ts = ts[:n]
	a := make([]int32, n*4)
	r := make(map[int64]int, len(a))
	for j := range a {
		a[j] = -1
		k := face(side(ts[j/4], j%4))
		if i, ok := r[k]; ok {
			a[i] = int32(j / 4)
			a[j] = int32(i / 4)
		} else {
			r[k] = j
		}
	}
	return mesh{ts, a}
}
func exit(p []point, t cell, q point) int {
	for j := 0; j < 4; j++ {
		f := side(t, j)
		if orient(p, f[0], f[1], f[2], q) > 0 {
			return j
		}
	}
	return -1
}
func locate(p []point, m mesh, q point, i int) int {
	prev := -2
	for j := 0; j < 128 && j < len(m.cells); j++ {
		f := exit(p, m.cells[i], q)
		if f < 0 {
			return i
		}
		next := int(m.adj[i*4+f])
		if next < 0 || next == i || next == prev {
			break
		}
		prev, i = i, next
	}
	for j, t := range m.cells {
		if exit(p, t, q) < 0 {
			return j
		}
	}
	panic("point outside mesh")
}
func add(h uint32, v int) uint32 { return (h ^ uint32(v)) * 16777619 }
func walk(p []point, m mesh, qs []point) uint32 {
	i, h := 0, uint32(2166136261)
	for _, q := range qs {
		i = locate(p, m, q, i)
		t := m.cells[i]
		h = add(h, i)
		a, b, c, d := sub(p[t[0]], q), sub(p[t[1]], q), sub(p[t[2]], q), sub(p[t[3]], q)
		u, v, w, x := det(b, c, d), -det(a, c, d), det(a, b, d), -det(a, b, c)
		den := (u + v) + (w + x)
		for _, y := range []float64{u, v, w, x} {
			h = add(h, int(.5+1e6*(y/den)))
		}
	}
	return h
}
func meshHash(m mesh) uint32 {
	h, n := uint32(2166136261), 3
	if m.adj != nil {
		n = 4
	}
	for _, t := range m.cells {
		for j := 0; j < n; j++ {
			h = add(h, t[j])
		}
	}
	for _, a := range m.adj {
		h = add(h, int(a))
	}
	return h
}
func main() {
	a, b, q := cloud(20000, 1703019, true, false), cloud(2000, 12345, false, false), cloud(20000, 722228, false, true)
	t := time.Now()
	h := hull(a)
	u := time.Now()
	m := delaunay(b)
	v := time.Now()
	qh := walk(b, m, q)
	w := time.Now()
	fmt.Printf("%d %d %d %d:%d %d:%d %d\n", u.Sub(t).Nanoseconds(), v.Sub(u).Nanoseconds(), w.Sub(v).Nanoseconds(), len(h.cells), meshHash(h), len(m.cells), meshHash(m), qh)
}
