// Exact orthogonal specialization of the interval, slab and caliper sweeps.
package main

import (
	"fmt"
	"sort"
	"time"
)

type point [2]int64
type ring []point
type poly []ring
type piece struct{ a, b point }
type edge struct {
	a, b  point
	dir   int64
	group int
}

func less(a, b point) bool     { return a[0] < b[0] || a[0] == b[0] && a[1] < b[1] }
func add(a, b point) point     { return point{a[0] + b[0], a[1] + b[1]} }
func sub(a, b point) point     { return point{a[0] - b[0], a[1] - b[1]} }
func det(a, b point) int64     { return a[0]*b[1] - a[1]*b[0] }
func dot(a, b point) int64     { return a[0]*b[0] + a[1]*b[1] }
func turn(a, b, c point) int64 { return det(sub(b, a), sub(c, b)) }
func heading(a, b point) int {
	if b[0] > a[0] {
		return 0
	}
	if b[0] < a[0] {
		return 2
	}
	if b[1] < a[1] {
		return 1
	}
	return 3
}
func gear(n, seed, dx, dy int64) ring {
	out := make(ring, 0, 16*n)
	for k := int64(0); k < 4; k++ {
		emit := func(x, y int64) {
			out = append(out, add([4]point{{x, y}, {-y, x}, {-x, -y}, {y, -x}}[k], point{dx, dy}))
		}
		emit(-80, -80)
		count := n
		if k == 3 {
			count--
		}
		for i := int64(0); i < count; i++ {
			x := -68 + 18*i
			z := x + 7 + (seed+k+i)%5
			y := -83 - (seed+k*3+i*5)%13
			emit(x, -80)
			emit(x, y)
			emit(z, y)
			emit(z, -80)
		}
	}
	return out
}
func hole(x, y, n int64) ring { return ring{{x, y}, {x, y + n}, {x + n, y + n}, {x + n, y}} }
func edges(p poly, g int, out []edge) []edge {
	for _, r := range p {
		for i, a := range r {
			b := r[(i+1)%len(r)]
			if less(a, b) {
				out = append(out, edge{a, b, 1, g})
			} else if a != b {
				out = append(out, edge{b, a, -1, g})
			}
		}
	}
	return out
}
func interior(a, b, c point, x *ring) {
	if less(a, c) && less(c, b) {
		*x = append(*x, c)
	}
}
func split(e, f edge, xs, ys *ring) {
	a, b, c, d := e.a, e.b, f.a, f.b
	k, h := 0, 0
	if a[0] == b[0] {
		k = 1
	}
	if c[0] == d[0] {
		h = 1
	}
	if k == h {
		if a[1-k] == c[1-k] {
			interior(a, b, c, xs)
			interior(a, b, d, xs)
			interior(c, d, a, ys)
			interior(c, d, b, ys)
		}
	} else {
		z := point{c[0], a[1]}
		if k == 1 {
			z = point{a[0], c[1]}
		}
		if !less(z, a) && !less(b, z) && !less(z, c) && !less(d, z) {
			interior(a, b, z, xs)
			interior(c, d, z, ys)
		}
	}
}
func isFilled(op int, a, b int64) bool {
	switch op {
	case 0:
		return a != 0 || b != 0
	case 1:
		return a != 0 && b != 0
	default:
		return a != 0 && b == 0
	}
}
func boundary(ps []piece, es []edge, op int) []piece {
	sort.Slice(ps, func(i, j int) bool { p, q := ps[i], ps[j]; return less(p.a, q.a) || p.a == q.a && less(p.b, q.b) })
	out := make([]piece, 0, len(ps))
	for i, p := range ps {
		if i > 0 && p == ps[i-1] {
			continue
		}
		k := 0
		if p.a[0] == p.b[0] {
			k = 1
		}
		u, v := p.a[k]+p.b[k], p.a[1-k]+p.b[1-k]
		w, j := [2]int64{}, [2]int64{}
		for _, e := range es {
			if 2*e.a[k] <= u && u < 2*e.b[k] {
				t := 2 * e.a[1-k]
				if t == v {
					j[e.group] += e.dir
				} else if (t < v) != (k == 1) {
					w[e.group] += e.dir
				}
			}
		}
		r, l := isFilled(op, w[0], w[1]), isFilled(op, w[0]+j[0], w[1]+j[1])
		if l != r {
			if l {
				out = append(out, p)
			} else {
				out = append(out, piece{p.b, p.a})
			}
		}
	}
	return out
}
func link(bs []piece) poly {
	g := make(map[point][]int, len(bs))
	seen := make([]bool, len(bs))
	var out poly
	for i, p := range bs {
		g[p.a] = append(g[p.a], i)
	}
	for i := range bs {
		if seen[i] {
			continue
		}
		j := i
		var cycle ring
		for !seen[j] {
			seen[j] = true
			p := bs[j]
			cycle = append(cycle, p.a)
			back := heading(p.b, p.a)
			best := 4
			for _, k := range g[p.b] {
				d := (heading(p.b, bs[k].b) - back + 4) % 4
				if d < best {
					best = d
					j = k
				}
			}
			if best == 4 {
				panic("open ring")
			}
		}
		if j != i {
			panic("invalid ring linking")
		}
		r := make(ring, 0, len(cycle))
		n := len(cycle)
		for k, p := range cycle {
			if turn(cycle[(k+n-1)%n], p, cycle[(k+1)%n]) != 0 {
				r = append(r, p)
			}
		}
		out = append(out, r)
	}
	return out
}
func overlay(p, q poly, op int) poly {
	es := edges(q, 1, edges(p, 0, nil))
	sort.Slice(es, func(i, j int) bool { p, q := es[i], es[j]; return less(p.a, q.a) || p.a == q.a && less(p.b, q.b) })
	cuts := make([]ring, len(es))
	active := make([]int, 0, len(es))
	for i, e := range es {
		cuts[i] = ring{e.a, e.b}
		live := active[:0]
		for _, j := range active {
			if es[j].b[0] >= e.a[0] {
				split(e, es[j], &cuts[i], &cuts[j])
				live = append(live, j)
			}
		}
		active = append(live, i)
	}
	var ps []piece
	for _, r := range cuts {
		sort.Slice(r, func(i, j int) bool { return less(r[i], r[j]) })
		for i := 1; i < len(r); i++ {
			if r[i-1] != r[i] {
				ps = append(ps, piece{r[i-1], r[i]})
			}
		}
	}
	return link(boundary(ps, es, op))
}
func area2(p poly) int64 {
	var a int64
	for _, r := range p {
		for i, p := range r {
			a += det(p, r[(i+1)%len(r)])
		}
	}
	return a
}
func tri(p poly) poly {
	es := edges(overlay(p, nil, 0), 0, nil)
	xs := make([]int64, 0, 2*len(es))
	ys := make([]int64, 0, len(es))
	var out poly
	for _, e := range es {
		xs = append(xs, e.a[0], e.b[0])
	}
	sort.Slice(xs, func(i, j int) bool { return xs[i] < xs[j] })
	for i := 1; i < len(xs); i++ {
		a, b := xs[i-1], xs[i]
		if a == b {
			continue
		}
		ys = ys[:0]
		for _, e := range es {
			if 2*e.a[0] < a+b && a+b < 2*e.b[0] {
				ys = append(ys, e.a[1])
			}
		}
		sort.Slice(ys, func(i, j int) bool { return ys[i] < ys[j] })
		for j := 0; j < len(ys); j += 2 {
			c, d := ys[j], ys[j+1]
			out = append(out, ring{{a, c}, {b, c}, {b, d}}, ring{{a, c}, {b, d}, {a, d}})
		}
	}
	return out
}
func buffer(p poly, d int64) poly {
	p = overlay(p, nil, 0)
	var patches poly
	for _, r := range p {
		shifts := make(ring, len(r))
		normals := [4]point{{0, -d}, {-d, 0}, {0, d}, {d, 0}}
		for i, a := range r {
			shifts[i] = normals[heading(a, r[(i+1)%len(r)])]
		}
		for i, a := range r {
			j := (i + 1) % len(r)
			b, u, v := r[j], shifts[i], shifts[j]
			x, y := add(a, u), add(b, u)
			if d > 0 {
				patches = append(patches, ring{a, x, y, b})
			} else {
				patches = append(patches, ring{a, b, y, x})
			}
			if d*det(u, v) > 0 {
				z, w := add(y, v), add(b, v)
				if d > 0 {
					patches = append(patches, ring{b, y, z, w})
				} else {
					patches = append(patches, ring{w, z, y, b})
				}
			}
		}
	}
	op := 0
	if d < 0 {
		op = 2
	}
	return overlay(p, patches, op)
}
func chain(ps ring, back bool, h ring) ring {
	start := len(h)
	for i := range ps {
		j := i
		if back {
			j = len(ps) - 1 - i
		}
		p := ps[j]
		n := len(h)
		if n > start && p == h[n-1] {
			continue
		}
		for n >= start+2 && turn(h[n-2], h[n-1], p) <= 0 {
			n--
			h = h[:n]
		}
		h = append(h, p)
	}
	return h[:len(h)-1]
}
func box(p poly) int64 {
	var pts ring
	for _, r := range p {
		pts = append(pts, r...)
	}
	sort.Slice(pts, func(i, j int) bool { return less(pts[i], pts[j]) })
	h := chain(pts, true, chain(pts, false, nil))
	pos := [3]int{}
	bn, bd := int64(0), int64(1)
	for i, a := range h {
		u := sub(h[(i+1)%len(h)], a)
		v := point{-u[1], u[0]}
		var s [3]int64
		for j, d := range [3]point{{-u[0], -u[1]}, u, v} {
			k := pos[j]
			if i == 0 {
				for z, p := range h {
					if dot(d, p) > dot(d, h[k]) {
						k = z
					}
				}
			}
			for dot(d, h[(k+1)%len(h)]) >= dot(d, h[k]) {
				k = (k + 1) % len(h)
			}
			pos[j], s[j] = k, dot(d, h[k])
		}
		n, d := (s[0]+s[1])*(s[2]-dot(v, a)), dot(u, u)
		if i == 0 || n*bd < bn*d {
			bn, bd = n, d
		}
	}
	return (1000*bn + bd/2) / bd
}
func main() {
	t0 := time.Now()
	var a, b, c int64
	for i := int64(0); i < 50; i++ {
		p, q := poly{gear(4, i, 0, 0)}, poly{gear(4, i+31, 10+i%15, i%19-7)}
		for op, k := range []int64{1, 17, 31} {
			a += k * area2(overlay(p, q, op))
		}
	}
	t1 := time.Now()
	for i := int64(0); i < 200; i++ {
		n := 9 + i%6
		v := tri(poly{gear(7, i, 0, 0), hole(-44, -37, n), hole(-44, 23, n), hole(29, -37, n), hole(29, 23, n)})
		b += area2(v) + 251*int64(len(v))
	}
	t2 := time.Now()
	for i := int64(0); i < 200; i++ {
		v := buffer(poly{gear(4, i, 0, 0)}, 1-2*(i%2))
		c += area2(v) + 101*box(v)
	}
	fmt.Println(t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), time.Since(t2).Nanoseconds(), a, b, c)
}
