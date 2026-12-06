// Standalone native Go reference for the three fixed geometry benchmarks.
package main

import (
	"fmt"
	"math"
	"math/big"
	"sort"
	"time"
)

type Point struct{ x, y, z float64 }
type Face [3]int
type Mesh struct {
	p []Point
	f []Face
}

func add(a, b Point) Point         { return Point{a.x + b.x, a.y + b.y, a.z + b.z} }
func sub(a, b Point) Point         { return Point{a.x - b.x, a.y - b.y, a.z - b.z} }
func mul(a Point, s float64) Point { return Point{a.x * s, a.y * s, a.z * s} }
func dot(a, b Point) float64       { return (a.x*b.x + a.y*b.y) + a.z*b.z }
func cross(a, b Point) Point       { return Point{a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x} }
func norm(p Point) float64         { return math.Sqrt(dot(p, p)) }

// Inconclusive determinants use exact integer arithmetic on this dyadic fixture.
func outside(a, b, c, d Point) bool {
	u, v, w := sub(b, a), sub(c, a), sub(d, a)
	det := dot(cross(u, v), w)
	if math.Abs(det) > 1e-12 {
		return det > 0
	}
	lift := func(p Point) [3]int64 {
		return [3]int64{int64(p.x * 8388608), int64(p.y * 8388608), int64(p.z * 8388608)}
	}
	x, y, z := lift(u), lift(v), lift(w)
	var sum, t big.Int
	for k := 0; k < 3; k++ {
		j, l := (k+1)%3, (k+2)%3
		t.Mul(big.NewInt(x[j]*y[l]-x[l]*y[j]), big.NewInt(z[k]))
		sum.Add(&sum, &t)
	}
	return sum.Sign() > 0
}
func compact(ps []Point, fs []Face) Mesh {
	ids := make([]int, len(ps))
	for i := range ids {
		ids[i] = -1
	}
	out := Mesh{f: fs}
	for j, f := range fs {
		for i, v := range f {
			if ids[v] < 0 {
				ids[v] = len(out.p)
				out.p = append(out.p, ps[v])
			}
			out.f[j][i] = ids[v]
		}
	}
	return out
}
func hull(ps []Point) Mesh {
	face := func(a, b, c, d int) Face {
		if outside(ps[a], ps[b], ps[c], ps[d]) {
			return Face{b, a, c}
		}
		return Face{a, b, c}
	}
	fs := []Face{face(0, 1, 2, 3), face(0, 3, 1, 2), face(0, 2, 3, 1), face(1, 3, 2, 0)}
	var rim [][2]int
	for i := 4; i < len(ps); i++ {
		keep := fs[:0]
		rim = rim[:0]
		for _, f := range fs {
			a, b, c := f[0], f[1], f[2]
			if outside(ps[a], ps[b], ps[c], ps[i]) {
				rim = append(rim, [2]int{a, b}, [2]int{b, c}, [2]int{c, a})
			} else {
				keep = append(keep, f)
			}
		}
		for _, e := range rim {
			twin := false
			for _, o := range rim {
				if e[0] == o[1] && e[1] == o[0] {
					twin = true
					break
				}
			}
			if !twin {
				keep = append(keep, Face{e[0], e[1], i})
			}
		}
		fs = keep
	}
	return compact(ps, fs)
}

const n = 65
const pl = n * n

var offs = [8]int{0, 1, n + 1, n, pl, pl + 1, pl + n + 1, pl + n}
var ca = [12]int{0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 2, 3}
var cb = [12]int{1, 2, 3, 0, 5, 6, 7, 4, 4, 5, 6, 7}
var fc = [6][4]int{{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 4, 7, 3}, {1, 2, 6, 5}}
var fe = [6][4]int{{3, 2, 1, 0}, {4, 5, 6, 7}, {0, 9, 4, 8}, {11, 6, 10, 2}, {8, 7, 11, 3}, {1, 10, 5, 9}}
var fm = [12]int{5, 33, 9, 17, 6, 34, 10, 18, 20, 36, 40, 24}

func point(i int) Point {
	return Point{-1.403 + (1.397+1.403)/64*float64(i%n), -1.391 + (1.409+1.391)/64*float64((i/n)%n), -1.407 + (1.393+1.407)/64*float64(i/pl)}
}
func field(p Point) float64 {
	x, y, z := math.Abs(p.x)-1, math.Abs(p.y)-.45, math.Abs(p.z)-1
	return math.Max(norm(Point{math.Max(x, 0), math.Max(y, 0), math.Max(z, 0)})+math.Min(0, math.Max(x, math.Max(y, z))), .65-norm(p))
}
func contours(s [8]float64) [12]int {
	var next [12]int
	for i := range next {
		next[i] = -1
	}
	arc := func(a, b int, enter bool) {
		if enter {
			next[a] = b
		} else {
			next[b] = a
		}
	}
	for i, c := range fc {
		e := fe[i]
		a, b, w, d := s[c[0]] < 0, s[c[1]] < 0, s[c[2]] < 0, s[c[3]] < 0
		if a == w && b == d && a != b {
			if s[c[0]]*s[c[2]] >= s[c[1]]*s[c[3]] {
				arc(e[0], e[1], !a)
				arc(e[2], e[3], !w)
			} else {
				arc(e[3], e[0], !d)
				arc(e[1], e[2], !b)
			}
		} else {
			enter, exit := -1, -1
			for j := 0; j < 4; j++ {
				x, y := s[c[j]] < 0, s[c[(j+1)&3]] < 0
				if !x && y {
					enter = e[j]
				}
				if x && !y {
					exit = e[j]
				}
			}
			if enter >= 0 {
				next[enter] = exit
			}
		}
	}
	return next
}
func fan(m *Mesh, es, vs []int) {
	n := len(vs)
	if n < 3 {
		panic("open cube contour")
	}
	for r := 0; r < n; r++ {
		safe := true
		for j := 2; j < n-1; j++ {
			if fm[es[r]]&fm[es[(r+j)%n]] != 0 {
				safe = false
				break
			}
		}
		if safe {
			for j := 1; j < n-1; j++ {
				m.f = append(m.f, Face{vs[r], vs[(r+j)%n], vs[(r+j+1)%n]})
			}
			return
		}
	}
	var p Point
	for _, i := range vs {
		p = add(p, m.p[i])
	}
	c := len(m.p)
	m.p = append(m.p, mul(p, 1/float64(n)))
	for j := 0; j < n; j++ {
		m.f = append(m.f, Face{c, vs[j], vs[(j+1)%n]})
	}
}
func cubes() Mesh {
	d := make([]float64, n*pl)
	ids := make([]int, 3*len(d))
	for i := range d {
		d[i] = field(point(i))
	}
	for i := range ids {
		ids[i] = -1
	}
	var out Mesh
	weld := func(a, b int) int {
		if a > b {
			a, b = b, a
		}
		k := 3 * a
		switch b - a {
		case 1:
		case n:
			k++
		default:
			k += 2
		}
		if ids[k] < 0 {
			p, q := point(a), point(b)
			u, v := math.Abs(d[a]), math.Abs(d[b])
			ids[k] = len(out.p)
			out.p = append(out.p, add(p, mul(sub(q, p), u/(u+v))))
		}
		return ids[k]
	}
	for z := 0; z < 64; z++ {
		for y := 0; y < 64; y++ {
			for x := 0; x < 64; x++ {
				i := z*pl + y*n + x
				var s [8]float64
				neg := 0
				for j, o := range offs {
					s[j] = d[i+o]
					if s[j] < 0 {
						neg++
					}
				}
				if neg == 0 || neg == 8 {
					continue
				}
				next := contours(s)
				for e := 0; e < 12; e++ {
					if next[e] >= 0 {
						var es, vs [12]int
						count, j := 0, e
						for {
							es[count] = j
							vs[count] = weld(i+offs[ca[j]], i+offs[cb[j]])
							count++
							t := next[j]
							next[j] = -1
							j = t
							if j == e {
								break
							}
						}
						fan(&out, es[:count], vs[:count])
					}
				}
			}
		}
	}
	return out
}

func sphere() Mesh {
	t := (1 + math.Sqrt(5)) / 2
	a := 1 / math.Sqrt(1+t*t)
	b := t * a
	ps := []Point{{-a, b, 0}, {a, b, 0}, {-a, -b, 0}, {a, -b, 0}, {0, -a, b}, {0, a, b}, {0, -a, -b}, {0, a, -b}, {b, 0, -a}, {b, 0, a}, {-b, 0, -a}, {-b, 0, a}}
	fs := []Face{{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}}
	for l := 0; l < 4; l++ {
		seen := make(map[[2]int]int)
		out := make([]Face, 0, 4*len(fs))
		mid := func(a, b int) int {
			if a > b {
				a, b = b, a
			}
			k := [2]int{a, b}
			if v, ok := seen[k]; ok {
				return v
			}
			v := len(ps)
			p := add(ps[a], ps[b])
			ps = append(ps, mul(p, 1/norm(p)))
			seen[k] = v
			return v
		}
		for _, f := range fs {
			a, b, c := f[0], f[1], f[2]
			u, v, w := mid(a, b), mid(b, c), mid(c, a)
			out = append(out, Face{a, u, w}, Face{b, v, u}, Face{c, w, v}, Face{u, v, w})
		}
		fs = out
	}
	return Mesh{ps, fs}
}

type Quad [10]float64

func plus(a, b Quad) Quad {
	for i := range a {
		a[i] += b[i]
	}
	return a
}
func plane(a, b, c Point) Quad {
	n := cross(sub(b, a), sub(c, a))
	u := mul(n, 1/norm(n))
	x, y, z, w := u.x, u.y, u.z, -dot(u, a)
	return Quad{x * x, x * y, x * z, x * w, y * y, y * z, y * w, z * z, z * w, w * w}
}
func cost(q Quad, p Point) float64 {
	x, y, z := p.x, p.y, p.z
	u := x * (q[0]*x + 2*(q[3]+(q[1]*y+q[2]*z)))
	v := y * (q[4]*y + 2*(q[6]+q[5]*z))
	w := z * (q[7]*z + 2*q[8])
	return math.Max(0, (u+v)+(w+q[9]))
}
func opt(q Quad) (Point, bool) {
	a, b, c, d, e, f := q[0], q[1], q[2], q[4], q[5], q[7]
	u := Point{d*f - e*e, c*e - b*f, b*e - c*d}
	v := Point{u.y, a*f - c*c, b*c - a*e}
	w := Point{u.z, v.z, a*d - b*b}
	r := Point{q[3], q[6], q[8]}
	det, tr := dot(Point{a, b, c}, u), (a+d)+f
	if det <= 1e-13*((tr*tr)*tr) {
		return Point{}, false
	}
	return mul(Point{dot(u, r), dot(v, r), dot(w, r)}, -1/det), true
}
func line(q Quad, a, b Point) Point {
	p := mul(add(a, b), .5)
	x, y, z := cost(q, a), cost(q, b), cost(q, p)
	d := 2 * ((x + y) - 2*z)
	if d <= 0 {
		if z <= math.Min(x, y) {
			return p
		}
		if x < y {
			return a
		}
		return b
	}
	return add(a, mul(sub(b, a), math.Min(1, math.Max(0, (4*z-(3*x+y))/(-2*d)))))
}
func upright(ps []Point, ring [][][2]int, p Point, u, v int) bool {
	for _, e := range ring[u] {
		a, b := e[0], e[1]
		if a == v || b == v {
			continue
		}
		n := cross(sub(ps[a], ps[u]), sub(ps[b], ps[u]))
		m := cross(sub(ps[a], p), sub(ps[b], p))
		if !(dot(n, m) > 1e-12*dot(n, n)) {
			return false
		}
	}
	return true
}

type Move struct {
	cost float64
	a, b int
	p    Point
	q    Quad
}

func qem(m Mesh) Mesh {
	ps, fs := m.p, m.f
	qs := make([]Quad, len(ps))
	for _, f := range fs {
		q := plane(ps[f[0]], ps[f[1]], ps[f[2]])
		for _, v := range f {
			qs[v] = plus(qs[v], q)
		}
	}
	for len(fs) > 512 {
		ring := make([][][2]int, len(ps))
		for _, f := range fs {
			a, b, c := f[0], f[1], f[2]
			ring[a] = append(ring[a], [2]int{b, c})
			ring[b] = append(ring[b], [2]int{c, a})
			ring[c] = append(ring[c], [2]int{a, b})
		}
		cand := make([]Move, 0, 3*len(fs)/2)
		for a, adj := range ring {
			for _, edge := range adj {
				b := edge[0]
				if a >= b {
					continue
				}
				n := 0
				for _, u := range adj {
					for _, v := range ring[b] {
						if u[0] == v[0] {
							n++
							break
						}
					}
				}
				if n != 2 {
					continue
				}
				q := plus(qs[a], qs[b])
				x, y := ps[a], ps[b]
				p, ok := opt(q)
				options := [4]Point{p, line(q, x, y), y, x}
				at := 0
				if !ok {
					at = 1
				}
				best := math.Inf(1)
				for _, v := range options[at:] {
					c := cost(q, v)
					if c < best && upright(ps, ring, v, a, b) && upright(ps, ring, v, b, a) {
						best, p = c, v
					}
				}
				if !math.IsInf(best, 1) {
					cand = append(cand, Move{best, a, b, p, q})
				}
			}
		}
		sort.SliceStable(cand, func(i, j int) bool { return cand[i].cost < cand[j].cost })
		blocked := make([]bool, len(ps))
		remap := make([]int, len(ps))
		for i := range remap {
			remap[i] = i
		}
		count, need := 0, (len(fs)-512)/2
		for _, v := range cand {
			a, b := v.a, v.b
			if blocked[a] || blocked[b] {
				continue
			}
			ps[a], qs[a], remap[b] = v.p, v.q, a
			count++
			for _, i := range ring[a] {
				blocked[i[0]] = true
			}
			for _, i := range ring[b] {
				blocked[i[0]] = true
			}
			if count == need {
				break
			}
		}
		if count == 0 {
			panic("no valid edge")
		}
		out := fs[:0]
		for _, f := range fs {
			a, b, c := remap[f[0]], remap[f[1]], remap[f[2]]
			if a != b && a != c && b != c {
				out = append(out, Face{a, b, c})
			}
		}
		if len(out) != len(fs)-2*count {
			panic("edge-link invariant")
		}
		fs = out
	}
	return compact(ps, fs)
}
func metrics(m Mesh, scale float64) string {
	o := m.p[0]
	v := 0.
	for _, f := range m.f {
		a, b, c := sub(m.p[f[0]], o), sub(m.p[f[1]], o), sub(m.p[f[2]], o)
		v += dot(a, cross(b, c))
	}
	return fmt.Sprintf("%d:%d:%d", len(m.p), len(m.f), int64(math.Floor(v/6*scale+.5)))
}
func main() {
	s := uint32(1703019)
	axis := func() float64 { s = s*1664525 + 1013904223; return float64(s>>8)/8388608 - 1 }
	ps := make([]Point, 20000)
	for i := range ps {
		ps[i] = Point{axis(), axis(), axis()}
	}
	ico := sphere()
	a0 := time.Now()
	a := hull(ps)
	a1 := time.Now()
	b := cubes()
	a2 := time.Now()
	c := qem(ico)
	a3 := time.Now()
	fmt.Println(a1.Sub(a0).Nanoseconds(), a2.Sub(a1).Nanoseconds(), a3.Sub(a2).Nanoseconds(), metrics(a, 1e6), metrics(b, 1e3), metrics(c, 10))
}
