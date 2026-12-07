// bench/geo/geo_bench.go -- Go arm of the exp.geo cross-language benchmark (see bench/geo/run.aln).
// Same data, algorithms and RESULT line as bench/geo/geo_bench.c.  Build: go build -o geo_bench_go geo_bench.go
package main

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"time"
)

func lcg(s uint64) uint64  { return (s*25214903917 + 11) & ((1 << 48) - 1) }
func u01(s uint64) float64 { return float64(s>>16) / 4294967296.0 }
func genPoints(n int, s uint64) []float64 {
	v := make([]float64, 2*n)
	for i := range v {
		s = lcg(s)
		v[i] = 1000.0 * u01(s)
	}
	return v
}
func msSince(a, b time.Time) float64 { return float64(b.Sub(a).Nanoseconds()) / 1e6 }

// ------------------------------------------------------------------ exact predicates
const splitter = 134217729.0

func twoSum(a, b float64) (float64, float64) {
	s := a + b
	bv := s - a
	av := s - bv
	return s, (a - av) + (b - bv)
}
func split(a float64) (float64, float64) {
	c := splitter * a
	ab := c - a
	hi := c - ab
	return hi, a - hi
}
func twoProd(a, b float64) (float64, float64) {
	p := a * b
	ah, al := split(a)
	bh, bl := split(b)
	e1 := p - ah*bh
	e2 := e1 - al*bh
	e3 := e2 - ah*bl
	return p, al*bl - e3
}
func grow(e []float64, b float64) []float64 {
	h := make([]float64, 0, len(e)+1)
	q := b
	for _, x := range e {
		s, t := twoSum(q, x)
		q = s
		if t != 0 {
			h = append(h, t)
		}
	}
	if q != 0 || len(h) == 0 {
		h = append(h, q)
	}
	return h
}
func expSum(e, f []float64) []float64 {
	h := append([]float64(nil), e...)
	for _, x := range f {
		h = grow(h, x)
	}
	return h
}
func expScale(e []float64, b float64) []float64 {
	h := []float64{0}
	for _, x := range e {
		p, q := twoProd(x, b)
		h = grow(h, q)
		h = grow(h, p)
	}
	return h
}
func expSign(e []float64) int {
	for i := len(e) - 1; i >= 0; i-- {
		if e[i] != 0 {
			if e[i] > 0 {
				return 1
			}
			return -1
		}
	}
	return 0
}
func orientExact(ax, ay, bx, by, cx, cy float64) int {
	h := []float64{0}
	for _, pq := range [][2]float64{tp(ax, by), tp(-ax, cy), tp(-cx, by), tp(-ay, bx), tp(ay, cx), tp(cy, bx)} {
		h = grow(h, pq[0])
		h = grow(h, pq[1])
	}
	return expSign(h)
}
func tp(a, b float64) [2]float64 { p, q := twoProd(a, b); return [2]float64{p, q} }
func minor2(ax, ay, bx, by float64) []float64 {
	p, q := twoProd(ax, by)
	r, s := twoProd(-bx, ay)
	h := []float64{0}
	for _, x := range []float64{p, q, r, s} {
		h = grow(h, x)
	}
	return h
}
func liftTerm(m []float64, x, y, sgn float64) []float64 {
	return expSum(expScale(expScale(m, x), sgn*x), expScale(expScale(m, y), sgn*y))
}
func incircleExact(ax, ay, bx, by, cx, cy, dx, dy float64) int {
	ab, bc, cd := minor2(ax, ay, bx, by), minor2(bx, by, cx, cy), minor2(cx, cy, dx, dy)
	da, ac, bd := minor2(dx, dy, ax, ay), minor2(ax, ay, cx, cy), minor2(bx, by, dx, dy)
	cda := expSum(expSum(cd, da), ac)
	dab := expSum(expSum(da, ab), bd)
	for i := range bd {
		bd[i] = -bd[i]
	}
	for i := range ac {
		ac[i] = -ac[i]
	}
	abc := expSum(expSum(ab, bc), ac)
	bcd := expSum(expSum(bc, cd), bd)
	a, b := liftTerm(bcd, ax, ay, 1), liftTerm(cda, bx, by, -1)
	c, d := liftTerm(dab, cx, cy, 1), liftTerm(abc, dx, dy, -1)
	return expSign(expSum(expSum(a, b), expSum(c, d)))
}
func orientFast(ax, ay, bx, by, cx, cy float64) int {
	l := (ax - cx) * (by - cy)
	r := (ay - cy) * (bx - cx)
	det := l - r
	if l > 0 {
		if r > 0 {
			b := 3.3306690738754716e-16 * (l + r)
			return sgn3(det, b)
		}
		if r == r {
			return 1
		}
		return 2
	}
	if l < 0 {
		if r < 0 {
			b := 3.3306690738754716e-16 * -(l + r)
			return sgn3(det, b)
		}
		if r == r {
			return -1
		}
		return 2
	}
	if det > 0 {
		return 1
	} else if det < 0 {
		return -1
	} else if det == det {
		return 0
	}
	return 2
}
func sgn3(det, b float64) int {
	if det > b {
		return 1
	} else if det < -b {
		return -1
	}
	return 2
}
func orient(ax, ay, bx, by, cx, cy float64) int {
	s := orientFast(ax, ay, bx, by, cx, cy)
	if s == 2 {
		return orientExact(ax, ay, bx, by, cx, cy)
	}
	return s
}

// ------------------------------------------------------------------ bucket sort of (k1, k2, id)
type trip struct {
	k1, k2 float64
	id     int32
}

func tripLt(a, b *trip) bool {
	if a.k1 != b.k1 {
		return a.k1 < b.k1
	}
	if a.k2 != b.k2 {
		return a.k2 < b.k2
	}
	return a.id < b.id
}
func insSort(t []trip) {
	for i := 1; i < len(t); i++ {
		x := t[i]
		j := i
		for j > 0 && tripLt(&x, &t[j-1]) {
			t[j] = t[j-1]
			j--
		}
		t[j] = x
	}
}
func mergeSort(t, tmp []trip) {
	n := len(t)
	if n <= 16 {
		insSort(t)
		return
	}
	mid := n / 2
	mergeSort(t[:mid], tmp[:mid])
	mergeSort(t[mid:], tmp[mid:])
	i, j, k := 0, mid, 0
	for i < mid && j < n {
		if tripLt(&t[j], &t[i]) {
			tmp[k] = t[j]
			j++
		} else {
			tmp[k] = t[i]
			i++
		}
		k++
	}
	for i < mid {
		tmp[k] = t[i]
		i++
		k++
	}
	for j < n {
		tmp[k] = t[j]
		j++
		k++
	}
	copy(t, tmp[:n])
}
func sortTrips(t []trip) {
	n := len(t)
	if n < 64 {
		mergeSort(t, make([]trip, n))
		return
	}
	lo, hi := t[0].k1, t[0].k1
	for i := range t {
		if t[i].k1 < lo {
			lo = t[i].k1
		} else if t[i].k1 > hi {
			hi = t[i].k1
		}
	}
	nb := n / 2
	if nb > 1048576 {
		nb = 1048576
	}
	span := hi - lo
	scale := 0.0
	if span > 0 {
		scale = float64(nb) / span
	}
	bk := make([]int32, n)
	st := make([]int32, nb+1)
	for i := range t {
		v := (t[i].k1 - lo) * scale
		b := 0
		if !(v > 0) {
			b = 0
		} else if !(v < float64(nb)) {
			b = nb - 1
		} else {
			b = int(v)
		}
		bk[i] = int32(b)
		st[b+1]++
	}
	for b := 1; b <= nb; b++ {
		st[b] += st[b-1]
	}
	cur := append([]int32(nil), st...)
	out := make([]trip, n)
	for i := range t {
		out[cur[bk[i]]] = t[i]
		cur[bk[i]]++
	}
	tmp := make([]trip, n)
	for b := 0; b < nb; b++ {
		s, e := int(st[b]), int(st[b+1])
		if e-s <= 1 {
			continue
		}
		if e-s <= 48 {
			insSort(out[s:e])
		} else {
			mergeSort(out[s:e], tmp[s:e])
		}
	}
	copy(t, out)
}

// ------------------------------------------------------------------ STR R-tree
type rtree struct {
	n, leaves int
	nbox      []float64
	nchild    []int32
	ebox      []float64
	ids       []int32
}

func isqrtCeil(n int) int {
	r := int(math.Sqrt(float64(n)))
	if r*r < n {
		return r + 1
	}
	if r > 1 && (r-1)*(r-1) >= n {
		return r - 1
	}
	return r
}
func strOrder(b []float64, m, f int) []int32 {
	width := isqrtCeil((m+f-1)/f) * f
	t := make([]trip, m)
	for i := 0; i < m; i++ {
		t[i] = trip{0.5 * (b[4*i] + b[4*i+2]), 0.5 * (b[4*i+1] + b[4*i+3]), int32(i)}
	}
	sortTrips(t)
	xord := make([]int32, m)
	for i := range t {
		xord[i] = t[i].id
	}
	ord := make([]int32, m)
	for s := 0; s < m; s += width {
		cnt := width
		if s+width > m {
			cnt = m - s
		}
		u := make([]trip, cnt)
		for k := 0; k < cnt; k++ {
			i := int(xord[s+k])
			u[k] = trip{0.5 * (b[4*i+1] + b[4*i+3]), 0.5 * (b[4*i] + b[4*i+2]), int32(i)}
		}
		sortTrips(u)
		for k := 0; k < cnt; k++ {
			ord[s+k] = u[k].id
		}
	}
	return ord
}
func unionGroups(b []float64, m, f int) []float64 {
	np := (m + f - 1) / f
	out := make([]float64, 4*np)
	for j := 0; j < np; j++ {
		lo := j * f
		hi := lo + f
		if hi > m {
			hi = m
		}
		x0, y0, x1, y1 := b[4*lo], b[4*lo+1], b[4*lo+2], b[4*lo+3]
		for i := lo + 1; i < hi; i++ {
			if b[4*i] < x0 {
				x0 = b[4*i]
			}
			if b[4*i+1] < y0 {
				y0 = b[4*i+1]
			}
			if b[4*i+2] > x1 {
				x1 = b[4*i+2]
			}
			if b[4*i+3] > y1 {
				y1 = b[4*i+3]
			}
		}
		out[4*j], out[4*j+1], out[4*j+2], out[4*j+3] = x0, y0, x1, y1
	}
	return out
}
func groupRanges(m, f, base int) []int32 {
	np := (m + f - 1) / f
	out := make([]int32, 2*np)
	for j := 0; j < np; j++ {
		hi := j*f + f
		if hi > m {
			hi = m
		}
		out[2*j], out[2*j+1] = int32(base+j*f), int32(base+hi)
	}
	return out
}
func rtreeBuild(boxes []float64, f int) *rtree {
	n := len(boxes) / 4
	ord := strOrder(boxes, n, f)
	ebox := make([]float64, 4*n)
	for k := 0; k < n; k++ {
		copy(ebox[4*k:4*k+4], boxes[4*int(ord[k]):4*int(ord[k])+4])
	}
	nl := (n + f - 1) / f
	b, c := unionGroups(ebox, n, f), groupRanges(n, f, 0)
	var nbox []float64
	var nchild []int32
	m, base := nl, 0
	for m > 1 {
		o := strOrder(b, m, f)
		start := len(nbox) / 4
		for k := 0; k < m; k++ {
			i := int(o[k])
			nbox = append(nbox, b[4*i:4*i+4]...)
			nchild = append(nchild, c[2*i], c[2*i+1])
		}
		b, c = unionGroups(nbox[4*start:], m, f), groupRanges(m, f, base)
		base += m
		m = (m + f - 1) / f
	}
	nbox = append(nbox, b...)
	nchild = append(nchild, c...)
	return &rtree{n, nl, nbox, nchild, ebox, ord}
}
func boxHit(b []float64, x0, y0, x1, y1 float64) bool {
	return !(b[0] > x1) && !(b[2] < x0) && !(b[1] > y1) && !(b[3] < y0)
}
func (t *rtree) queryBbox(x0, y0, x1, y1 float64, out []int32, stack []int) ([]int32, []int) {
	out, stack = out[:0], stack[:0]
	nodes := len(t.nchild) / 2
	if nodes == 0 {
		return out, stack
	}
	root := nodes - 1
	if !boxHit(t.nbox[4*root:], x0, y0, x1, y1) {
		return out, stack
	}
	stack = append(stack, root)
	for len(stack) > 0 {
		node := stack[len(stack)-1]
		stack = stack[:len(stack)-1]
		lo, hi := int(t.nchild[2*node]), int(t.nchild[2*node+1])
		if node < t.leaves {
			for k := lo; k < hi; k++ {
				if boxHit(t.ebox[4*k:], x0, y0, x1, y1) {
					out = append(out, t.ids[k])
				}
			}
		} else {
			for k := lo; k < hi; k++ {
				if boxHit(t.nbox[4*k:], x0, y0, x1, y1) {
					stack = append(stack, k)
				}
			}
		}
	}
	return out, stack
}
func boxMindist2(b []float64, px, py float64) float64 {
	a, c, d, e := b[0]-px, px-b[2], b[1]-py, py-b[3]
	dx, dy := 0.0, 0.0
	if a > 0 {
		dx += a
	}
	if c > 0 {
		dx += c
	}
	if d > 0 {
		dy += d
	}
	if e > 0 {
		dy += e
	}
	return dx*dx + dy*dy
}

type hitem struct {
	d        float64
	kind, id int32
}

func hLt(a, b *hitem) bool {
	if a.d != b.d {
		return a.d < b.d
	}
	if a.kind != b.kind {
		return a.kind < b.kind
	}
	return a.id < b.id
}
func hPush(h []hitem, x hitem) []hitem {
	h = append(h, x)
	i := len(h) - 1
	for i > 1 && hLt(&h[i], &h[i/2]) {
		h[i], h[i/2] = h[i/2], h[i]
		i /= 2
	}
	return h
}
func hPop(h []hitem) (hitem, []hitem) {
	top := h[1]
	last := h[len(h)-1]
	h = h[:len(h)-1]
	n := len(h) - 1
	if n >= 1 {
		h[1] = last
		i := 1
		for {
			l, r, m := 2*i, 2*i+1, i
			if l <= n && hLt(&h[l], &h[m]) {
				m = l
			}
			if r <= n && hLt(&h[r], &h[m]) {
				m = r
			}
			if m == i {
				break
			}
			h[i], h[m] = h[m], h[i]
			i = m
		}
	}
	return top, h
}
func (t *rtree) knn(x, y float64, k int, out []int32, h []hitem) ([]int32, []hitem) {
	out = out[:0]
	if k > t.n {
		k = t.n
	}
	nodes := len(t.nchild) / 2
	if k <= 0 || nodes == 0 {
		return out, h
	}
	h = append(h[:0], hitem{})
	root := nodes - 1
	h = hPush(h, hitem{boxMindist2(t.nbox[4*root:], x, y), 0, int32(root)})
	for len(out) < k && len(h) > 1 {
		var it hitem
		it, h = hPop(h)
		if it.kind == 1 {
			out = append(out, it.id)
			continue
		}
		node := int(it.id)
		lo, hi := int(t.nchild[2*node]), int(t.nchild[2*node+1])
		if node < t.leaves {
			for e := lo; e < hi; e++ {
				h = hPush(h, hitem{boxMindist2(t.ebox[4*e:], x, y), 1, t.ids[e]})
			}
		} else {
			for e := lo; e < hi; e++ {
				h = hPush(h, hitem{boxMindist2(t.nbox[4*e:], x, y), 0, int32(e)})
			}
		}
	}
	return out, h
}
func benchRtree() {
	n := 200000
	boxes := make([]float64, 4*n)
	s := uint64(1)
	for i := 0; i < n; i++ {
		s1 := lcg(s)
		s2 := lcg(s1)
		s3 := lcg(s2)
		s4 := lcg(s3)
		x, y, w, h := 1000.0*u01(s1), 1000.0*u01(s2), 2.0*u01(s3), 2.0*u01(s4)
		boxes[4*i], boxes[4*i+1], boxes[4*i+2], boxes[4*i+3] = x, y, x+w, y+h
		s = s4
	}
	wq, kq := genPoints(5000, 2), genPoints(2000, 3)
	t0 := time.Now()
	t := rtreeBuild(boxes, 16)
	t1 := time.Now()
	out, stack := make([]int32, 0, 1024), make([]int, 0, 1024)
	var hits, sum int64
	for q := 0; q < 5000; q++ {
		x, y := wq[2*q], wq[2*q+1]
		out, stack = t.queryBbox(x, y, x+10, y+10, out, stack)
		hits += int64(len(out))
		for _, id := range out {
			sum += int64(id)
		}
	}
	t2 := time.Now()
	var kn int64
	h := make([]hitem, 0, 64)
	for q := 0; q < 2000; q++ {
		out, h = t.knn(kq[2*q], kq[2*q+1], 10, out, h)
		for i, id := range out {
			kn += int64(i+1) * int64(id)
		}
	}
	t3 := time.Now()
	fmt.Printf("RESULT name=rtree checksum=%d:%d:%d ms=%.3f build_ms=%.3f bbox_ms=%.3f knn_ms=%.3f\n", hits, sum, kn, msSince(t0, t3), msSince(t0, t1), msSince(t1, t2), msSince(t2, t3))
}

// ------------------------------------------------------------------ Delaunator sweep
type dtState struct {
	c              []float64
	hs, tl, hstart int
	tri, half      []int32
	hprev, hnext   []int32
	htri, hash     []int32
	cx, cy         float64
	stack          []int32
}

func orientFastAbs(ax, ay, bx, by, cx, cy float64) int {
	l := (ax - cx) * (by - cy)
	r := (ay - cy) * (bx - cx)
	det := l - r
	b := 3.3306690738754716e-16 * (math.Abs(l) + math.Abs(r))
	return sgn3(det, b)
}
func dtOrient(c []float64, a, b, d int) int {
	s := orientFastAbs(c[2*a], c[2*a+1], c[2*b], c[2*b+1], c[2*d], c[2*d+1])
	if s == 2 {
		return orientExact(c[2*a], c[2*a+1], c[2*b], c[2*b+1], c[2*d], c[2*d+1])
	}
	return s
}
func dtIncircle(c []float64, a, b, cc, d int) int {
	dx, dy := c[2*d], c[2*d+1]
	adx, ady, bdx, bdy, cdx, cdy := c[2*a]-dx, c[2*a+1]-dy, c[2*b]-dx, c[2*b+1]-dy, c[2*cc]-dx, c[2*cc+1]-dy
	bc1, bc2, al := bdx*cdy, cdx*bdy, adx*adx+ady*ady
	ca1, ca2, bl := cdx*ady, adx*cdy, bdx*bdx+bdy*bdy
	ab1, ab2, cl := adx*bdy, bdx*ady, cdx*cdx+cdy*cdy
	det := al*(bc1-bc2) + bl*(ca1-ca2) + cl*(ab1-ab2)
	perm := (math.Abs(bc1)+math.Abs(bc2))*al + (math.Abs(ca1)+math.Abs(ca2))*bl + (math.Abs(ab1)+math.Abs(ab2))*cl
	bound := 1.1102230246251577e-15 * perm
	if det > bound {
		return 1
	}
	if det < -bound {
		return -1
	}
	return incircleExact(c[2*a], c[2*a+1], c[2*b], c[2*b+1], c[2*cc], c[2*cc+1], dx, dy)
}
func (t *dtState) link(a int, b int32) {
	t.half[a] = b
	if b >= 0 {
		t.half[b] = int32(a)
	}
}
func (t *dtState) add(i0, i1, i2 int, a, b, c int32) int {
	e := t.tl
	t.tri[e], t.tri[e+1], t.tri[e+2] = int32(i0), int32(i1), int32(i2)
	t.link(e, a)
	t.link(e+1, b)
	t.link(e+2, c)
	t.tl += 3
	return e
}
func (t *dtState) hashKey(i int) int {
	dx, dy := t.c[2*i]-t.cx, t.c[2*i+1]-t.cy
	p := dx / (math.Abs(dx) + math.Abs(dy))
	v := 1 + p
	if dy > 0 {
		v = 3 - p
	}
	k := v / 4 * float64(t.hs)
	if k > 0 && k < 1e15 {
		return int(int64(k) % int64(t.hs))
	}
	return 0
}
func (t *dtState) legalize(a int) int {
	sp, ar := 0, 0
	for {
		b := int(t.half[a])
		a0 := a - a%3
		ar = a0 + (a+2)%3
		if b < 0 {
			if sp == 0 {
				break
			}
			sp--
			a = int(t.stack[sp])
			continue
		}
		b0 := b - b%3
		al := a0 + (a+1)%3
		bl := b0 + (b+2)%3
		p0, pr, pl, p1 := int(t.tri[ar]), int(t.tri[a]), int(t.tri[al]), int(t.tri[bl])
		if dtIncircle(t.c, p0, pr, pl, p1) > 0 {
			t.tri[a], t.tri[b] = int32(p1), int32(p0)
			hbl := t.half[bl]
			if hbl < 0 {
				e := t.hstart
				for {
					if int(t.htri[e]) == bl {
						t.htri[e] = int32(a)
						break
					}
					e = int(t.hprev[e])
					if e == t.hstart {
						break
					}
				}
			}
			t.link(a, hbl)
			t.link(b, t.half[ar])
			t.link(ar, int32(bl))
			if sp >= len(t.stack) {
				t.stack = append(t.stack, 0)
			}
			t.stack[sp] = int32(b0 + (b+1)%3)
			sp++
		} else {
			if sp == 0 {
				break
			}
			sp--
			a = int(t.stack[sp])
		}
	}
	return ar
}
func dist2(c []float64, i int, x, y float64) float64 {
	dx, dy := c[2*i]-x, c[2*i+1]-y
	return dx*dx + dy*dy
}
func circumradius(c []float64, a, b, d int) float64 {
	ax, ay := c[2*a], c[2*a+1]
	dx, dy, ex, ey := c[2*b]-ax, c[2*b+1]-ay, c[2*d]-ax, c[2*d+1]-ay
	bl, cl := dx*dx+dy*dy, ex*ex+ey*ey
	den := 0.5 / (dx*ey - dy*ex)
	x, y := (ey*bl-dy*cl)*den, (dx*cl-ex*bl)*den
	return x*x + y*y
}
func delaunayMesh(c []float64) ([]int32, []int32) {
	n := len(c) / 2
	minx, miny, maxx, maxy := c[0], c[1], c[0], c[1]
	for i := 1; i < n; i++ {
		x, y := c[2*i], c[2*i+1]
		if x < minx {
			minx = x
		} else if x > maxx {
			maxx = x
		}
		if y < miny {
			miny = y
		} else if y > maxy {
			maxy = y
		}
	}
	cx, cy := 0.5*(minx+maxx), 0.5*(miny+maxy)
	i0, i1, i2 := 0, -1, -1
	for i := 1; i < n; i++ {
		if dist2(c, i, cx, cy) < dist2(c, i0, cx, cy) {
			i0 = i
		}
	}
	for i := 0; i < n; i++ {
		d := dist2(c, i, c[2*i0], c[2*i0+1])
		if d > 0 && (i1 < 0 || d < dist2(c, i1, c[2*i0], c[2*i0+1])) {
			i1 = i
		}
	}
	for i := 0; i < n; i++ {
		if i == i0 || i == i1 {
			continue
		}
		r := circumradius(c, i0, i1, i)
		if r < math.Inf(1) && (i2 < 0 || r < circumradius(c, i0, i1, i2)) && dtOrient(c, i0, i1, i) != 0 {
			i2 = i
		}
	}
	if i2 < 0 {
		return nil, nil
	}
	if dtOrient(c, i0, i1, i2) < 0 {
		i1, i2 = i2, i1
	}
	ax, ay := c[2*i0], c[2*i0+1]
	dx, dy, ex, ey := c[2*i1]-ax, c[2*i1+1]-ay, c[2*i2]-ax, c[2*i2+1]-ay
	bl, cl := dx*dx+dy*dy, ex*ex+ey*ey
	den := 0.5 / (dx*ey - dy*ex)
	ccx, ccy := ax+(ey*bl-dy*cl)*den, ay+(dx*cl-ex*bl)*den
	tr := make([]trip, n)
	for i := 0; i < n; i++ {
		tr[i] = trip{dist2(c, i, ccx, ccy), 0, int32(i)}
	}
	sortTrips(tr)
	m := 2*n - 5
	if m < 1 {
		m = 1
	}
	hs := isqrtCeil(n)
	t := &dtState{c: c, hs: hs, hstart: i0, tri: make([]int32, 3*m), half: make([]int32, 3*m), hprev: make([]int32, n), hnext: make([]int32, n),
		htri: make([]int32, n), hash: make([]int32, hs), cx: ccx, cy: ccy, stack: make([]int32, 512)}
	for i := range t.hash {
		t.hash[i] = -1
	}
	t.hnext[i0], t.hprev[i2] = int32(i1), int32(i1)
	t.hnext[i1], t.hprev[i0] = int32(i2), int32(i2)
	t.hnext[i2], t.hprev[i1] = int32(i0), int32(i0)
	t.htri[i0], t.htri[i1], t.htri[i2] = 0, 1, 2
	t.hash[t.hashKey(i0)] = int32(i0)
	t.hash[t.hashKey(i1)] = int32(i1)
	t.hash[t.hashKey(i2)] = int32(i2)
	t.add(i0, i1, i2, -1, -1, -1)
	kp := -1
	for k := 0; k < n; k++ {
		i := int(tr[k].id)
		if kp >= 0 && math.Abs(c[2*i]-c[2*kp]) <= 2.220446049250313e-16 && math.Abs(c[2*i+1]-c[2*kp+1]) <= 2.220446049250313e-16 {
			continue
		}
		kp = i
		if i == i0 || i == i1 || i == i2 {
			continue
		}
		key, start := t.hashKey(i), -1
		for j := 0; j < hs; j++ {
			start = int(t.hash[(key+j)%hs])
			if start >= 0 && start != int(t.hnext[start]) {
				break
			}
		}
		if start < 0 {
			start = t.hstart
		}
		start = int(t.hprev[start])
		e, found := start, true
		for {
			q := int(t.hnext[e])
			if dtOrient(c, i, e, q) < 0 {
				break
			}
			e = q
			if e == start {
				found = false
				break
			}
		}
		if !found {
			continue
		}
		tt := t.add(e, i, int(t.hnext[e]), -1, -1, t.htri[e])
		t.htri[i] = int32(t.legalize(tt + 2))
		t.htri[e] = int32(tt)
		nn := int(t.hnext[e])
		for {
			q := int(t.hnext[nn])
			if !(dtOrient(c, i, nn, q) < 0) {
				break
			}
			tt = t.add(nn, i, q, t.htri[i], -1, t.htri[nn])
			t.htri[i] = int32(t.legalize(tt + 2))
			t.hnext[nn] = int32(nn)
			nn = q
		}
		if e == start {
			for {
				q := int(t.hprev[e])
				if !(dtOrient(c, i, q, e) < 0) {
					break
				}
				tt = t.add(q, i, e, -1, t.htri[e], t.htri[q])
				t.legalize(tt + 2)
				t.htri[q] = int32(tt)
				t.hnext[e] = int32(e)
				e = q
			}
		}
		t.hstart = e
		t.hprev[i], t.hnext[e], t.hprev[nn], t.hnext[i] = int32(e), int32(i), int32(i), int32(nn)
		t.hash[t.hashKey(i)] = int32(i)
		t.hash[t.hashKey(e)] = int32(e)
	}
	return t.tri[:t.tl], t.half[:t.tl]
}
func delaunay(c []float64) []int32 {
	f, _ := delaunayMesh(c)
	return f
}
func benchDelaunay() {
	pts := genPoints(50000, 4)
	t0 := time.Now()
	tri := delaunay(pts)
	t1 := time.Now()
	var h uint32
	for k := 0; k < len(tri)/3; k++ {
		x, y, z := uint64(tri[3*k]), uint64(tri[3*k+1]), uint64(tri[3*k+2])
		a, c := x, x
		if y < a {
			a = y
		}
		if z < a {
			a = z
		}
		if y > c {
			c = y
		}
		if z > c {
			c = z
		}
		b := x + y + z - a - c
		h += uint32(a*2654435761 + b*2246822519 + c*3266489917)
	}
	fmt.Printf("RESULT name=delaunay checksum=%d:%d ms=%.3f\n", len(tri)/3, h, msSince(t0, t1))
}

// ------------------------------------------------------------------ hull, pip
func benchHull() {
	n := 200000
	c := genPoints(n, 5)
	t0 := time.Now()
	tr := make([]trip, n)
	for i := 0; i < n; i++ {
		tr[i] = trip{c[2*i], c[2*i+1], int32(i)}
	}
	sortTrips(tr)
	h := make([]int, 0, 2*n+2)
	turn := func(p int) int {
		a, b := h[len(h)-2], h[len(h)-1]
		return orient(c[2*a], c[2*a+1], c[2*b], c[2*b+1], c[2*p], c[2*p+1])
	}
	for i := 0; i < n; i++ {
		p := int(tr[i].id)
		for len(h) >= 2 && turn(p) <= 0 {
			h = h[:len(h)-1]
		}
		h = append(h, p)
	}
	lim := len(h)
	for i := n - 2; i >= 0; i-- {
		p := int(tr[i].id)
		for len(h) > lim && turn(p) <= 0 {
			h = h[:len(h)-1]
		}
		h = append(h, p)
	}
	cnt := len(h) - 1
	t1 := time.Now()
	var s int64
	for i := 0; i < cnt; i++ {
		s += int64(i+1) * int64(h[i])
	}
	fmt.Printf("RESULT name=hull checksum=%d:%d ms=%.3f\n", cnt, s, msSince(t0, t1))
}
func isFinite(x float64) bool      { return x == x && x < math.Inf(1) && x > math.Inf(-1) }
func between(a, b, p float64) bool { return (!(p < a) && !(p > b)) || (!(p < b) && !(p > a)) }
func pipRing(r []float64, px, py float64) int {
	n := len(r) / 2
	cnt := 0
	for i := 0; i < n; i++ {
		j := i + 1
		if j == n {
			j = 0
		}
		ay, by := r[2*i+1], r[2*j+1]
		var up bool
		if ay > py {
			if by > py {
				continue
			}
			up = false
		} else if by > py {
			up = true
		} else if ay != py {
			continue
		} else {
			ax, bx := r[2*i], r[2*j]
			if ax == px {
				return -1
			}
			if by == py && isFinite(ax) && isFinite(bx) && between(ax, bx, px) {
				return -1
			}
			continue
		}
		ax, bx := r[2*i], r[2*j]
		if !(isFinite(ax) && isFinite(ay) && isFinite(bx) && isFinite(by)) {
			continue
		}
		o := orient(ax, ay, bx, by, px, py)
		if o == 0 {
			if between(ax, bx, px) && between(ay, by, py) {
				return -1
			}
			continue
		}
		if (up && o > 0) || (!up && o < 0) {
			cnt++
		}
	}
	return cnt & 1
}
func benchPip() {
	ring := make([]float64, 2000)
	s := uint64(6)
	for i := 0; i < 1000; i++ {
		s = lcg(s)
		if i < 500 {
			ring[2*i], ring[2*i+1] = float64(2*i), 300+100*u01(s)
		} else {
			ring[2*i], ring[2*i+1] = float64(999-2*(i-500)), 600+100*u01(s)
		}
	}
	q := genPoints(100000, 7)
	t0 := time.Now()
	var ins, bnd, sum int64
	for i := 0; i < 100000; i++ {
		c := pipRing(ring, q[2*i], q[2*i+1])
		if c < 0 {
			bnd++
		} else if c == 1 {
			ins++
			sum += int64(i)
		}
	}
	t1 := time.Now()
	fmt.Printf("RESULT name=pip checksum=%d:%d:%d ms=%.3f\n", ins, bnd, sum, msSince(t0, t1))
}

// ------------------------------------------------------------------ WKB polygons
type poly struct {
	layout uint32
	rings  [][]float64
}

func rd32(s []byte, p int, be bool) uint32 {
	if be {
		return binary.BigEndian.Uint32(s[p:])
	}
	return binary.LittleEndian.Uint32(s[p:])
}
func wkbDecodePolygon(s []byte) (*poly, bool) {
	ln := len(s)
	if ln < 5 || s[0] > 1 {
		return nil, false
	}
	be := s[0] == 0
	ty := rd32(s, 1, be)
	srid, ez, em := ty&0x20000000 != 0, ty&0x80000000 != 0, ty&0x40000000 != 0
	base := ty & 0x1FFFFFFF
	iso, dim := base%1000, base/1000
	layout := -1
	if ez || em {
		if dim == 0 {
			layout = 0
			if ez {
				layout++
			}
			if em {
				layout += 2
			}
		}
	} else if dim <= 3 {
		layout = int(dim)
	}
	if iso != 3 || layout < 0 {
		return nil, false
	}
	pos := 5
	if srid {
		pos += 4
	}
	stride := 3
	if layout == 0 {
		stride = 2
	} else if layout == 3 {
		stride = 4
	}
	if pos+4 > ln {
		return nil, false
	}
	nr := int(rd32(s, pos, be))
	pos += 4
	if nr > (ln-pos)/4 || nr > 1048576 {
		return nil, false
	}
	rings := make([][]float64, 0, nr)
	coords := 0
	for r := 0; r < nr; r++ {
		if pos+4 > ln {
			return nil, false
		}
		np := int(rd32(s, pos, be))
		pos += 4
		if np > (ln-pos)/(8*stride) || coords+np > 16777216 {
			return nil, false
		}
		lanes := np * stride
		v := make([]float64, lanes)
		for k := 0; k < lanes; k++ {
			var bits uint64
			if be {
				bits = binary.BigEndian.Uint64(s[pos+8*k:])
			} else {
				bits = binary.LittleEndian.Uint64(s[pos+8*k:])
			}
			x := math.Float64frombits(bits)
			if !isFinite(x) {
				return nil, false
			}
			v[k] = x
		}
		rings = append(rings, v)
		pos += 8 * lanes
		coords += np
	}
	if pos != ln {
		return nil, false
	}
	return &poly{uint32(layout), rings}, true
}
func wkbEncodePolygon(p *poly) []byte {
	n := 9
	for _, r := range p.rings {
		n += 4 + 8*len(r)
	}
	o := make([]byte, n)
	o[0] = 1
	binary.LittleEndian.PutUint32(o[1:], 3+1000*p.layout)
	binary.LittleEndian.PutUint32(o[5:], uint32(len(p.rings)))
	stride := 3
	if p.layout == 0 {
		stride = 2
	} else if p.layout == 3 {
		stride = 4
	}
	w := 9
	for _, r := range p.rings {
		binary.LittleEndian.PutUint32(o[w:], uint32(len(r)/stride))
		w += 4
		for _, x := range r {
			binary.LittleEndian.PutUint64(o[w:], math.Float64bits(x))
			w += 8
		}
	}
	return o
}
func benchWkb() {
	n := 50000
	ws := make([][]byte, n)
	s := uint64(8)
	for j := 0; j < n; j++ {
		m := 8 + j%9
		nr := 1
		if j%5 == 0 {
			nr = 2
		}
		rings := make([][]float64, nr)
		for r := 0; r < nr; r++ {
			mm := m
			if r > 0 {
				mm = 5
			}
			v := make([]float64, 2*(mm+1))
			for i := 0; i < mm; i++ {
				s = lcg(s)
				v[2*i] = 1000 * u01(s)
				s = lcg(s)
				v[2*i+1] = 1000 * u01(s)
			}
			v[2*mm], v[2*mm+1] = v[0], v[1]
			rings[r] = v
		}
		ws[j] = wkbEncodePolygon(&poly{0, rings})
	}
	t0 := time.Now()
	os_ := make([][]byte, n)
	for j := 0; j < n; j++ {
		p, ok := wkbDecodePolygon(ws[j])
		if !ok {
			panic("decode failed")
		}
		os_[j] = wkbEncodePolygon(p)
	}
	t1 := time.Now()
	var eq, nbytes int64
	for j := 0; j < n; j++ {
		if bytes.Equal(os_[j], ws[j]) {
			eq++
		}
		nbytes += int64(len(os_[j]))
	}
	fmt.Printf("RESULT name=wkb checksum=%d:%d ms=%.3f\n", eq, nbytes, msSince(t0, t1))
}

func main() {
	w := ""
	if len(os.Args) > 1 {
		w = os.Args[1]
	}
	switch w {
	case "rtree":
		benchRtree()
	case "delaunay":
		benchDelaunay()
	case "hull":
		benchHull()
	case "pip":
		benchPip()
	case "wkb":
		benchWkb()
	default:
		fmt.Fprintln(os.Stderr, "usage: geo_bench <rtree|delaunay|hull|pip|wkb>")
		os.Exit(2)
	}
}
