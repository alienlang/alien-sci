// The runner assembles this suffix with the geo benchmark's radial sweep.
package main

type xy struct{ x, y float64 }

func atPt(p []float64, i int32) xy { return xy{p[2*i], p[2*i+1]} }
func (a xy) minus(b xy) xy         { return xy{a.x - b.x, a.y - b.y} }
func (a xy) cross(b xy) float64    { return a.x*b.y - a.y*b.x }
func (a xy) dot(b xy) float64      { return a.x*b.x + a.y*b.y }
func quad(a, b float64) float64    { return (a*a + a*b) + b*b }
func quant(a float64) int64        { return int64(math.Floor(a*1e12 + 0.5)) }
func after(e int) int {
	if e%3 == 2 {
		return e - 2
	}
	return e + 1
}
func cloud32(n int, s uint32) []float64 {
	p := make([]float64, 2*n)
	for i := range p {
		s = s*1664525 + 1013904223
		p[i] = float64(s) / 4294967296
	}
	return p
}
func fingerprint(f []int32) uint32 {
	x, y, z := uint32(f[0]), uint32(f[1]), uint32(f[2])
	a, c := min(x, y, z), max(x, y, z)
	return a*2654435761 + (x+y+z-a-c)*2246822519 + c*3266489917
}
func locate(p []float64, f, h []int32, q []float64, ids []int32) {
	start := 0
	for i := range ids {
		x := atPt(q, int32(i))
		e, left := start, len(f)/3
		if e >= 0 {
			if left == 0 {
				panic("cycle")
			}
			left--
			v0 := atPt(p, f[e]).minus(x)
			v1 := atPt(p, f[e+1]).minus(x)
			v2 := atPt(p, f[e+2]).minus(x)
			side := -1
			var ax, bx xy
			if v0.cross(v1) < 0 {
				side, ax, bx = e, v0, v1
			} else if v1.cross(v2) < 0 {
				side, ax, bx = e+1, v1, v2
			} else if v2.cross(v0) < 0 {
				side, ax, bx = e+2, v2, v0
			}
			for side >= 0 {
				entry := int(h[side])
				if entry < 0 {
					e = -1
					break
				}
				if left == 0 {
					panic("cycle")
				}
				left--
				r := entry % 3
				e = entry - r
				w := e + 1
				if r == 0 {
					w = e + 2
				} else if r == 1 {
					w = e
				}
				cx := atPt(p, f[w]).minus(x)
				if r == 0 {
					if ax.cross(cx) < 0 {
						side, bx = e+1, cx
					} else if cx.cross(bx) < 0 {
						side, ax = e+2, cx
					} else {
						side = -1
					}
				} else if r == 1 {
					if cx.cross(bx) < 0 {
						side, ax = e, cx
					} else if ax.cross(cx) < 0 {
						side, bx = e+2, cx
					} else {
						side = -1
					}
				} else {
					if ax.cross(cx) < 0 {
						side, bx = e, cx
					} else if cx.cross(bx) < 0 {
						side, ax = e+1, cx
					} else {
						side = -1
					}
				}
			}
		}
		ids[i] = int32(e)
		if e >= 0 {
			start = e
		}
	}
}
func clip(p, q []xy, v xy) []xy {
	k := v.dot(v) * 0.5
	a := p[len(p)-1]
	sa := a.dot(v) - k
	for _, b := range p {
		sb := b.dot(v) - k
		if (sa > 0) != (sb > 0) {
			t := sa / (sa - sb)
			q = append(q, xy{a.x + t*(b.x-a.x), a.y + t*(b.y-a.y)})
		}
		if sb <= 0 {
			q = append(q, b)
		}
		a, sa = b, sb
	}
	if len(q) < 3 {
		panic("empty cell")
	}
	return q
}
func lloydPass(p []float64) ([]float64, float64, float64) {
	f, h := delaunayMesh(p)
	n := len(p) / 2
	head, next, other := make([]int, n), make([]int, 2*len(f)), make([]int32, 2*len(f))
	for i := range head {
		head[i] = -1
	}
	for i, a := range f {
		if h[i] >= int32(i) {
			continue
		}
		b, j := f[after(i)], 2*i
		other[j], next[j], head[a] = b, head[a], j
		other[j+1], next[j+1], head[b] = a, head[b], j+1
	}
	out := make([]float64, len(p))
	var area, energy float64
	a, b := make([]xy, 0, 32), make([]xy, 0, 32)
	for i := 0; i < n; i++ {
		x := atPt(p, int32(i))
		a = append(a[:0], xy{-x.x, -x.y}, xy{1 - x.x, -x.y}, xy{1 - x.x, 1 - x.y}, xy{-x.x, 1 - x.y})
		for j := head[i]; j >= 0; j = next[j] {
			b = clip(a, b[:0], atPt(p, other[j]).minus(x))
			a, b = b, a
		}
		u := a[len(a)-1]
		var z, mx, my, en float64
		for _, v := range a {
			d := u.cross(v)
			z += d
			mx += d * (u.x + v.x)
			my += d * (u.y + v.y)
			en += d * (quad(u.x, v.x) + quad(u.y, v.y))
			u = v
		}
		area += z / 2
		energy += en / 12
		out[2*i] = x.x + mx/(3*z)
		out[2*i+1] = x.y + my/(3*z)
	}
	return out, area, energy
}
func main() {
	const n, v = 50000, 2000
	p, q, ids := cloud32(n, 1207), cloud32(n, 7769), make([]int32, n)
	t := time.Now()
	f, h := delaunayMesh(p)
	a := time.Since(t).Nanoseconds()
	var tri uint32
	for i := 0; i < len(f); i += 3 {
		tri += fingerprint(f[i:])
	}
	t = time.Now()
	locate(p, f, h, q, ids)
	b := time.Since(t).Nanoseconds()
	hash := uint32(2166136261)
	for _, i := range ids {
		x := uint32(0)
		if i >= 0 {
			x = fingerprint(f[i:])
		}
		hash = (hash ^ x) * 16777619
	}
	p = cloud32(v, 9347)
	area, energy := 0.0, math.Inf(1)
	t = time.Now()
	for i := 0; i <= 10; i++ {
		pp, aa, en := lloydPass(p)
		if !(en < energy) {
			panic("Lloyd energy")
		}
		p, area, energy = pp, aa, en
	}
	c := time.Since(t).Nanoseconds()
	fmt.Printf("%d %d %d %d:%d %d:%d %d:%d:%d\n", a, b, c, len(f)/3, tri, n, hash, v, quant(area), quant(energy))
}
