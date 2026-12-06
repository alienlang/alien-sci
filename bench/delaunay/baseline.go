// The runner assembles this suffix with the established geo benchmark's radial sweep.
package main

type xy struct{ x, y float64 }

func atPt(p []float64, i int32) xy { return xy{p[2*i], p[2*i+1]} }
func (a xy) minus(b xy) xy         { return xy{a.x - b.x, a.y - b.y} }
func (a xy) cross(b xy) float64    { return a.x*b.y - a.y*b.x }
func (a xy) dot(b xy) float64      { return a.x*b.x + a.y*b.y }
func quad(a, b float64) float64    { return a*a + a*b + b*b }
func quant(a, s float64) int64     { return int64(math.Floor(a*s + 0.5)) }
func cloud32(n int, s uint32) []float64 {
	p := make([]float64, 2*n)
	for i := range p {
		s = s*1664525 + 1013904223
		p[i] = float64(s) / 4294967296
	}
	return p
}
func polyClip(p, q []xy, v xy) []xy {
	z := v.dot(v) * 0.5
	a := p[len(p)-1]
	sa := a.dot(v) - z
	for _, b := range p {
		sb := b.dot(v) - z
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
	f := delaunay(p)
	nn := make([][]int32, len(p)/2)
	for e, a := range f {
		j := e + 1
		if e%3 == 2 {
			j = e - 2
		}
		b := f[j]
		nn[a] = append(nn[a], b)
		nn[b] = append(nn[b], a)
	}
	out := make([]float64, len(p))
	var area, energy float64
	a, b := make([]xy, 0, 16), make([]xy, 0, 16)
	for i, ns := range nn {
		x := atPt(p, int32(i))
		a = append(a[:0], xy{-x.x, -x.y}, xy{1 - x.x, -x.y}, xy{1 - x.x, 1 - x.y}, xy{-x.x, 1 - x.y})
		for _, j := range ns {
			b = polyClip(a, b[:0], atPt(p, j).minus(x))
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
func inVoid(x, y float64) bool {
	return y > 6 && x > 6 && x < 8 || y > 2 && y < 4 && (x > 2 && x < 4 || x > 8 && x < 10)
}
func plateBoundary(a, b xy) int {
	if math.Abs(a.x-b.x)+math.Abs(a.y-b.y) != 0.25 {
		return 0
	}
	x, y := (a.x+b.x)/2, (a.y+b.y)/2
	if a.x == b.x {
		if x == 0 || x == 12 || (x == 6 || x == 8) && y > 6 || (x == 2 || x == 4 || x == 8 || x == 10) && y > 2 && y < 4 {
			return 1
		}
	} else if y == 0 || y == 8 && (x < 6 || x > 8) || y == 6 && x > 6 && x < 8 || (y == 2 || y == 4) && (x > 2 && x < 4 || x > 8 && x < 10) {
		return 1
	}
	return 0
}
func plateSeed() []float64 {
	p := make([]float64, 0, 3234)
	for y := 0; y <= 32; y++ {
		for x := 0; x <= 48; x++ {
			a, b := float64(x)/4, float64(y)/4
			if !(inVoid(a, b) || (x == 4 || x == 20 || x == 44) && y%8 == 4) {
				p = append(p, a, b)
			}
		}
	}
	return p
}

// The fixture conforms before refinement, so verify every barrier rather than recovering it.
func plateRefine(p []float64) (int, float64, int) {
	for pass := 0; pass < 4; pass++ {
		f := delaunay(p)
		n := len(p)
		count, locks, area := 0, 0, 0.0
		for j := 0; j < len(f); j += 3 {
			a, b, c := atPt(p, f[j]), atPt(p, f[j+1]), atPt(p, f[j+2])
			if inVoid((a.x+b.x+c.x)/3, (a.y+b.y+c.y)/3) {
				continue
			}
			u, v := b.minus(a), c.minus(a)
			d := u.cross(v)
			if d <= 0 {
				panic("non-CCW triangle")
			}
			area += d / 2
			count++
			locks += plateBoundary(a, b) + plateBoundary(b, c) + plateBoundary(c, a)
			bl, cl := u.dot(u), v.dot(v)
			if d/2 > 0.04 {
				x, y := a.x+(v.y*bl-u.y*cl)/(2*d), a.y+(u.x*cl-v.x*bl)/(2*d)
				i := 0
				for i < len(p) && (p[i] != x || p[i+1] != y) {
					i += 2
				}
				if i == len(p) {
					if inVoid(x, y) {
						panic("exterior center")
					}
					p = append(p, x, y)
				}
			} else {
				w := c.minus(b)
				if d < 0.3420201433256687*math.Max(bl, math.Max(cl, w.dot(w))) {
					panic("quality bound")
				}
			}
		}
		if locks != 240 {
			panic("missing PSLG edge")
		}
		if len(p) == n {
			return count, area, locks
		}
	}
	panic("refinement did not terminate")
}
func main() {
	p := cloud32(20000, 1207)
	t := time.Now()
	f := delaunay(p)
	dt := time.Since(t).Nanoseconds()
	a := 0.0
	for j := 0; j < len(f); j += 3 {
		u := atPt(p, f[j])
		a += 0.5 * atPt(p, f[j+1]).minus(u).cross(atPt(p, f[j+2]).minus(u))
	}
	p = cloud32(2000, 9347)
	var va, ve float64
	t = time.Now()
	for j := 0; j < 6; j++ {
		p, va, ve = lloydPass(p)
	}
	vt := time.Since(t).Nanoseconds()
	p = plateSeed()
	t = time.Now()
	nf, pa, locks := plateRefine(p)
	rt := time.Since(t).Nanoseconds()
	fmt.Printf("%d %d %d %d:%d 2000:%d:%d %d:%d:%d\n", dt, vt, rt, len(f)/3, quant(a, 1e9), quant(va, 1e12), quant(ve, 1e12), nf, quant(pa, 1e9), locks)
}
