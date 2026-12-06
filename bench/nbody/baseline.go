// Independent Go implementation of the three workloads; no cgo or packages to download.
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"time"
)

const nb, nf, ny = 16384, 8192, 128
const p, side, near = 11, 32, 4
const eps2 = 0.0004

type octant struct {
	lo, hi, skip int
	c            [3]float64
	mass, r2     float64
}

func square(x float64) float64 { return x * x }

func partition(x []float64, ids []int, lo, hi, d int, m float64) int {
	for lo < hi {
		if x[3*ids[lo]+d] <= m {
			lo++
		} else {
			hi--
			ids[lo], ids[hi] = ids[hi], ids[lo]
		}
	}
	return lo
}

func octree(x, m []float64, ids []int, tree *[]octant, lo, hi, depth int) {
	id := len(*tree)
	*tree = append(*tree, octant{})
	var a, b, mid, rad [3]float64
	for d := range 3 {
		a[d], b[d] = math.Inf(1), math.Inf(-1)
	}
	for _, j := range ids[lo:hi] {
		for d := range 3 {
			a[d] = min(a[d], x[3*j+d])
			b[d] = max(b[d], x[3*j+d])
		}
	}
	for d := range 3 {
		mid[d] = a[d] + 0.5*(b[d]-a[d])
		if mid[d] >= b[d] {
			mid[d] = a[d]
		}
	}
	leaf := depth == 0 || hi-lo <= 8 || a == b
	if !leaf {
		u := [3]int{lo, partition(x, ids, lo, hi, 0, mid[0]), hi}
		for i := range 2 {
			v := [3]int{u[i], partition(x, ids, u[i], u[i+1], 1, mid[1]), u[i+1]}
			for j := range 2 {
				cut := partition(x, ids, v[j], v[j+1], 2, mid[2])
				if v[j] < cut {
					octree(x, m, ids, tree, v[j], cut, depth-1)
				}
				if cut < v[j+1] {
					octree(x, m, ids, tree, cut, v[j+1], depth-1)
				}
			}
		}
	}
	o := &(*tree)[id]
	o.lo, o.hi, o.skip = lo, hi, len(*tree)
	if leaf {
		o.skip = -o.skip
	}
	for _, j := range ids[lo:hi] {
		o.mass += m[j]
		for d := range 3 {
			o.c[d] += m[j] * x[3*j+d]
		}
	}
	for d := range 3 {
		o.c[d] /= o.mass
		rad[d] = max(o.c[d]-a[d], b[d]-o.c[d])
	}
	o.r2 = (square(rad[0]) + square(rad[1])) + square(rad[2])
}

func gravity(a []float64, x, y, z, mass float64) {
	s := (square(x) + square(y)) + square(z) + eps2
	u := mass / math.Sqrt(s)
	k := u / s
	a[0] += x * k
	a[1] += y * k
	a[2] += z * k
	a[3] -= u
}

func barnesHut(x, m []float64) []float64 {
	out := make([]float64, 4*nb)
	ids := make([]int, nb)
	for i := range ids {
		ids[i] = i
	}
	tree := make([]octant, 0, 2*nb)
	octree(x, m, ids, &tree, 0, nb, 32)
	for i := range nb {
		a, v := out[4*i:4*i+4], x[3*i:3*i+3]
		for j := 0; j < len(tree); {
			o := &tree[j]
			if o.skip < 0 {
				for _, h := range ids[o.lo:o.hi] {
					if h != i {
						gravity(a, x[3*h]-v[0], x[3*h+1]-v[1], x[3*h+2]-v[2], m[h])
					}
				}
				j = -o.skip
			} else {
				u, w, z := o.c[0]-v[0], o.c[1]-v[1], o.c[2]-v[2]
				d := (square(u) + square(w)) + square(z)
				if d > o.r2 && 4*o.r2 < 0.25*d {
					gravity(a, u, w, z, o.mass)
					j = o.skip
				} else {
					j++
				}
			}
		}
	}
	return out
}

type box struct {
	m, l [p]complex128
	used bool
}
type tile [p * p]complex128

func choose(n, k int) float64 {
	a := 1.0
	for i := 1; i <= k; i++ {
		a = a * float64(n-k+i) / float64(i)
	}
	return a
}

func matrix(mode int, z complex128, logd float64) (a tile) {
	var w [2*p - 1]complex128
	w[0] = 1
	for j := 1; j < len(w); j++ {
		w[j] = w[j-1] * z
	}
	for k := range p {
		for j := range p {
			switch {
			case mode == 0 && j <= k:
				a[k*p+j] = complex(choose(k, j)/float64(uint(1)<<j), 0) * w[k-j]
			case mode == 1 && j >= k:
				a[k*p+j] = complex(choose(j, k)/float64(uint(1)<<k), 0) * w[j-k]
			case mode == 2:
				if j == 0 && k == 0 {
					a[0] = complex(logd, 0)
					continue
				}
				v := 0.0
				if j == 0 {
					v = 1 / float64(k)
				} else {
					v = choose(j+k-1, k) / float64(j)
				}
				if k%2 == 0 {
					v = -v
				}
				a[k*p+j] = complex(v, 0) * w[k+j]
			}
		}
	}
	return
}

func translate(dst *[p]complex128, a *tile, src *[p]complex128) {
	for k := range p {
		c := complex128(0)
		for j := range p {
			c += a[k*p+j] * src[j]
		}
		dst[k] += c
	}
}

func abs(x int) int      { return max(x, -x) }
func cell(x float64) int { return min(int(x), side-1) }

func upward(levels [][]box, up *[4]tile) {
	for d, s := 4, side/2; s > 0; d, s = d-1, s/2 {
		for y := range s {
			for x := range s {
				b := &levels[d][y*s+x]
				for k := range 4 {
					c := &levels[d+1][(2*y+k/2)*2*s+2*x+k%2]
					if c.used {
						b.used = true
						translate(&b.m, &up[k], &c.m)
					}
				}
			}
		}
	}
}

func downward(levels [][]box, down *[4]tile, kern []tile, width float64) {
	for d, s := 3, 8; s <= side; d, s = d+1, s*2 {
		logh := math.Log(width / float64(s))
		for y := range s {
			for x := range s {
				b := &levels[d][y*s+x]
				if !b.used {
					continue
				}
				px, py := x/2, y/2
				if s > 8 {
					translate(&b.l, &down[x%2+2*(y%2)], &levels[d-1][py*(s/2)+px].l)
				}
				for sy := max(0, 2*(py-near)); sy < min(s, 2*(py+near+1)); sy++ {
					for sx := max(0, 2*(px-near)); sx < min(s, 2*(px+near+1)); sx++ {
						a := &levels[d][sy*s+sx]
						dx, dy := x-sx, y-sy
						if !a.used || (abs(dx) <= near && abs(dy) <= near) {
							continue
						}
						translate(&b.l, &kern[(dy+9)*19+dx+9], &a.m)
						b.l[0] += complex(real(a.m[0])*logh, 0)
					}
				}
			}
		}
	}
}

func fmm(xy, q []float64) []float64 {
	out := make([]float64, 3*nf)
	levels := make([][]box, 6)
	for i := range levels {
		levels[i] = make([]box, 1<<(2*i))
	}
	leaf := levels[5]
	x0, y0, x1, y1 := math.Inf(1), math.Inf(1), math.Inf(-1), math.Inf(-1)
	for i := range nf {
		x, y := xy[2*i], xy[2*i+1]
		x0, y0, x1, y1 = min(x0, x), min(y0, y), max(x1, x), max(y1, y)
	}
	width := max(x1-x0, y1-y0)
	scale := side / width
	buckets := make([][]int, side*side)
	for i := range nf {
		u, v := (xy[2*i]-x0)*scale, (xy[2*i+1]-y0)*scale
		x, y := cell(u), cell(v)
		j := y*side + x
		buckets[j] = append(buckets[j], i)
		leaf[j].used = true
		z := complex(u-(float64(x)+0.5), v-(float64(y)+0.5))
		a := complex(q[i], 0)
		for k := range p {
			leaf[j].m[k] += a
			a *= z
		}
	}
	var up, down [4]tile
	for k := range 4 {
		z := complex(float64(k%2)*0.5-0.25, float64(k/2)*0.5-0.25)
		up[k], down[k] = matrix(0, z, 0), matrix(1, z, 0)
	}
	kern := make([]tile, 361)
	for y := -9; y <= 9; y++ {
		for x := -9; x <= 9; x++ {
			if abs(x) <= near && abs(y) <= near {
				continue
			}
			z := complex(float64(x), float64(y))
			norm := cmplx.Abs(z)
			ss := float64(x*x + y*y)
			kern[(y+9)*19+x+9] = matrix(2, complex(float64(x)/ss, -float64(y)/ss), math.Log(norm))
		}
	}
	upward(levels, &up)
	downward(levels, &down, kern, width)
	for i := range nf {
		tx, ty := xy[2*i], xy[2*i+1]
		u, v := (tx-x0)*scale, (ty-y0)*scale
		x, y := cell(u), cell(v)
		z := complex(u-(float64(x)+0.5), v-(float64(y)+0.5))
		val, der := complex128(0), complex128(0)
		for k := p - 1; k >= 0; k-- {
			der = val + z*der
			val = leaf[y*side+x].l[k] + z*val
		}
		ex, ey, phi := real(der)*scale, -imag(der)*scale, real(val)
		for yy := max(0, y-near); yy < min(side, y+near+1); yy++ {
			for xx := max(0, x-near); xx < min(side, x+near+1); xx++ {
				for _, h := range buckets[yy*side+xx] {
					if h == i {
						continue
					}
					dx, dy := tx-xy[2*h], ty-xy[2*h+1]
					s := square(dx) + square(dy)
					k := q[h] / s
					ex += dx * k
					ey += dy * k
					phi += q[h] * (0.5 * math.Log(s))
				}
			}
		}
		out[3*i], out[3*i+1], out[3*i+2] = ex, ey, -phi
	}
	return out
}

func direct(x, m, g []float64) {
	for i := range ny {
		a := [4]float64{}
		for j := range ny {
			if j != i {
				gravity(a[:], x[3*j]-x[3*i], x[3*j+1]-x[3*i+1], x[3*j+2]-x[3*i+2], m[j])
			}
		}
		copy(g[3*i:3*i+3], a[:3])
	}
}

func yoshida(x, v, m []float64) {
	g := make([]float64, 3*ny)
	direct(x, m, g)
	const a, b = 1.3512071919596578 * 0.001, -1.7024143839193153 * 0.001
	h1, h0 := float64(a), float64(b)
	outer, inner := 0.5*h1, 0.5*(h1+h0)
	for range 500 {
		for j, h := range [3]float64{h1, h0, h1} {
			k := [3]float64{outer, inner, inner}[j]
			for i := range x {
				v[i] += k * g[i]
				x[i] += h * v[i]
			}
			direct(x, m, g)
		}
		for i := range v {
			v[i] += outer * g[i]
		}
	}
}

func energy(x, v, m []float64) float64 {
	a, b := 0.0, 0.0
	for i := range ny {
		a += 0.5 * m[i] * ((square(v[3*i]) + square(v[3*i+1])) + square(v[3*i+2]))
		for j := i + 1; j < ny; j++ {
			u, w, z := x[3*j]-x[3*i], x[3*j+1]-x[3*i+1], x[3*j+2]-x[3*i+2]
			b -= m[i] * m[j] / math.Sqrt((square(u)+square(w))+square(z)+eps2)
		}
	}
	return a + b
}

func digest(a []float64, scale float64) uint32 {
	h := uint32(2166136261)
	for _, x := range a {
		if math.IsNaN(x) || math.IsInf(x, 0) {
			panic("nonfinite output")
		}
		h = (h ^ uint32(int64(x*scale))) * 16777619
	}
	return h
}

func main() {
	data, err := os.ReadFile(os.Args[1])
	if err != nil || len(data) != 8*(4*nb+3*nf+7*ny) {
		panic("fixture")
	}
	x := make([]float64, len(data)/8)
	for i := range x {
		x[i] = math.Float64frombits(binary.LittleEndian.Uint64(data[8*i:]))
	}
	q := x[4*nb+3*nf:]
	pos, vel, m := q[:3*ny], q[3*ny:6*ny], q[6*ny:]
	t0 := time.Now()
	a := barnesHut(x[:3*nb], x[3*nb:4*nb])
	t1 := time.Now()
	b := fmm(x[4*nb:4*nb+2*nf], x[4*nb+2*nf:4*nb+3*nf])
	t2 := time.Now()
	yoshida(pos, vel, m)
	t3 := time.Now()
	fmt.Printf("%d %d %d %d %d %d\n", t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), digest(a, 1e5), digest(b, 100), int64(energy(pos, vel, m)*1e12))
}
