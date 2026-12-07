// Native binary64 baseline: exact panel kernels, certified ACA, and column LU.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

type Block struct {
	r0, c0, nr, nc, rank int64
	uv                   []float64
}
type Triple struct{ val, gx, gy float64 }

func absi(x int64) int64 {
	if x < 0 {
		return -x
	}
	return x
}
func absd(x float64) float64 { return math.Abs(x) }
func mini(a, b int64) int64 {
	if a < b {
		return a
	}
	return b
}
func maxi(a, b int64) int64 {
	if a > b {
		return a
	}
	return b
}

// Match the bounded square-root fast path and scaled fallback.
func fastHypot(x, y float64) float64 {
	ss := x*x + y*y
	if ss > 1e-290 && ss < 1e290 {
		return math.Sqrt(ss)
	}
	return math.Hypot(x, y)
}
func newv(n int64) []float64              { return make([]float64, n) }
func newi(n int64) []int64                { return make([]int64, n) }
func trim(a []float64, n int64) []float64 { return append([]float64(nil), a[:n]...) }
func dropv(_ []float64)                   {}
func dropi(_ []int64)                     {}
func addblock(out *[]Block, r0, c0, nr, nc, rank int64, uv []float64) {
	*out = append(*out, Block{r0, c0, nr, nc, rank, uv})
}
func dotat(a []float64, ai int64, b []float64, bi, n int64) float64 {
	s := 0.0
	for i := int64(0); i < n; i++ {
		s += a[ai+i] * b[bi+i]
	}
	return s
}
func axpyat(y []float64, yi int64, a []float64, ai, n int64, c float64) {
	for i := int64(0); i < n; i++ {
		y[yi+i] += c * a[ai+i]
	}
}
func make3(a, b, c float64) Triple { return Triple{a, b, c} }

// Exact analytic single-layer kernel at dyadic on-line panel centers.
func kernel_row(n int64) []float64 {
	var row []float64 = newv(n)
	var h float64 = (1.0 / float64(n))
	for i := int64(0); i < n; i++ {
		var x float64 = (float64(i) * h)
		var u float64 = (x + (0.5 * h))
		var v float64 = (x - (0.5 * h))
		row[i] = ((-0.15915494309189535) * (((u * math.Log(absd(u))) - (v * math.Log(absd(v)))) - h))
	}
	return row
}

// One output of the rank-major [column factor, row factor] product.
func factor(uv []float64, nr int64, nc int64, i int64, j int64, rank int64) float64 {
	var s float64 = 0.0
	for k := int64(0); k < rank; k++ {
		var off int64 = (k * (nr + nc))
		s += (uv[(off+i)] * uv[((off+nr)+j)])
	}
	return s
}

// Verifies the relative Frobenius error using a scaled sum of squares.
func certificate(row []float64, uv []float64, r0 int64, c0 int64, nr int64, nc int64, rank int64) bool {
	var a float64 = 0.0
	var a2 float64 = 0.0
	var b float64 = 0.0
	var b2 float64 = 0.0
	for i := int64(0); i < nr; i++ {
		for j := int64(0); j < nc; j++ {
			var v float64 = row[absi(((r0 + i) - (c0 + j)))]
			var av float64 = absd(v)
			var bv float64 = absd((v - factor(uv, nr, nc, i, j, rank)))
			if av > a {
				var ua float64 = (a / av)
				a2 = (1.0 + (a2 * (ua * ua)))
				a = av
			} else if av != 0.0 {
				var fa float64 = (av / a)
				a2 += (fa * fa)
			}
			if bv > b {
				var ub float64 = (b / bv)
				b2 = (1.0 + (b2 * (ub * ub)))
				b = bv
			} else if bv != 0.0 {
				var fb float64 = (bv / b)
				b2 += (fb * fb)
			}
		}
	}
	return ((b == 0.0) || ((a > 0.0) && (((b / a) * math.Sqrt((b2 / a2))) <= 1e-08)))
}

// Partially pivoted cross; zero rank or failed norm test requests dense storage.
func aca(row []float64, r0 int64, c0 int64, nr int64, nc int64, cap int64) []float64 {
	var stride int64 = (nr + nc)
	var uv []float64 = newv((stride * cap))
	var used []int64 = newi(nr)
	var rank int64 = 0
	var i int64 = 0
	var first float64 = 0.0
	var keep int64 = 0
	for rank < cap {
		var off int64 = (stride * rank)
		var jmax int64 = 0
		var mag float64 = 0.0
		for j := int64(0); j < nc; j++ {
			var v float64 = (row[absi(((r0+i)-(c0+j)))] - factor(uv, nr, nc, i, j, rank))
			uv[((off + nr) + j)] = v
			if absd(v) > mag {
				mag = absd(v)
				jmax = j
			}
		}
		if mag == 0.0 {
			if (rank > 0) && certificate(row, uv, r0, c0, nr, nc, rank) {
				keep = rank
			}
			break
		}
		var pivot float64 = uv[((off + nr) + jmax)]
		used[i] = 1
		var next_i int64 = (-1)
		var nextmag float64 = 0.0
		for q := int64(0); q < nr; q++ {
			var w float64 = (row[absi(((r0+q)-(c0+jmax)))] - factor(uv, nr, nc, q, jmax, rank))
			uv[(off + q)] = w
			if (used[q] == 0) && (absd(w) > nextmag) {
				nextmag = absd(w)
				next_i = q
			}
		}
		for j := int64(0); j < nc; j++ {
			uv[((off + nr) + j)] /= pivot
		}
		rank += 1
		if rank == 1 {
			first = mag
		}
		var stop bool = ((rank == cap) || (next_i < 0))
		if (stop || ((mag / first) < 8e-08)) && certificate(row, uv, r0, c0, nr, nc, rank) {
			keep = rank
			break
		}
		if stop {
			break
		}
		i = next_i
	}
	var result []float64 = trim(uv, (keep * stride))
	dropv(uv)
	dropi(used)
	return result
}

// Geometric split; dyadic points are already in their spatial-median order.
func tree(row []float64, out *[]Block, r0 int64, c0 int64, nr int64, nc int64) {
	var gap int64 = maxi(0, maxi((c0-((r0+nr)-1)), (r0-((c0+nc)-1))))
	var far bool = ((gap > 0) && (mini((nr-1), (nc-1)) <= gap))
	if far || ((nr <= 16) && (nc <= 16)) {
		var cap int64 = mini(32, (((nr * nc) - 1) / (nr + nc)))
		if far && (cap > 0) {
			var uv []float64 = aca(row, r0, c0, nr, nc, cap)
			if int64(len(uv)) != 0 {
				addblock(out, r0, c0, nr, nc, (int64(len(uv)) / (nr + nc)), uv)
				return
			}
			dropv(uv)
		}
		var dense []float64 = newv((nr * nc))
		for i := int64(0); i < nr; i++ {
			for j := int64(0); j < nc; j++ {
				dense[((i * nc) + j)] = row[absi(((r0 + i) - (c0 + j)))]
			}
		}
		addblock(out, r0, c0, nr, nc, (-1), dense)
	} else if (nr > 16) && ((nc <= 16) || (nr >= nc)) {
		var a int64 = (nr / 2)
		addblock(out, r0, c0, nr, nc, (-2), newv(0))
		tree(row, out, r0, c0, a, nc)
		tree(row, out, (r0 + a), c0, (nr - a), nc)
	} else {
		var b int64 = (nc / 2)
		addblock(out, r0, c0, nr, nc, (-3), newv(0))
		tree(row, out, r0, c0, nr, b)
		tree(row, out, r0, (c0 + b), nr, (nc - b))
	}
}

// Applies dense leaves with contiguous dots and ACA leaves as UV, never expanding them.
func multiply(h []Block, x []float64, n int64) []float64 {
	var out []float64 = newv(n)
	for k := int64(0); k < int64(len(h)); k++ {
		var b Block = h[k]
		if b.rank == (-1) {
			for i := int64(0); i < b.nr; i++ {
				out[(b.r0 + i)] += dotat(b.uv, (i * b.nc), x, b.c0, b.nc)
			}
		} else if b.rank > 0 {
			for j := int64(0); j < b.rank; j++ {
				var base int64 = (j * (b.nr + b.nc))
				var z float64 = dotat(b.uv, (base + b.nr), x, b.c0, b.nc)
				axpyat(out, b.r0, b.uv, base, b.nr, z)
			}
		}
	}
	return out
}

// Constant-panel exact double layer and Cartesian target derivatives.
func panel(a []float64, j int64, x float64, y float64, selfp bool) Triple {
	var q int64 = (2 * j)
	var b int64 = (2 * ((j + 1) % 256))
	var dx float64 = (a[b] - a[q])
	var dy float64 = (a[(b+1)] - a[(q+1)])
	var ell float64 = fastHypot(dx, dy)
	var tx float64 = (dx / ell)
	var ty float64 = (dy / ell)
	var px float64 = (x - a[q])
	var py float64 = (y - a[(q+1)])
	var h float64 = func() float64 {
		if selfp {
			return 0.0
		}
		return (((px * dy) - (py * dx)) / ell)
	}()
	var u float64 = ((px * tx) + (py * ty))
	var v float64 = (((x - a[b]) * tx) + ((y - a[(b+1)]) * ty))
	var p float64 = fastHypot(u, h)
	var qd float64 = fastHypot(v, h)
	var d float64 = func() float64 {
		if h == 0.0 {
			return 0.0
		}
		return (0.15915494309189535 * math.Atan2((h*ell), ((h*h)+(u*v))))
	}()
	var scale float64 = (0.15915494309189535 * ((ell / p) / qd))
	var ua float64 = (u / p)
	var vb float64 = (v / qd)
	var ha float64 = (h / p)
	var hb float64 = (h / qd)
	var dt float64 = ((-scale) * ((ua * hb) + (ha * vb)))
	var dn float64 = (scale * ((ua * vb) - (ha * hb)))
	return make3(d, ((tx * dt) + (ty * dn)), ((ty * dt) - (tx * dn)))
}

// Left-looking partial-pivot LU, with columns indexed in original row order.
func lu(a []float64, rhs []float64, n int64) []float64 {
	var lm []float64 = newv((n * n))
	var um []float64 = newv((n * n))
	var piv []int64 = newi(n)
	var used []int64 = newi(n)
	var col []float64 = newv(n)
	var x []float64 = newv(n)
	for j := int64(0); j < n; j++ {
		for i := int64(0); i < n; i++ {
			col[i] = a[((i * n) + j)]
		}
		for k := int64(0); k < j; k++ {
			var b float64 = col[piv[k]]
			if b != 0.0 {
				axpyat(col, 0, lm, (k * n), n, (-b))
			}
		}
		var p int64 = (-1)
		var best float64 = 0.0
		for i := int64(0); i < n; i++ {
			var c float64 = absd(col[i])
			if (used[i] == 0) && ((p < 0) || (c > best)) {
				p = i
				best = c
			}
		}
		piv[j] = p
		used[p] = 1
		for i := int64(0); i < (j + 1); i++ {
			var r int64 = piv[i]
			um[((j * n) + i)] = col[r]
			col[r] = 0.0
		}
		var inv float64 = (1.0 / um[((j*n)+j)])
		for i := int64(0); i < n; i++ {
			lm[((j * n) + i)] = (col[i] * inv)
		}
	}
	for k := int64(0); k < n; k++ {
		var s float64 = rhs[piv[k]]
		x[k] = s
		axpyat(rhs, 0, lm, (k * n), n, (-s))
	}
	for j := int64((n - 1)); j > (-1); j-- {
		var d float64 = (x[j] / um[((j*n)+j)])
		x[j] = d
		axpyat(x, 0, um, (j * n), j, (-d))
	}
	dropv(lm)
	dropv(um)
	dropv(col)
	dropi(piv)
	dropi(used)
	return x
}

// Computes the complete direct double-layer assembly, solve and target evaluations.
func solve(a []float64) []float64 {
	var n int64 = 256
	var mat []float64 = newv((n * n))
	var rhs []float64 = newv(n)
	for i := int64(0); i < n; i++ {
		var b int64 = (2 * ((i + 1) % n))
		var x float64 = (0.5 * (a[(2*i)] + a[b]))
		var y float64 = (0.5 * (a[((2*i)+1)] + a[(b+1)]))
		rhs[i] = ((1.0 + x) + (0.5 * ((x * x) - (y * y))))
		for j := int64(0); j < n; j++ {
			var ent Triple = panel(a, j, x, y, (i == j))
			mat[((i * n) + j)] = (ent.val - func() float64 {
				if i == j {
					return 0.5
				}
				return 0.0
			}())
		}
	}
	var density []float64 = lu(mat, rhs, n)
	var out []float64 = newv(600)
	for i := int64(0); i < 200; i++ {
		var tx float64 = ((-0.59375) + (0.0625 * float64((i % 20))))
		var ty float64 = ((-0.5625) + (0.125 * float64((i / 20))))
		for j := int64(0); j < n; j++ {
			var d Triple = panel(a, j, tx, ty, false)
			var v float64 = density[j]
			out[(3 * i)] += (v * d.val)
			out[((3 * i) + 1)] += (v * d.gx)
			out[((3 * i) + 2)] += (v * d.gy)
		}
	}
	dropv(density)
	dropv(mat)
	dropv(rhs)
	return out
}

// Generates the same exactly representable geometry as the Alien fixture.
func square() []float64 {
	var a []float64 = newv(512)
	for i := int64(0); i < 256; i++ {
		var side int64 = (i / 64)
		var v float64 = ((float64((i % 64)) * 0.03125) - 1.0)
		if side == 0 {
			a[(2 * i)] = v
			a[((2 * i) + 1)] = (-1.0)
		} else if side == 1 {
			a[(2 * i)] = 1.0
			a[((2 * i) + 1)] = v
		} else if side == 2 {
			a[(2 * i)] = (-v)
			a[((2 * i) + 1)] = 1.0
		} else {
			a[(2 * i)] = (-1.0)
			a[((2 * i) + 1)] = (-v)
		}
	}
	return a
}

// Fixed signal avoids arithmetic library dependencies in the input itself.
func signal(n int64) []float64 {
	var a []float64 = newv(n)
	for i := int64(0); i < n; i++ {
		a[i] = (float64((1 + ((i * 37) % 101))) * 0.03125)
	}
	return a
}

func build(row []float64) []Block {
	h := make([]Block, 0, 64)
	tree(row, &h, 0, 0, int64(len(row)), int64(len(row)))
	return h
}
func mv50(h []Block, x []float64, n int64) []float64 {
	var out []float64
	for i := int64(0); i < n; i++ {
		x[0] = float64(i) * 0.03125
		out = multiply(h, x, int64(len(x)))
	}
	return out
}
func quant(v float64, n int) int64 {
	z := v * 1e7 / float64(n)
	if z < 0 {
		return int64(z - 0.5)
	}
	return int64(z + 0.5)
}
func report(t time.Duration, v []float64) {
	a, b, c := 0.0, 0.0, 0.0
	for i, d := range v {
		if math.IsNaN(d) || math.IsInf(d, 0) {
			panic("nonfinite output")
		}
		a += d
		b += d * float64(1+i%101)
		c += d * d
	}
	fmt.Printf("%.9f %d:%d:%d\n", float64(t)*1e-6, quant(a, len(v)), quant(b, len(v)), quant(c, len(v)))
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	which := os.Args[1]
	var elapsed time.Duration
	var out []float64
	switch which {
	case "solve":
		a := square()
		solve(a)
		solve(a)
		start := time.Now()
		out = solve(a)
		elapsed = time.Since(start)
	case "build":
		row, x := kernel_row(1024), signal(1024)
		build(row)
		build(row)
		start := time.Now()
		h := build(row)
		elapsed = time.Since(start)
		out = multiply(h, x, 1024)
	case "matvec":
		h, x := build(kernel_row(1024)), signal(1024)
		mv50(h, x, 20)
		start := time.Now()
		out = mv50(h, x, 50)
		elapsed = time.Since(start)
	default:
		os.Exit(2)
	}
	report(elapsed, out)
}
