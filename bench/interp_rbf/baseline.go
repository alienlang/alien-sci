// Matched scalar Go reference. All numeric arrays and packed rows use contiguous slices.
package main

import (
	"fmt"
	"math"
	"time"
)

func axis(n int) []float64 {
	x := make([]float64, n)
	for i := range x {
		x[i] = (float64(i) + float64(i%7)/16) / float64(n-1)
	}
	return x
}

func secants(x, y []float64) ([]float64, []float64) {
	n := len(x) - 1
	h, s := make([]float64, n), make([]float64, n)
	for i := range h {
		h[i] = x[i+1] - x[i]
		s[i] = (y[i+1] - y[i]) / h[i]
	}
	return h, s
}

func sign(v float64) int {
	if v > 0 {
		return 1
	}
	if v < 0 {
		return -1
	}
	return 0
}

func endSlope(a, b, m, n float64) float64 {
	d := ((2*a+b)*m - a*n) / (a + b)
	if sign(d) != sign(m) {
		return 0
	}
	if sign(m) != sign(n) && math.Abs(d) > 3*math.Abs(m) {
		return 3 * m
	}
	return d
}

func slopes(x, y []float64, shape bool) []float64 {
	n := len(x)
	h, s := secants(x, y)
	d := make([]float64, n)
	if shape {
		d[0], d[n-1] = endSlope(h[0], h[1], s[0], s[1]), endSlope(h[n-2], h[n-3], s[n-2], s[n-3])
		for i := 1; i < n-1; i++ {
			a, b := s[i-1], s[i]
			if a != 0 && b != 0 && sign(a) == sign(b) {
				w1, w2 := 2*h[i]+h[i-1], h[i]+2*h[i-1]
				d[i] = 1 / ((w1/a + w2/b) / (w1 + w2))
			}
		}
		return d
	}
	lo, di, hi := make([]float64, n), make([]float64, n), make([]float64, n)
	for i := 1; i < n-1; i++ {
		lo[i], hi[i], di[i] = h[i], h[i-1], 2*(h[i-1]+h[i])
		d[i] = 3 * (h[i]*s[i-1] + h[i-1]*s[i])
	}
	u, v, a, b := x[2]-x[0], x[n-1]-x[n-3], h[n-2], h[n-3]
	hi[0], di[0] = u, h[1]
	d[0] = ((h[0]+2*u)/u*h[1])*s[0] + (h[0]/u*h[0])*s[1]
	lo[n-1], di[n-1] = v, b
	d[n-1] = (a/v*a)*s[n-3] + ((2*v+a)/v*b)*s[n-2]
	for i := 1; i < n; i++ {
		w := lo[i] / di[i-1]
		di[i] -= w * hi[i-1]
		d[i] -= w * d[i-1]
	}
	d[n-1] /= di[n-1]
	for i := n - 2; i >= 0; i-- {
		d[i] = (d[i] - hi[i]*d[i+1]) / di[i]
	}
	return d
}

func coefficients(x, y []float64, shape bool) []float64 {
	d := slopes(x, y, shape)
	h, s := secants(x, y)
	c := make([]float64, 4*len(h))
	for i, w := range h {
		t := (d[i] + d[i+1] - 2*s[i]) / w
		k := 4 * i
		c[k], c[k+1], c[k+2], c[k+3] = t/w, (s[i]-d[i])/w-t, d[i], y[i]
	}
	return c
}

func bracket(x []float64, q float64, k int) int {
	n := len(x)
	if q < x[k+1] && q >= x[k] {
		return k
	}
	if k < n-2 && q >= x[k+1] && q < x[k+2] {
		return k + 1
	}
	lo, hi := 0, n-2
	for lo < hi {
		m := lo + (hi-lo+1)/2
		if x[m] > q {
			hi = m - 1
		} else {
			lo = m
		}
	}
	return lo
}

func spline(x, c, q []float64) []float64 {
	out := make([]float64, len(q))
	k := 0
	for i, v := range q {
		k = bracket(x, v, k)
		s, row := v-x[k], c[4*k:4*k+4]
		out[i] = ((row[0]*s+row[1])*s+row[2])*s + row[3]
	}
	return out
}

func fields(x, src []float64, stride int, dst []float64) {
	n := len(x)
	line := make([]float64, n)
	for i := 0; i < n; i++ {
		base := (i/stride)*n*stride + i%stride
		for j := range line {
			line[j] = src[base+j*stride]
		}
		d := slopes(x, line, false)
		for j, v := range d {
			dst[base+j*stride] = v
		}
	}
}

func basis(x []float64, i int, q float64) ([4]float64, [4]float64) {
	h := x[i+1] - x[i]
	t := (q - x[i]) / h
	u, tt := 1-t, t*t
	uu, v := u*u, 6*(t*u)/h
	return [4]float64{(1 + 2*t) * uu, h * (t * uu), tt * (3 - 2*t), h * (tt * (t - 1))},
		[4]float64{-v, u * (1 - 3*t), v, t * (3*t - 2)}
}

func mix(w [4]float64, a, b, c, d float64) float64 {
	return (w[0]*a + w[2]*c) + (w[1]*b + w[3]*d)
}

func yMix(f [4][]float64, m, i int, w [4]float64) float64 {
	a, b := f[m], f[m+2]
	return mix(w, a[i], b[i], a[i+1], b[i+1])
}

func grid(x, z, q []float64) []float64 {
	n, n2 := len(x), len(z)
	store := make([]float64, 4*n2)
	f := [4][]float64{store[:n2], store[n2 : 2*n2], store[2*n2 : 3*n2], store[3*n2:]}
	copy(f[0], z)
	fields(x, f[0], n, f[1])
	fields(x, f[0], 1, f[2])
	fields(x, f[1], 1, f[3])
	out := make([]float64, 2*len(q))
	for k := 0; k < len(q); k += 2 {
		a, b := bracket(x, q[k], 0), bracket(x, q[k+1], 0)
		u, du := basis(x, a, q[k])
		v, dv := basis(x, b, q[k+1])
		i, j := a*n+b, (a+1)*n+b
		a0, a1, b0, b1 := yMix(f, 0, i, v), yMix(f, 1, i, v), yMix(f, 0, j, v), yMix(f, 1, j, v)
		c0, c1, d0, d1 := yMix(f, 0, i, dv), yMix(f, 1, i, dv), yMix(f, 0, j, dv), yMix(f, 1, j, dv)
		o := 2 * k
		out[o], out[o+1] = mix(u, a0, a1, b0, b1), mix(du, a0, a1, b0, b1)
		out[o+2], out[o+3] = mix(u, c0, c1, d0, d1), mix(du, c0, c1, d0, d1)
	}
	return out
}

func kernel(x, y []float64, cubic bool) float64 {
	a, b, c := x[0]-y[0], x[1]-y[1], x[2]-y[2]
	d := (a*a + b*b) + c*c
	if d == 0 {
		return 0
	}
	if cubic {
		return d * math.Sqrt(d)
	}
	return (0.5 * d) * math.Log(d)
}

func lu(a []float64, m int) []float64 {
	w := m + 1
	x := make([]float64, m)
	for i := 0; i < m; i++ {
		r := a[i*w : (i+1)*w]
		v := 0.0
		for _, y := range r[:m] {
			v = max(v, math.Abs(y))
		}
		for j := range r {
			r[j] /= v
		}
	}
	for j := 0; j < m; j++ {
		b, p := j*w, j*w
		for i := j + 1; i < m; i++ {
			if math.Abs(a[i*w+j]) > math.Abs(a[p+j]) {
				p = i * w
			}
		}
		if math.Abs(a[p+j]) <= 1.4210854715202004e-14 {
			panic("singular RBF matrix")
		}
		r, s := a[b:b+w], a[p:p+w]
		if p != b {
			for k := j; k <= m; k++ {
				r[k], s[k] = s[k], r[k]
			}
		}
		for i := j + 1; i < m; i++ {
			row := a[i*w : (i+1)*w]
			f := row[j] / r[j]
			if f != 0 {
				for k := j + 1; k < w; k++ {
					row[k] -= f * r[k]
				}
			}
		}
	}
	for i := m - 1; i >= 0; i-- {
		r := a[i*w : (i+1)*w]
		v := r[m]
		for j := i + 1; j < m; j++ {
			v -= r[j] * x[j]
		}
		x[i] = v / r[i]
	}
	return x
}

func mono(x []float64, f [6]float64, j int) float64 {
	if j == 0 {
		return 1
	}
	k := 3 - j
	return (x[k] - f[k]) / f[k+3]
}

func fit(x, y []float64, cubic bool) ([6]float64, []float64) {
	n, m := len(y), len(y)+4
	w := m + 1
	a := make([]float64, m*w)
	var f [6]float64
	for j := 0; j < 3; j++ {
		lo, hi := x[j], x[j]
		for i := 1; i < n; i++ {
			lo, hi = min(lo, x[3*i+j]), max(hi, x[3*i+j])
		}
		f[j] = 0.5*lo + 0.5*hi
		f[j+3] = max(f[j]-lo, hi-f[j])
	}
	for i := 0; i < n; i++ {
		row := a[i*w : (i+1)*w]
		for j := 0; j < n; j++ {
			row[j] = kernel(x[3*i:], x[3*j:], cubic)
		}
		row[i] += 0.001
		for j := 0; j < 4; j++ {
			v := mono(x[3*i:], f, j)
			row[n+j], a[(n+j)*w+i] = v, v
		}
		row[m] = y[i]
	}
	scale := 0.0
	for i := 0; i < n; i++ {
		for _, v := range a[i*w : i*w+n] {
			scale = max(scale, math.Abs(v))
		}
	}
	if scale == 0 {
		scale = 1
	}
	if scale != 1 {
		for i := 0; i < n; i++ {
			row := a[i*w : i*w+n]
			for j := range row {
				row[j] /= scale
			}
		}
	}
	c := lu(a, m)
	if scale != 1 {
		for i := range c[:n] {
			c[i] /= scale
		}
	}
	return f, c
}

func predict(x, q []float64, f [6]float64, c []float64, cubic bool) []float64 {
	n := len(c) - 4
	out := make([]float64, len(q)/3)
	for i := range out {
		p, v := q[3*i:], 0.0
		for j := 0; j < n; j++ {
			v += kernel(x[3*j:], p, cubic) * c[j]
		}
		for j := 0; j < 4; j++ {
			v += mono(p, f, j) * c[n+j]
		}
		out[i] = v
	}
	return out
}

func cloud(n, bias int) []float64 {
	x := make([]float64, 3*n)
	for i := 0; i < n; i++ {
		j := i + bias
		x[3*i], x[3*i+1], x[3*i+2] = float64(313*j%1021)/1024, float64(593*j%1023)/1024, float64(479*j%1019)/1024
	}
	return x
}

func hash(x []float64, h uint32) uint32 {
	for _, v := range x {
		if math.IsNaN(v) || math.IsInf(v, 0) {
			panic("nonfinite checksum lane")
		}
		h = (h*65599 + uint32(int32(math.Round(1000*v)))) & 2147483647
	}
	return h
}

func main() {
	const n, nq, gn, gq, rn, rq = 10000, 200000, 128, 100000, 400, 20000
	x, y, q := axis(n), make([]float64, n), make([]float64, nq)
	for i := range y {
		y[i] = float64(29*i%101-50) / 64
	}
	for i := range q {
		q[i] = (float64(i) + 0.25) / nq
	}
	t := time.Now()
	cn, cp := coefficients(x, y, false), coefficients(x, y, true)
	c, p := spline(x, cn, q), spline(x, cp, q)
	t1 := time.Since(t).Nanoseconds()
	h1 := hash(p, hash(c, 1729))

	ax, z, uv := axis(gn), make([]float64, gn*gn), make([]float64, 2*gq)
	for i := 0; i < gn; i++ {
		for j := 0; j < gn; j++ {
			z[i*gn+j] = float64((i*(i+29)+j*(3*j+7*i+11))%997-498) / 512
		}
	}
	for i := 0; i < gq; i++ {
		uv[2*i], uv[2*i+1] = (float64(i*38137%131071)+0.25)/131071, (float64(i*19843%131071)+0.5)/131071
	}
	t = time.Now()
	g := grid(ax, z, uv)
	t2 := time.Since(t).Nanoseconds()
	h2 := hash(g, 1729)

	cx, cy, cq := cloud(rn, 0), make([]float64, rn), cloud(rq, 751)
	for i := range cy {
		a, b, c := cx[3*i], cx[3*i+1], cx[3*i+2]
		cy[i] = a*b + c*(0.25*c-0.75*b)
	}
	t = time.Now()
	f0, c0 := fit(cx, cy, false)
	f1, c1 := fit(cx, cy, true)
	r0, r1 := predict(cx, cq, f0, c0, false), predict(cx, cq, f1, c1, true)
	t3 := time.Since(t).Nanoseconds()
	fmt.Println(t1, t2, t3, h1, h2, hash(r1, hash(r0, 1729)))
}
