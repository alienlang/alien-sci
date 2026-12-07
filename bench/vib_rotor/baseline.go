// Matched binary64 kernels: Householder/Francis, complex elimination and Smallwood.
package main

import (
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
	"time"
)

func maxf(a, b float64) float64 {
	if a > b {
		return a
	}
	return b
}
func minf(a, b float64) float64 {
	if a < b {
		return a
	}
	return b
}
func maxi(a, b int) int {
	if a > b {
		return a
	}
	return b
}
func mini(a, b int) int {
	if a < b {
		return a
	}
	return b
}
func absf(a float64) float64 { return math.Abs(a) }
func sqrt(a float64) float64 { return math.Sqrt(a) }
func exp(a float64) float64  { return math.Exp(a) }
func sin(a float64) float64  { return math.Sin(a) }
func cos(a float64) float64  { return math.Cos(a) }
func pick(b bool, t, f func() float64) float64 {
	if b {
		return t()
	}
	return f()
}

func bad_pivot() { panic("unresolved complex pivot") }

func hessenberg(h []float64, n int) {
	v := make([]float64, n)
	for k := 0; k < (n - 2); k++ {
		k1 := (k + 1)
		sc := 0.0
		for i := k1; i < n; i++ {
			sc = maxf(sc, absf(h[((i*n)+k)]))
		}
		if sc == 0.0 {
			continue
		}
		acc := 0.0
		for i := k1; i < n; i++ {
			v[i] = (h[((i*n)+k)] / sc)
			acc = (acc + (v[i] * v[i]))
		}
		norm := sqrt(acc)
		x0 := v[k1]
		v0 := (x0 - pick((x0 < 0.0), func() float64 { return norm }, func() float64 { return -(norm) }))
		iv := (1.0 / sqrt(((v0 * v0) + maxf(0.0, ((norm*norm)-(x0*x0))))))
		v[k1] = v0
		for i := k1; i < n; i++ {
			v[i] = (v[i] * iv)
		}
		for j := k; j < n; j++ {
			s := 0.0
			for i := k1; i < n; i++ {
				s = (s + (v[i] * h[((i*n)+j)]))
			}
			s = (2.0 * s)
			for i := k1; i < n; i++ {
				h[((i * n) + j)] = (h[((i*n)+j)] - (s * v[i]))
			}
		}
		for i := 0; i < n; i++ {
			s := 0.0
			for j := k1; j < n; j++ {
				s = (s + (h[((i*n)+j)] * v[j]))
			}
			s = (2.0 * s)
			for j := k1; j < n; j++ {
				h[((i * n) + j)] = (h[((i*n)+j)] - (s * v[j]))
			}
		}
	}
}

func chase(h []float64, n int, lo int, hi int, x0 float64, y0 float64, z0 float64) {
	x := x0
	y := y0
	z := z0
	for k := (lo - 1); k < (hi - 1); k++ {
		r := (k + 1)
		two := ((k + 3) > hi)
		if two {
			z = 0.0
		}
		sc := maxf(absf(x), maxf(absf(y), absf(z)))
		if sc > 0.0 {
			a := (x / sc)
			b := (y / sc)
			c := (z / sc)
			norm := sqrt(((a * a) + ((b * b) + (c * c))))
			a = (a - pick((a < 0.0), func() float64 { return norm }, func() float64 { return -(norm) }))
			iv := (1.0 / sqrt(((a * a) + ((b * b) + (c * c)))))
			a = (a * iv)
			b = (b * iv)
			c = (c * iv)
			for j := maxi(lo, k); j < (hi + 1); j++ {
				p := ((r * n) + j)
				var third float64
				if two {
					third = 0.0
				} else {
					third = h[(p + (2 * n))]
				}
				s := (2.0 * ((a * h[p]) + ((b * h[(p+n)]) + (c * third))))
				h[p] = (h[p] - (s * a))
				h[(p + n)] = (h[(p+n)] - (s * b))
				if !(two) {
					h[(p + (2 * n))] = (third - (s * c))
				}
			}
			for i := lo; i < (mini((k+4), hi) + 1); i++ {
				p := ((i * n) + r)
				var third float64
				if two {
					third = 0.0
				} else {
					third = h[(p + 2)]
				}
				s := (2.0 * ((a * h[p]) + ((b * h[(p+1)]) + (c * third))))
				h[p] = (h[p] - (s * a))
				h[(p + 1)] = (h[(p+1)] - (s * b))
				if !(two) {
					h[(p + 2)] = (third - (s * c))
				}
			}
			if k >= lo {
				h[(((r + 1) * n) + k)] = 0.0
				if !(two) {
					h[(((r + 2) * n) + k)] = 0.0
				}
			}
		}
		if (k + 1) < (hi - 1) {
			x = h[(((r + 1) * n) + r)]
			y = h[(((r + 2) * n) + r)]
			z = pick(((r + 3) <= hi), func() float64 { return h[(((r + 3) * n) + r)] }, func() float64 { return 0.0 })
		}
	}
}

func roots(h []float64, im []float64, n int) int {
	hessenberg(h, n)
	hi := (n - 1)
	itr := 0
	steps := 0
	count := 0
	for hi >= 0 {
		lo := hi
		for lo > 0 {
			sub := absf(h[(((lo * n) + lo) - 1)])
			if sub <= 1e-290 {
				break
			}
			a := h[((((lo - 1) * n) + lo) - 1)]
			b := h[((lo * n) + lo)]
			sup := absf(h[(((lo - 1) * n) + lo)])
			sc := (absf(a) + absf(b))
			if sc == 0.0 {
				var prev float64
				if lo > 1 {
					prev = absf(h[((((lo - 1) * n) + lo) - 2)])
				} else {
					prev = 0.0
				}
				var nxt float64
				if lo < hi {
					nxt = absf(h[(((lo + 1) * n) + lo)])
				} else {
					nxt = 0.0
				}
				sc = (prev + nxt)
				if sc == 0.0 {
					sc = sup
				}
			}
			if (sc > 0.0) && (sub <= (2.220446049250313e-16 * sc)) {
				ab := maxf(sub, sup)
				ba := minf(sub, sup)
				aa := maxf(absf(b), absf((a - b)))
				bb := minf(absf(b), absf((a - b)))
				s := (aa + ab)
				if (itr >= 20) || (s == 0.0) || ((ba * (ab / s)) <= maxf(1e-290, (2.220446049250313e-16*(bb*(aa/s))))) {
					break
				}
			}
			lo = (lo - 1)
		}
		if lo == hi {
			hi = (hi - 1)
			itr = 0
			continue
		}
		m := (hi - 1)
		a := h[((m * n) + m)]
		b := h[((m * n) + hi)]
		c := h[((hi * n) + m)]
		d := h[((hi * n) + hi)]
		if lo == m {
			sc := maxf(maxf(absf(a), absf(b)), maxf(absf(c), absf(d)))
			if sc > 0.0 {
				hd := ((0.5 * (a - d)) / sc)
				disc := ((hd * hd) + ((b / sc) * (c / sc)))
				if disc < 0.0 {
					im[count] = (sc * sqrt(-(disc)))
					count = (count + 1)
				}
			}
			hi = (hi - 2)
			itr = 0
			continue
		}
		tr := (a + d)
		det := ((a * d) - (b * c))
		if (itr > 0) && ((itr % 10) == 0) {
			ex := (absf(c) + absf(h[((m*n)+(m-1))]))
			p := (d + (pick(((itr%20) == 0), func() float64 { return -(0.75) }, func() float64 { return 0.75 }) * ex))
			tr = (2.0 * p)
			det = ((p * p) + (0.4375 * (ex * ex)))
		}
		h0 := h[((lo * n) + lo)]
		h1 := h[(((lo + 1) * n) + lo)]
		chase(h, n, lo, hi, (((h0 * (h0 - tr)) + det) + (h[(((lo*n)+lo)+1)] * h1)), (h1 * ((h0 + h[((((lo+1)*n)+lo)+1)]) - tr)), (h1 * h[((((lo+2)*n)+lo)+1)]))
		itr = (itr + 1)
		steps = (steps + 1)
		if steps >= (40 * n) {
			return -(1)
		}
	}
	return count
}

func companion(fx []float64, h []float64, n int, w float64) float64 {
	nn := (n * n)
	sx := (2 * n)
	dm := 0.0
	km := 0.0
	for i := 0; i < nn; i++ {
		dm = maxf(dm, absf((fx[((4*nn)+i)] + (w * fx[((6*nn)+i)]))))
		km = maxf(km, absf(fx[((5*nn)+i)]))
	}
	s := maxf(dm, sqrt(km))
	for i := 0; i < (sx * sx); i++ {
		h[i] = 0.0
	}
	for i := 0; i < n; i++ {
		h[(((i * sx) + n) + i)] = 1.0
		for j := 0; j < n; j++ {
			p := ((i * n) + j)
			q := (((i + n) * sx) + j)
			h[q] = ((-(fx[((5 * nn) + p)]) / s) / s)
			h[(q + n)] = (-(fx[((4*nn)+p)] + (w * fx[((6*nn)+p)])) / s)
		}
	}
	return s
}

func response(fx []float64, x []float64, a []float64, n int, w float64) {
	nn := (n * n)
	st := (2 * (n + 1))
	ww := (w * w)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			p := ((i * n) + j)
			q := ((i * st) + (2 * j))
			a[q] = (fx[((2*nn)+p)] - (ww * fx[p]))
			a[(q + 1)] = (w * (fx[(nn+p)] + (w * fx[((3*nn)+p)])))
		}
		a[((i * st) + (2 * n))] = pick((i == 8), func() float64 { return (0.0001 * ww) }, func() float64 { return 0.0 })
		a[(((i * st) + (2 * n)) + 1)] = pick((i == 9), func() float64 { return (-(0.0001) * ww) }, func() float64 { return 0.0 })
	}
	scales := make([]float64, n)
	for i := 0; i < n; i++ {
		row := 0.0
		for j := 0; j < n; j++ {
			p := ((i * st) + (2 * j))
			row = maxf(row, maxf(absf(a[p]), absf(a[(p+1)])))
		}
		scales[i] = row
	}
	for k := 0; k < n; k++ {
		ip := k
		sc := 0.0
		for i := k; i < n; i++ {
			p := ((i * st) + (2 * k))
			size := maxf(absf(a[p]), absf(a[(p+1)]))
			if (size > sc) && (scales[i] > 0.0) && ((size / scales[i]) > 1e-13) {
				ip = i
				sc = size
			}
		}
		if sc == 0.0 {
			bad_pivot()
		}
		if ip != k {
			row := scales[k]
			scales[k] = scales[ip]
			scales[ip] = row
			for j := 0; j < st; j++ {
				b := a[((k * st) + j)]
				a[((k * st) + j)] = a[((ip * st) + j)]
				a[((ip * st) + j)] = b
			}
		}
		q := ((k * st) + (2 * k))
		u := (a[q] / sc)
		v := (a[(q+1)] / sc)
		d := ((u * u) + (v * v))
		u = (u / d)
		v = (v / d)
		for i := (k + 1); i < n; i++ {
			p := ((i * st) + (2 * k))
			ar := (a[p] / sc)
			ai := (a[(p+1)] / sc)
			xr := ((ar * u) + (ai * v))
			xi := ((ai * u) - (ar * v))
			for j := (k + 1); j < (n + 1); j++ {
				p = ((i * st) + (2 * j))
				t := ((k * st) + (2 * j))
				a[p] = (a[p] - ((xr * a[t]) - (xi * a[(t+1)])))
				a[(p + 1)] = (a[(p+1)] - ((xr * a[(t+1)]) + (xi * a[t])))
			}
		}
	}
	for k := 0; k < n; k++ {
		i := ((n - 1) - k)
		rr := a[((i * st) + (2 * n))]
		ii := a[(((i * st) + (2 * n)) + 1)]
		for j := (i + 1); j < n; j++ {
			p := ((i * st) + (2 * j))
			rr = (rr - ((a[p] * x[(2*j)]) - (a[(p+1)] * x[((2*j)+1)])))
			ii = (ii - ((a[p] * x[((2*j)+1)]) + (a[(p+1)] * x[(2*j)])))
		}
		p := ((i * st) + (2 * i))
		sc := maxf(absf(a[p]), absf(a[(p+1)]))
		u := (a[p] / sc)
		v := (a[(p+1)] / sc)
		d := ((u * u) + (v * v))
		r0 := (rr / sc)
		i0 := (ii / sc)
		x[(2 * i)] = (((r0 * u) + (i0 * v)) / d)
		x[((2 * i) + 1)] = (((i0 * u) - (r0 * v)) / d)
	}
}

func shock(samples []float64, out []float64, n int, hz float64) {
	x0 := (6.283185307179586 * (0.00048828125 * hz))
	a := (x0 * 0.05)
	b := (x0 * sqrt(((1.0 - 0.05) * (1.0 + 0.05))))
	e := exp(-(a))
	l := (1.0 - e)
	si := (sin(b) / b)
	om := (1.0 - si)
	sc := (si - cos(b))
	h := sin((0.5 * b))
	dc := ((l * l) + ((4.0 * e) * (h * h)))
	b0 := (l + (e * om))
	b1 := ((2.0 * e) * sc)
	b2 := (e * (om - l))
	a1 := 0.0
	a2 := 0.0
	y := 0.0
	dy := 0.0
	pos := 0.0
	neg := 0.0
	for i := 0; i < n; i++ {
		x := samples[i]
		u := ((b0 * x) + ((b1 * a1) + (b2 * a2)))
		dy = ((((e * e) * dy) - (dc * y)) + u)
		y = (y + dy)
		pos = maxf(pos, y)
		neg = maxf(neg, -(y))
		a2 = a1
		a1 = x
	}
	out[0] = maxf(pos, neg)
	out[1] = pos
	out[2] = neg
}

func hash(h uint32, xs []float64, scale float64) uint32 {
	for _, x := range xs {
		q := x*scale + 0.25
		if math.IsNaN(q) || q < -2147483648.0 || q > 2147483647.0 {
			panic("checksum lane")
		}
		h = (h ^ uint32(int32(q))) * 16777619
	}
	return h
}
func main() {
	arg := os.Args
	if len(arg) != 3 {
		panic("expected workload and fixture")
	}
	txt, e := os.ReadFile(arg[2])
	if e != nil {
		panic(e)
	}
	words := strings.Fields(string(txt))
	if len(words) != 4032 {
		panic("fixture shape")
	}
	fx := make([]float64, 4032)
	for i, w := range words {
		fx[i], e = strconv.ParseFloat(w, 64)
		if e != nil {
			panic(e)
		}
	}
	samples := make([]float64, 4096)
	for i := range samples {
		samples[i] = float64(i%257-128) / 128.0
	}
	a, x := make([]float64, 2304), make([]float64, 48)
	h := uint32(2166136261)
	t := time.Now()
	switch arg[1] {
	case "campbell":
		for i := 0; i < 40; i++ {
			s := companion(fx, a, 24, (60.0+60.0*float64(i))*0.10471975511965977)
			if roots(a, x, 48) != 24 {
				panic("nonoscillatory benchmark pole")
			}
			for j := 0; j < 24; j++ {
				x[j] *= s
			}
			sort.Float64s(x[:24])
			h = hash(h, x[:24], 1000.0)
		}
	case "frf":
		for i := 0; i < 2000; i++ {
			response(fx, x, a, 24, 10.0+0.5*float64(i))
			h = hash(h, x, 100000.0)
		}
	case "srs":
		for i := 0; i < 100; i++ {
			shock(samples, x, 4096, 10.0+4.0*float64(i))
			h = hash(h, x[:3], 1000000.0)
		}
	default:
		panic("unknown workload")
	}
	fmt.Printf("%.9f %d\n", float64(time.Since(t).Nanoseconds())*1e-6, h)
}
