// Binary64 CSR forward/transpose, Poisson EM, and padded FFT backprojection.
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"time"
)

type shape struct{ nx, nd, nv int }

func (s shape) n() int              { return s.nx * s.nx }
func (s shape) nr() int             { return s.nd * s.nv }
func (s shape) angle(i int) float64 { return float64(i) * (math.Pi / float64(s.nv)) }

type plan struct {
	s        shape
	off, pix []uint32
	w        []float64
}

func demand(t bool) {
	if !t {
		panic("invalid tomography benchmark data")
	}
}
func finite(v float64) bool             { return !math.IsNaN(v) && !math.IsInf(v, 0) }
func datum(i int) float64               { return 0.125 + float64((313*i+17)%997)/997 }
func coord(i, n int, d float64) float64 { return d * (float64(i) - 0.5*float64(n-1)) }
func load(dir, name string) plan {
	b, e := os.ReadFile(filepath.Join(dir, name+".bin"))
	if e != nil {
		panic(e)
	}
	u := func(i int) uint32 { return binary.LittleEndian.Uint32(b[i:]) }
	s := shape{int(u(0)), int(u(4)), int(u(8))}
	nz := int(u(12))
	nr := s.nr()
	p := plan{s, make([]uint32, nr+1), make([]uint32, nz), make([]float64, nz)}
	for i := range p.off {
		p.off[i] = u(16 + 4*i)
	}
	start := 16 + 4*(nr+1)
	for i := range p.pix {
		p.pix[i] = u(start + 4*i)
	}
	start = (start + 4*nz + 7) &^ 7
	for i := range p.w {
		p.w[i] = math.Float64frombits(binary.LittleEndian.Uint64(b[start+8*i:]))
	}
	return p
}
func (p plan) validateInput(x []float64) {
	for _, q := range x {
		demand(finite(q))
	}
	demand(p.off[0] == 0 && int(p.off[p.s.nr()]) == len(p.w))
}
func (p plan) forward(x []float64) []float64 {
	p.validateInput(x)
	y := make([]float64, p.s.nr())
	for i := range y {
		v := 0.0
		demand(p.off[i] <= p.off[i+1] && int(p.off[i+1]) <= len(p.w))
		for j := p.off[i]; j < p.off[i+1]; j++ {
			k, w := p.pix[j], p.w[j]
			demand(int(k) < len(x) && w > 0 && finite(w))
			v += w * x[k]
		}
		demand(finite(v))
		y[i] = v
	}
	return y
}
func (p plan) back(y []float64) []float64 {
	p.validateInput(y)
	x := make([]float64, p.s.n())
	for i, v := range y {
		demand(p.off[i] <= p.off[i+1] && int(p.off[i+1]) <= len(p.w))
		for j := p.off[i]; j < p.off[i+1]; j++ {
			k, w := p.pix[j], p.w[j]
			demand(int(k) < len(x) && w > 0 && finite(w))
			x[k] += w * v
		}
	}
	for _, v := range x {
		demand(finite(v))
	}
	return x
}
func (p plan) mlem(y []float64) []float64 {
	x := make([]float64, p.s.n())
	q := make([]float64, p.s.nr())
	for i := range x {
		x[i] = 1
	}
	for i := range q {
		q[i] = 1
	}
	sens := p.back(q)
	for k := 0; k < 20; k++ {
		w := p.forward(x)
		for i, v := range y {
			if v == 0 {
				w[i] = 0
			} else {
				demand(w[i] > 0)
				w[i] = v / w[i]
			}
		}
		g := p.back(w)
		for i, s := range sens {
			if s > 0 {
				x[i] *= g[i] / s
			} else {
				x[i] = 0
			}
		}
	}
	return x
}
func fft(re, im, cs, ss []float64, inv bool) {
	n := len(re)
	for i, j := 1, 0; i < n; i++ {
		b := n >> 1
		for ; j&b != 0; b >>= 1 {
			j ^= b
		}
		j ^= b
		if i < j {
			re[i], re[j] = re[j], re[i]
			im[i], im[j] = im[j], im[i]
		}
	}
	for m := 2; m <= n; m *= 2 {
		for i := 0; i < n; i += m {
			for j := 0; j < m/2; j++ {
				a, b, k := i+j, i+j+m/2, j*(2*n/m)
				c, s := cs[k], ss[k]
				if inv {
					s = -s
				}
				x, y := c*re[b]-s*im[b], s*re[b]+c*im[b]
				re[b], im[b] = re[a]-x, im[a]-y
				re[a] += x
				im[a] += y
			}
		}
	}
	if inv {
		for i := range re {
			re[i] /= float64(n)
			im[i] /= float64(n)
		}
	}
}

// Pack even and odd bins into the real and imaginary lanes of a half-length FFT.
func rfft(x, re, im, xr, xi, cs, ss []float64) {
	m := len(re)
	for j := 0; j < m; j++ {
		re[j], im[j] = 0, 0
		if 2*j < len(x) {
			re[j] = x[2*j]
		}
		if 2*j+1 < len(x) {
			im[j] = x[2*j+1]
		}
	}
	fft(re, im, cs, ss, false)
	xr[0], xr[m], xi[0], xi[m] = re[0]+im[0], re[0]-im[0], 0, 0
	for j := 1; j < m; j++ {
		er, ei := 0.5*(re[j]+re[m-j]), 0.5*(im[j]-im[m-j])
		or0, oi := 0.5*(im[j]+im[m-j]), 0.5*(re[m-j]-re[j])
		xr[j], xi[j] = er+(cs[j]*or0-ss[j]*oi), ei+(ss[j]*or0+cs[j]*oi)
	}
}
func irfft(x, re, im, xr, xi, cs, ss []float64) {
	m := len(re)
	for j := 0; j < m; j++ {
		er, ei := 0.5*(xr[j]+xr[m-j]), 0.5*(xi[j]-xi[m-j])
		dr, di := 0.5*(xr[j]-xr[m-j]), 0.5*(xi[j]+xi[m-j])
		re[j], im[j] = er-(cs[j]*di-ss[j]*dr), ei+(cs[j]*dr+ss[j]*di)
	}
	fft(re, im, cs, ss, true)
	for j := range x {
		if j&1 == 0 {
			x[j] = re[j/2]
		} else {
			x[j] = im[j/2]
		}
	}
}
func fbp(s shape, y []float64) []float64 {
	n := 4
	for n < 2*s.nd {
		n *= 2
	}
	m := n / 2
	d := 2 / float64(s.nx)
	re, im, h := make([]float64, m), make([]float64, m), make([]float64, m+1)
	cs, ss := make([]float64, m+1), make([]float64, m+1)
	xr, xi, kernel := make([]float64, m+1), make([]float64, m+1), make([]float64, n)
	for i := range cs {
		q := -2 * math.Pi * float64(i) / float64(n)
		cs[i], ss[i] = math.Cos(q), math.Sin(q)
	}
	kernel[0] = 0.25 / d
	for i := 1; i < s.nd; i += 2 {
		q := math.Pi * float64(i)
		kernel[i] = -1 / (d * (q * q))
		kernel[n-i] = kernel[i]
	}
	rfft(kernel, re, im, h, xi, cs, ss)
	v, c, z := make([]float64, s.nr()), make([]float64, s.nv), make([]float64, s.nv)
	for j := 0; j < s.nv; j++ {
		rfft(y[j*s.nd:(j+1)*s.nd], re, im, xr, xi, cs, ss)
		for i := range h {
			xr[i] *= h[i]
			xi[i] *= h[i]
		}
		irfft(v[j*s.nd:(j+1)*s.nd], re, im, xr, xi, cs, ss)
		c[j], z[j] = math.Cos(s.angle(j)), math.Sin(s.angle(j))
	}
	out := make([]float64, s.n())
	weight := math.Pi / float64(s.nv)
	for i := range out {
		x, y := coord(i%s.nx, s.nx, d), coord(i/s.nx, s.nx, d)
		a := 0.0
		for j := 0; j < s.nv; j++ {
			q := 0.5*float64(s.nd-1) + (x*c[j]+y*z[j])/d
			if q <= -1 || q >= float64(s.nd) {
				continue
			}
			k := int(math.Floor(q))
			f := q - float64(k)
			u, w := 0.0, 0.0
			if k >= 0 {
				u = v[j*s.nd+k]
			}
			if k+1 < s.nd {
				w = v[j*s.nd+k+1]
			}
			a += ((1-f)*u + f*w) * weight
		}
		out[i] = a
	}
	return out
}
func main() {
	work := os.Args[2]
	s := shape{128, 185, 180}
	var p plan
	if work != "fbp" {
		p = load(os.Args[1], work)
		s = p.s
	}
	x, y := make([]float64, s.n()), make([]float64, s.nr())
	for i := range x {
		x[i] = datum(i)
	}
	for i := range y {
		y[i] = datum(i)
	}
	if work == "mlem" {
		y = p.forward(x)
	}
	run := func() []float64 {
		switch work {
		case "fbp":
			return fbp(s, y)
		case "mlem":
			return p.mlem(y)
		case "forward":
			return p.forward(x)
		default:
			panic(work)
		}
	}
	run()
	start := time.Now()
	out := run()
	ns := time.Since(start).Nanoseconds()
	h := uint32(2166136261)
	for _, v := range out {
		h = (h ^ uint32(int32(math.Floor(v*8192+0.5)))) * 16777619
	}
	fmt.Printf("CHECK %d %d %d\n", h, len(out), ns)
}
