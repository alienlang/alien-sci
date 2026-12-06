// bench/wavelet/baseline.go -- Go reference arm for the 6-language wavelet benchmark.
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"sync"
	"time"
)

var db4HD = [8]float64{
	-0.010597401785069032, 0.032883011666885197, 0.030841381835560764, -0.18703481171909309,
	-0.027983769416859854, 0.63088076792985892, 0.71484657055291567, 0.23037781330889651,
}
var db4GD = [8]float64{
	-0.23037781330889651, 0.71484657055291567, -0.63088076792985892, -0.027983769416859854,
	0.18703481171909309, 0.030841381835560764, -0.032883011666885197, -0.010597401785069032,
}
var db4HR = [8]float64{
	0.23037781330889651, 0.71484657055291567, 0.63088076792985892, -0.027983769416859854,
	-0.18703481171909309, 0.030841381835560764, 0.032883011666885197, -0.010597401785069032,
}
var db4GR = [8]float64{
	-0.010597401785069032, -0.032883011666885197, 0.030841381835560764, 0.18703481171909309,
	-0.027983769416859854, -0.63088076792985892, 0.71484657055291567, -0.23037781330889651,
}

const (
	c97A  = -1.5861343420599237
	c97B  = -0.052980118572961414
	c97G  = 0.88291107553093329
	c97D  = 0.44350685204397117
	c97K  = 1.1496043988602411
	c97IK = 0.86986445162478132
)

func readBin(dir, name string) []float64 {
	b, err := os.ReadFile(dir + "/" + name)
	if err != nil {
		panic(err)
	}
	n := len(b) / 8
	out := make([]float64, n)
	for i := 0; i < n; i++ {
		out[i] = math.Float64frombits(binary.LittleEndian.Uint64(b[8*i : 8*i+8]))
	}
	return out
}

func writeBin(dir, wl string, v []float64) {
	b := make([]byte, len(v)*8)
	for i, x := range v {
		binary.LittleEndian.PutUint64(b[8*i:8*i+8], math.Float64bits(x))
	}
	if err := os.WriteFile(dir+"/out_go_"+wl+".bin", b, 0644); err != nil {
		panic(err)
	}
}

func qcheck(v []float64) int64 {
	acc := 0.0
	for i, x := range v {
		acc += float64((i%97)+1) * x
	}
	s := (acc / float64(len(v))) * 1e6
	if s < 0 {
		return int64(s - 0.5)
	}
	return int64(s + 0.5)
}

func symAt(x []float64, i int) float64 {
	n := len(x)
	if i >= 0 && i < n {
		return x[i]
	}
	p := 2 * n
	r := i % p
	if r < 0 {
		r += p
	}
	if r < n {
		return x[r]
	}
	return x[p-1-r]
}

func dwt1dDB4(x []float64) ([]float64, []float64) {
	n := len(x)
	mLen := (n + 7) / 2
	mLeft := 3
	if mLen < mLeft {
		mLeft = mLen
	}
	mRight := n / 2
	if mRight < mLeft {
		mRight = mLeft
	}
	if mRight > mLen {
		mRight = mLen
	}
	ca := make([]float64, mLen)
	cd := make([]float64, mLen)
	for m := 0; m < mLeft; m++ {
		p := 2*m + 1
		sa, sd := 0.0, 0.0
		for k := 0; k < 8; k++ {
			v := symAt(x, p-k)
			sa += db4HD[k] * v
			sd += db4GD[k] * v
		}
		ca[m], cd[m] = sa, sd
	}
	for m := mLeft; m < mRight; m++ {
		p := 2*m + 1
		s7, s6, s5, s4 := x[p], x[p-1], x[p-2], x[p-3]
		s3, s2, s1, s0 := x[p-4], x[p-5], x[p-6], x[p-7]
		ca[m] = ((db4HD[0]*s7+db4HD[1]*s6)+(db4HD[2]*s5+db4HD[3]*s4)) +
			((db4HD[4]*s3+db4HD[5]*s2)+(db4HD[6]*s1+db4HD[7]*s0))
		cd[m] = ((db4GD[0]*s7+db4GD[1]*s6)+(db4GD[2]*s5+db4GD[3]*s4)) +
			((db4GD[4]*s3+db4GD[5]*s2)+(db4GD[6]*s1+db4GD[7]*s0))
	}
	for m := mRight; m < mLen; m++ {
		p := 2*m + 1
		sa, sd := 0.0, 0.0
		for k := 0; k < 8; k++ {
			v := symAt(x, p-k)
			sa += db4HD[k] * v
			sd += db4GD[k] * v
		}
		ca[m], cd[m] = sa, sd
	}
	return ca, cd
}

func idwt1dDB4(ca, cd []float64, outN int) []float64 {
	y := make([]float64, outN)
	pairs := outN / 2
	for r := 0; r < pairs; r++ {
		a0, a1, a2, a3 := ca[r+3], ca[r+2], ca[r+1], ca[r]
		d0, d1, d2, d3 := cd[r+3], cd[r+2], cd[r+1], cd[r]
		y[2*r] = ((a0*db4HR[0]+d0*db4GR[0])+(a1*db4HR[2]+d1*db4GR[2])) +
			((a2*db4HR[4]+d2*db4GR[4])+(a3*db4HR[6]+d3*db4GR[6]))
		y[2*r+1] = ((a0*db4HR[1]+d0*db4GR[1])+(a1*db4HR[3]+d1*db4GR[3])) +
			((a2*db4HR[5]+d2*db4GR[5])+(a3*db4HR[7]+d3*db4GR[7]))
	}
	if outN&1 == 1 {
		r := pairs
		a0, a1, a2, a3 := ca[r+3], ca[r+2], ca[r+1], ca[r]
		d0, d1, d2, d3 := cd[r+3], cd[r+2], cd[r+1], cd[r]
		y[2*r] = ((a0*db4HR[0]+d0*db4GR[0])+(a1*db4HR[2]+d1*db4GR[2])) +
			((a2*db4HR[4]+d2*db4GR[4])+(a3*db4HR[6]+d3*db4GR[6]))
	}
	return y
}

func runDwt1d(x []float64) []float64 {
	cur := append([]float64(nil), x...)
	ds := make([][]float64, 6)
	var lens [6]int
	for lv := 0; lv < 6; lv++ {
		lens[lv] = len(cur)
		ca, cd := dwt1dDB4(cur)
		ds[lv] = cd
		cur = ca
	}
	ca6 := append([]float64(nil), cur...)
	for lv := 5; lv >= 0; lv-- {
		cur = idwt1dDB4(cur, ds[lv], lens[lv])
	}
	for i := range ca6 {
		cur[i] += 0.5 * ca6[i]
	}
	return cur
}

func cdf97RowFwd(row, tmp []float64) {
	n := len(row)
	if n <= 1 {
		return
	}
	ns, nd := (n+1)/2, n/2
	s, d := tmp[:ns], tmp[ns:n]
	for k := 0; k < nd; k++ {
		s[k], d[k] = row[2*k], row[2*k+1]
	}
	if ns > nd {
		s[nd] = row[2*nd]
	}
	for k := 0; k < nd; k++ {
		r := k + 1
		if r >= ns {
			r = ns - 1
		}
		d[k] += c97A * (s[k] + s[r])
	}
	for k := 0; k < ns; k++ {
		l, r := k-1, k
		if l < 0 {
			l = 0
		}
		if r >= nd {
			r = nd - 1
		}
		s[k] += c97B * (d[l] + d[r])
	}
	for k := 0; k < nd; k++ {
		r := k + 1
		if r >= ns {
			r = ns - 1
		}
		d[k] += c97G * (s[k] + s[r])
	}
	for k := 0; k < ns; k++ {
		l, r := k-1, k
		if l < 0 {
			l = 0
		}
		if r >= nd {
			r = nd - 1
		}
		s[k] += c97D * (d[l] + d[r])
	}
	for k := 0; k < ns; k++ {
		row[k] = s[k] * c97K
	}
	for k := 0; k < nd; k++ {
		row[ns+k] = d[k] * c97IK
	}
}

func cdf97RowInv(row, tmp []float64) {
	n := len(row)
	if n <= 1 {
		return
	}
	ns, nd := (n+1)/2, n/2
	s, d := tmp[:ns], tmp[ns:n]
	for k := 0; k < ns; k++ {
		s[k] = row[k] * c97IK
	}
	for k := 0; k < nd; k++ {
		d[k] = row[ns+k] * c97K
	}
	for k := 0; k < ns; k++ {
		l, r := k-1, k
		if l < 0 {
			l = 0
		}
		if r >= nd {
			r = nd - 1
		}
		s[k] -= c97D * (d[l] + d[r])
	}
	for k := 0; k < nd; k++ {
		r := k + 1
		if r >= ns {
			r = ns - 1
		}
		d[k] -= c97G * (s[k] + s[r])
	}
	for k := 0; k < ns; k++ {
		l, r := k-1, k
		if l < 0 {
			l = 0
		}
		if r >= nd {
			r = nd - 1
		}
		s[k] -= c97B * (d[l] + d[r])
	}
	for k := 0; k < nd; k++ {
		r := k + 1
		if r >= ns {
			r = ns - 1
		}
		d[k] -= c97A * (s[k] + s[r])
	}
	for k := 0; k < nd; k++ {
		row[2*k], row[2*k+1] = s[k], d[k]
	}
	if ns > nd {
		row[2*nd] = s[nd]
	}
}

func liftColStrip(mat []float64, stride, ah, c0, sw int, inv bool) {
	ns, nd := (ah+1)/2, ah/2
	sbuf := make([]float64, ah*sw)
	s, d := sbuf[:ns*sw], sbuf[ns*sw:]
	if !inv {
		for r := 0; r < nd; r++ {
			copy(s[r*sw:(r+1)*sw], mat[2*r*stride+c0:2*r*stride+c0+sw])
			copy(d[r*sw:(r+1)*sw], mat[(2*r+1)*stride+c0:(2*r+1)*stride+c0+sw])
		}
		if ns > nd {
			copy(s[nd*sw:(nd+1)*sw], mat[2*nd*stride+c0:2*nd*stride+c0+sw])
		}
		for r := 0; r < nd; r++ {
			nr := r + 1
			if nr >= ns {
				nr = ns - 1
			}
			a, b, o := s[r*sw:(r+1)*sw], s[nr*sw:(nr+1)*sw], d[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] += c97A * (a[c] + b[c])
			}
		}
		for r := 0; r < ns; r++ {
			lr, rr := r-1, r
			if lr < 0 {
				lr = 0
			}
			if rr >= nd {
				rr = nd - 1
			}
			a, b, o := d[lr*sw:(lr+1)*sw], d[rr*sw:(rr+1)*sw], s[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] += c97B * (a[c] + b[c])
			}
		}
		for r := 0; r < nd; r++ {
			nr := r + 1
			if nr >= ns {
				nr = ns - 1
			}
			a, b, o := s[r*sw:(r+1)*sw], s[nr*sw:(nr+1)*sw], d[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] += c97G * (a[c] + b[c])
			}
		}
		for r := 0; r < ns; r++ {
			lr, rr := r-1, r
			if lr < 0 {
				lr = 0
			}
			if rr >= nd {
				rr = nd - 1
			}
			a, b, o := d[lr*sw:(lr+1)*sw], d[rr*sw:(rr+1)*sw], s[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] += c97D * (a[c] + b[c])
			}
		}
		for i := range s {
			s[i] *= c97K
		}
		for i := range d {
			d[i] *= c97IK
		}
		for r := 0; r < ah; r++ {
			copy(mat[r*stride+c0:r*stride+c0+sw], sbuf[r*sw:(r+1)*sw])
		}
	} else {
		for r := 0; r < ah; r++ {
			copy(sbuf[r*sw:(r+1)*sw], mat[r*stride+c0:r*stride+c0+sw])
		}
		for i := range s {
			s[i] *= c97IK
		}
		for i := range d {
			d[i] *= c97K
		}
		for r := 0; r < ns; r++ {
			lr, rr := r-1, r
			if lr < 0 {
				lr = 0
			}
			if rr >= nd {
				rr = nd - 1
			}
			a, b, o := d[lr*sw:(lr+1)*sw], d[rr*sw:(rr+1)*sw], s[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] -= c97D * (a[c] + b[c])
			}
		}
		for r := 0; r < nd; r++ {
			nr := r + 1
			if nr >= ns {
				nr = ns - 1
			}
			a, b, o := s[r*sw:(r+1)*sw], s[nr*sw:(nr+1)*sw], d[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] -= c97G * (a[c] + b[c])
			}
		}
		for r := 0; r < ns; r++ {
			lr, rr := r-1, r
			if lr < 0 {
				lr = 0
			}
			if rr >= nd {
				rr = nd - 1
			}
			a, b, o := d[lr*sw:(lr+1)*sw], d[rr*sw:(rr+1)*sw], s[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] -= c97B * (a[c] + b[c])
			}
		}
		for r := 0; r < nd; r++ {
			nr := r + 1
			if nr >= ns {
				nr = ns - 1
			}
			a, b, o := s[r*sw:(r+1)*sw], s[nr*sw:(nr+1)*sw], d[r*sw:(r+1)*sw]
			for c := 0; c < sw; c++ {
				o[c] -= c97A * (a[c] + b[c])
			}
		}
		for r := 0; r < nd; r++ {
			copy(mat[2*r*stride+c0:2*r*stride+c0+sw], s[r*sw:(r+1)*sw])
			copy(mat[(2*r+1)*stride+c0:(2*r+1)*stride+c0+sw], d[r*sw:(r+1)*sw])
		}
		if ns > nd {
			copy(mat[2*nd*stride+c0:2*nd*stride+c0+sw], s[nd*sw:(nd+1)*sw])
		}
	}
}

func runPass(mat []float64, stride, ah, aw int, inv, isCol bool, nt int) {
	total := ah
	if isCol {
		total = aw
	}
	runSlice := func(s0, s1 int) {
		if !isCol {
			tmp := make([]float64, aw)
			for r := s0; r < s1; r++ {
				row := mat[r*stride : r*stride+aw]
				if inv {
					cdf97RowInv(row, tmp)
				} else {
					cdf97RowFwd(row, tmp)
				}
			}
		} else {
			for c := s0; c < s1; c += 64 {
				c1 := c + 64
				if c1 > s1 {
					c1 = s1
				}
				liftColStrip(mat, stride, ah, c, c1-c, inv)
			}
		}
	}
	if nt <= 1 || total < 16 {
		runSlice(0, total)
		return
	}
	var wg sync.WaitGroup
	for i := 0; i < nt; i++ {
		s0, s1 := (i*total)/nt, ((i+1)*total)/nt
		wg.Add(1)
		go func(a, b int) { defer wg.Done(); runSlice(a, b) }(s0, s1)
	}
	wg.Wait()
}

func runCdf972d(img []float64, h, w, levels, nt int) []float64 {
	fwd := append([]float64(nil), img...)
	ah, aw := h, w
	for lv := 0; lv < levels; lv++ {
		runPass(fwd, w, ah, aw, false, false, nt)
		runPass(fwd, w, ah, aw, false, true, nt)
		ah, aw = (ah+1)/2, (aw+1)/2
	}
	inv := append([]float64(nil), fwd...)
	for lv := levels - 1; lv >= 0; lv-- {
		lh, lw := h, w
		for k := 0; k < lv; k++ {
			lh, lw = (lh+1)/2, (lw+1)/2
		}
		runPass(inv, w, lh, lw, true, true, nt)
		runPass(inv, w, lh, lw, true, false, nt)
	}
	out := make([]float64, len(fwd))
	for i := range fwd {
		out[i] = fwd[i] + 0.5*inv[i]
	}
	return out
}

func fftRadix2Fwd(re, im, twRe, twImInv []float64) {
	n := len(re)
	for i, j := 1, 0; i < n; i++ {
		bit := n >> 1
		for ; j&bit != 0; bit >>= 1 {
			j ^= bit
		}
		j ^= bit
		if i < j {
			re[i], re[j] = re[j], re[i]
			im[i], im[j] = im[j], im[i]
		}
	}
	for ln := 2; ln <= n; ln <<= 1 {
		half := ln >> 1
		step := n / ln
		for i := 0; i < n; i += ln {
			for k := 0; k < half; k++ {
				ti := k * step
				wr, wi := twRe[ti], -twImInv[ti]
				u, v := i+k, i+k+half
				vr := re[v]*wr - im[v]*wi
				vi := re[v]*wi + im[v]*wr
				re[v], im[v] = re[u]-vr, im[u]-vi
				re[u] += vr
				im[u] += vi
			}
		}
	}
}

func gaussBandFwd(psi []float64, kStart, kEnd int, step, center, scale, q float64) {
	g, r, cnt := 0.0, 0.0, 0
	for k := kStart; k <= kEnd; k++ {
		if cnt == 0 {
			du := float64(k)*step - center
			du2 := du * du
			if du2 < 90.0 {
				g = scale * math.Exp(-0.5*du2)
			} else {
				g = 0.0
			}
			r = math.Exp(-step*du - 0.5*step*step)
			cnt = 31
		} else {
			cnt--
		}
		psi[k] += g
		g *= r
		r *= q
	}
}

func gaussBandBwd(psi []float64, kStart, kLo int, step, center, scale, q float64) {
	g, r, cnt := 0.0, 0.0, 0
	for k := kStart; k >= kLo; k-- {
		if cnt == 0 {
			du := center - float64(k)*step
			du2 := du * du
			if du2 < 90.0 {
				g = scale * math.Exp(-0.5*du2)
			} else {
				g = 0.0
			}
			r = math.Exp(-step*du - 0.5*step*step)
			cnt = 31
		} else {
			cnt--
		}
		psi[k] += g
		g *= r
		r *= q
	}
}

func cwtR4Ifft(sre, sim []float64, br []int, wre, wim, re, im []float64) {
	n := len(re)
	half, q4 := n>>1, n>>2
	{
		r0, x0, r1, x1, r2, x2 := sre[0], sim[0], sre[q4], sim[q4], sre[half], sim[half]
		t0r, t0i, t1r, t1i := r0+r2, x0+x2, r0-r2, x0-x2
		re[0], re[1], re[2], re[3] = t0r+r1, t1r-x1, t0r-r1, t1r+x1
		im[0], im[1], im[2], im[3] = t0i+x1, t1i+r1, t0i-x1, t1i-r1
	}
	for i := 4; i < n; i += 4 {
		b0, b1 := br[i], br[i+2]
		r0, x0, r1, x1 := sre[b0], sim[b0], sre[b1], sim[b1]
		re[i], re[i+1], re[i+2], re[i+3] = r0+r1, r0-x1, r0-r1, r0+x1
		im[i], im[i+1], im[i+2], im[i+3] = x0+x1, x0+r1, x0-x1, x0-r1
	}
	for q, step := 4, n>>4; q < n; q, step = q<<2, step>>2 {
		q4s := q << 2
		for base := 0; base < n; base += q4s {
			i1, i2, i3 := base+q, base+2*q, base+3*q
			a0r, a0i, a1r, a1i := re[base], im[base], re[i2], im[i2]
			a2r, a2i, a3r, a3i := re[i1], im[i1], re[i3], im[i3]
			t0r, t0i, t1r, t1i := a0r+a2r, a0i+a2i, a0r-a2r, a0i-a2i
			t2r, t2i, t3r, t3i := a1r+a3r, a1i+a3i, a1r-a3r, a1i-a3i
			re[base], re[i1], re[i2], re[i3] = t0r+t2r, t1r-t3i, t0r-t2r, t1r+t3i
			im[base], im[i1], im[i2], im[i3] = t0i+t2i, t1i+t3r, t0i-t2i, t1i-t3r
			for j := 1; j < q; j++ {
				j0, j1, j2, j3 := base+j, base+j+q, base+j+2*q, base+j+3*q
				k1 := j * step
				k2 := k1 << 1
				k3 := k2 + k1
				w1r, w1i, w2r, w2i, w3r, w3i := wre[k1], wim[k1], wre[k2], wim[k2], wre[k3], wim[k3]
				b0r, b0i, x1r, x1i := re[j0], im[j0], re[j2], im[j2]
				x2r, x2i, x3r, x3i := re[j1], im[j1], re[j3], im[j3]
				b1r, b1i := x1r*w1r-x1i*w1i, x1r*w1i+x1i*w1r
				b2r, b2i := x2r*w2r-x2i*w2i, x2r*w2i+x2i*w2r
				b3r, b3i := x3r*w3r-x3i*w3i, x3r*w3i+x3i*w3r
				u0r, u0i, u1r, u1i := b0r+b2r, b0i+b2i, b0r-b2r, b0i-b2i
				u2r, u2i, u3r, u3i := b1r+b3r, b1i+b3i, b1r-b3r, b1i-b3i
				re[j0], re[j1], re[j2], re[j3] = u0r+u2r, u1r-u3i, u0r-u2r, u1r+u3i
				im[j0], im[j1], im[j2], im[j3] = u0i+u2i, u1i+u3r, u0i-u2i, u1i-u3r
			}
		}
	}
}

func runCwtMorlet(x, scales []float64, nt int) []float64 {
	n := len(x)
	half := n >> 1
	ns := len(scales)
	twRe := make([]float64, n)
	twImInv := make([]float64, n)
	for k := 0; k < n; k++ {
		ang := 6.283185307179586 * float64(k) / float64(n)
		twRe[k], twImInv[k] = math.Cos(ang), math.Sin(ang)
	}
	logn := 0
	for v := n; v > 1; v >>= 1 {
		logn++
	}
	br := make([]int, n)
	for i := 0; i < n; i++ {
		r, x0 := 0, i
		for b := 0; b < logn; b++ {
			r = (r << 1) | (x0 & 1)
			x0 >>= 1
		}
		br[i] = r
	}
	xre := append([]float64(nil), x...)
	xim := make([]float64, n)
	fftRadix2Fwd(xre, xim, twRe, twImInv)
	dw := 6.283185307179586 / float64(n)
	invN := 1.0 / float64(n)
	w0 := 6.0
	adm := math.Exp(-0.5 * w0 * w0)
	norm0 := 1.8827925275534299
	out := make([]float64, ns*n)
	worker := func(s0, s1 int) {
		psi := make([]float64, half+1)
		sre := make([]float64, half+1)
		sim := make([]float64, half+1)
		wre := make([]float64, n)
		wim := make([]float64, n)
		for si := s0; si < s1; si++ {
			a := scales[si]
			step := a * dw
			cs := norm0 * math.Sqrt(a) * invN
			kLoM := int((w0 - 9.5) / step)
			if kLoM < 1 {
				kLoM = 1
			}
			kHiM := int((w0+9.5)/step) + 1
			if kHiM > half {
				kHiM = half
			}
			kHiA := int(9.5/step) + 1
			if kHiA > half {
				kHiA = half
			}
			kHi := kHiM
			if kHiA > kHi {
				kHi = kHiA
			}
			kLo := kLoM
			if kHiA > 0 {
				kLo = 1
			}
			kPk := int(w0 / step)
			if kPk < kLoM {
				kPk = kLoM
			}
			if kPk > kHiM {
				kPk = kHiM
			}
			s2 := step * step
			q := 0.0
			if s2 < 90.0 {
				q = math.Exp(-s2)
			}
			clear(psi[:kHi+1])
			if kLoM <= kHiM {
				gaussBandFwd(psi, kPk, kHiM, step, w0, cs, q)
				if kPk > kLoM {
					gaussBandBwd(psi, kPk-1, kLoM, step, w0, cs, q)
				}
			}
			if kHiA > 0 {
				gaussBandFwd(psi, 1, kHiA, step, 0.0, -cs*adm, q)
			}
			clear(sre)
			clear(sim)
			for k := kLo; k <= kHi; k++ {
				p := psi[k]
				sre[k] = xre[k] * p
				sim[k] = xim[k] * p
			}
			cwtR4Ifft(sre, sim, br, twRe, twImInv, wre, wim)
			off := si * n
			for k := 0; k < n; k++ {
				out[off+k] = wre[k] + 0.5*wim[k]
			}
		}
	}
	if nt <= 1 {
		worker(0, ns)
	} else {
		var wg sync.WaitGroup
		for i := 0; i < nt; i++ {
			s0, s1 := (i*ns)/nt, ((i+1)*ns)/nt
			wg.Add(1)
			go func(a, b int) { defer wg.Done(); worker(a, b) }(s0, s1)
		}
		wg.Wait()
	}
	return out
}

func main() {
	if len(os.Args) < 4 {
		os.Exit(2)
	}
	wl, dir := os.Args[1], os.Args[2]
	reps, _ := strconv.Atoi(os.Args[3])
	if reps < 1 {
		reps = 1
	}
	times := make([]float64, reps)
	var out []float64
	switch wl {
	case "dwt1d":
		x := readBin(dir, "x1d.bin")
		out = runDwt1d(x)
		for r := 0; r < reps; r++ {
			t0 := time.Now()
			out = runDwt1d(x)
			times[r] = float64(time.Since(t0).Nanoseconds()) * 1e-6
		}
	case "cdf97_2d", "cdf97_2d_8c":
		img := readBin(dir, "img2d.bin")
		nt := 1
		if wl == "cdf97_2d_8c" {
			nt = 8
		}
		out = runCdf972d(img, 1024, 1024, 4, nt)
		for r := 0; r < reps; r++ {
			t0 := time.Now()
			out = runCdf972d(img, 1024, 1024, 4, nt)
			times[r] = float64(time.Since(t0).Nanoseconds()) * 1e-6
		}
	case "cwt_morlet", "cwt_morlet_8c":
		x := readBin(dir, "xcwt.bin")
		sc := readBin(dir, "scales.bin")
		nt := 1
		if wl == "cwt_morlet_8c" {
			nt = 8
		}
		out = runCwtMorlet(x, sc, nt)
		for r := 0; r < reps; r++ {
			t0 := time.Now()
			out = runCwtMorlet(x, sc, nt)
			times[r] = float64(time.Since(t0).Nanoseconds()) * 1e-6
		}
	default:
		os.Exit(2)
	}
	sort.Float64s(times)
	writeBin(dir, wl, out)
	fmt.Printf("RESULT %s %.6f %d\n", wl, times[reps/2], qcheck(out))
}
