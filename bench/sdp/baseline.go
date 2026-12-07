// Go arm for the 6-language SDP benchmark (identical contiguous algorithms, GOAMD64=v3).
package main

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"time"
)

const (
	sdpEps   = 2.220446049250313e-16
	sqrt2    = 1.4142135623730951
	invSqrt2 = 0.7071067811865475
)

func mixVal(h int64, x, scale float64) int64 {
	v := scale * x
	var q int64
	if v < 0.0 {
		q = int64(v - 0.5)
	} else {
		q = int64(v + 0.5)
	}
	return (h*65599 + q) & 2147483647
}

func dotN(a, b []float64) float64 {
	s := 0.0
	for i := 0; i < len(a); i++ {
		s += a[i] * b[i]
	}
	return s
}

func norm2N(a []float64) float64 {
	return math.Sqrt(dotN(a, a))
}

func normInfN(a []float64) float64 {
	m := 0.0
	for _, x := range a {
		v := math.Abs(x)
		if v > m {
			m = v
		}
	}
	return m
}

func hypotSafe(a, b float64) float64 {
	aa, bb := math.Abs(a), math.Abs(b)
	hi, lo := aa, bb
	if bb > aa {
		hi, lo = bb, aa
	}
	if hi == 0.0 {
		return 0.0
	}
	r := lo / hi
	return hi * math.Sqrt(1.0+r*r)
}

func clamp(x, lo, hi float64) float64 {
	if x < lo {
		return lo
	}
	if x > hi {
		return hi
	}
	return x
}

func symMat(n int, seed int64) []float64 {
	dst := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := i; j < n; j++ {
			k := int64(i)*131 + int64(j)*17 + seed
			h := ((k ^ (k >> 7)) * 2654435761) & 2147483647
			v := float64(h%20001)/10000.0 - 1.0
			if i == j {
				dst[i*n+i] = 2.0 * v
			} else {
				dst[i*n+j] = v
				dst[j*n+i] = v
			}
		}
	}
	return dst
}

func svec(mat []float64, n int) []float64 {
	out := make([]float64, n*(n+1)/2)
	k := 0
	for i := 0; i < n; i++ {
		out[k] = mat[i*n+i]
		k++
		for j := i + 1; j < n; j++ {
			out[k] = sqrt2 * 0.5 * (mat[i*n+j] + mat[j*n+i])
			k++
		}
	}
	return out
}

func smat(v, out []float64, n int) {
	k := 0
	for i := 0; i < n; i++ {
		out[i*n+i] = v[k]
		k++
		for j := i + 1; j < n; j++ {
			val := invSqrt2 * v[k]
			k++
			out[i*n+j] = val
			out[j*n+i] = val
		}
	}
}

func symEigQT(mat, d, qt []float64, n int) {
	nn := n * n
	z := make([]float64, nn)
	e := make([]float64, n)
	hs := make([]float64, n)
	for i := 0; i < n; i++ {
		z[i*n+i] = mat[i*n+i]
		for j := i + 1; j < n; j++ {
			avg := 0.5 * (mat[i*n+j] + mat[j*n+i])
			z[i*n+j] = avg
			z[j*n+i] = avg
		}
	}
	for i := n - 1; i >= 1; i-- {
		l := i - 1
		if l == 0 {
			e[1] = z[n]
			hs[1] = 0.0
			continue
		}
		sc := 0.0
		ibase := i * n
		for k := 0; k <= l; k++ {
			sc += math.Abs(z[ibase+k])
		}
		if !(sc > 1e-300) {
			e[i] = 0.0
			hs[i] = 0.0
			continue
		}
		h0 := 0.0
		for k := 0; k <= l; k++ {
			v := z[ibase+k] / sc
			z[ibase+k] = v
			h0 += v * v
		}
		f := z[ibase+l]
		g := -math.Sqrt(h0)
		if f < 0.0 {
			g = math.Sqrt(h0)
		}
		e[i] = sc * g
		h := h0 - f*g
		z[ibase+l] = f - g
		for k := 0; k <= l; k++ {
			e[k] = 0.0
		}
		for j := 0; j <= l; j++ {
			jbase := j * n
			uj := z[ibase+j]
			s := z[jbase+j] * uj
			for k := 0; k < j; k++ {
				ajk := z[jbase+k]
				s += ajk * z[ibase+k]
				e[k] += ajk * uj
			}
			e[j] += s
		}
		invH := 1.0 / h
		fdot := 0.0
		for k := 0; k <= l; k++ {
			e[k] *= invH
			fdot += z[ibase+k] * e[k]
		}
		hh := fdot / (2.0 * h)
		for k := 0; k <= l; k++ {
			e[k] -= hh * z[ibase+k]
		}
		for j := 0; j <= l; j++ {
			jbase := j * n
			fj, gj := z[ibase+j], e[j]
			for k := 0; k <= j; k++ {
				z[jbase+k] -= fj*e[k] + gj*z[ibase+k]
			}
		}
		hs[i] = h
	}
	for k := 0; k < n; k++ {
		d[k] = z[k*n+k]
	}
	for k := 0; k < n-1; k++ {
		e[k] = e[k+1]
	}
	e[n-1] = 0.0
	for k := 0; k < nn; k++ {
		qt[k] = 0.0
	}
	for i := 0; i < n; i++ {
		qt[i*n+i] = 1.0
	}
	for i := 2; i < n; i++ {
		if hs[i] == 0.0 {
			continue
		}
		invH := 1.0 / hs[i]
		ui := z[i*n : i*n+i]
		for j := 0; j < i; j++ {
			qj := qt[j*n : j*n+i]
			g := 0.0
			for k := 0; k < i; k++ {
				g += qj[k] * ui[k]
			}
			fac := g * invH
			for k := 0; k < i; k++ {
				qj[k] -= fac * ui[k]
			}
		}
	}
	for l := 0; l < n; l++ {
		for iter := 0; iter < 80; iter++ {
			m := l
			for m < n-1 {
				dd := math.Abs(d[m]) + math.Abs(d[m+1])
				if math.Abs(e[m]) <= sdpEps*dd {
					break
				}
				m++
			}
			if m == l {
				break
			}
			g0 := (d[l+1] - d[l]) / (2.0 * e[l])
			r0 := hypotSafe(g0, 1.0)
			if g0 < 0.0 {
				r0 = -r0
			}
			g := d[m] - d[l] + e[l]/(g0+r0)
			s, c, p := 1.0, 1.0, 0.0
			broke := false
			for i := m - 1; i >= l; i-- {
				f := s * e[i]
				b := c * e[i]
				r := hypotSafe(f, g)
				e[i+1] = r
				if r == 0.0 {
					d[i+1] -= p
					e[m] = 0.0
					broke = true
					break
				}
				s = f / r
				c = g / r
				g1 := d[i+1] - p
				r2 := (d[i]-g1)*s + 2.0*c*b
				p = s * r2
				d[i+1] = g1 + p
				g = c*r2 - b
				qi := qt[i*n : (i+1)*n]
				qi1 := qt[(i+1)*n : (i+2)*n]
				for k := 0; k < n; k++ {
					q0, q1 := qi[k], qi1[k]
					qi[k] = c*q0 - s*q1
					qi1[k] = s*q0 + c*q1
				}
			}
			if !broke {
				d[l] -= p
				e[l] = g
				e[m] = 0.0
			}
		}
	}
	for i := 0; i < n-1; i++ {
		best := i
		for j := i + 1; j < n; j++ {
			if d[j] < d[best] {
				best = j
			}
		}
		if best != i {
			d[i], d[best] = d[best], d[i]
			b0, b1 := i*n, best*n
			for k := 0; k < n; k++ {
				qt[b0+k], qt[b1+k] = qt[b1+k], qt[b0+k]
			}
		}
	}
}

func projectPsdMat(mat, pos []float64, n int) {
	d := make([]float64, n)
	qt := make([]float64, n*n)
	symEigQT(mat, d, qt, n)
	npos := 0
	for r := 0; r < n; r++ {
		if d[r] > 0.0 {
			npos++
		}
	}
	if npos == 0 {
		for k := range pos {
			pos[k] = 0.0
		}
	} else if npos == n {
		copy(pos, mat)
	} else if npos*2 <= n {
		for k := range pos {
			pos[k] = 0.0
		}
		for r := 0; r < n; r++ {
			if d[r] <= 0.0 {
				continue
			}
			qr := qt[r*n : (r+1)*n]
			for i := 0; i < n; i++ {
				w := d[r] * qr[i]
				ibase := i * n
				for j := i; j < n; j++ {
					pos[ibase+j] += w * qr[j]
				}
			}
		}
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				pos[j*n+i] = pos[i*n+j]
			}
		}
	} else {
		copy(pos, mat)
		for r := 0; r < n; r++ {
			if d[r] >= 0.0 {
				continue
			}
			lam := -d[r]
			qr := qt[r*n : (r+1)*n]
			for i := 0; i < n; i++ {
				w := lam * qr[i]
				ibase := i * n
				for j := i; j < n; j++ {
					pos[ibase+j] += w * qr[j]
				}
			}
		}
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				pos[j*n+i] = pos[i*n+j]
			}
		}
	}
}

func projectPsdSvec(v, out []float64, n int, matBuf, dBuf, qtBuf []float64) {
	smat(v, matBuf, n)
	symEigQT(matBuf, dBuf, qtBuf, n)
	npos := 0
	for r := 0; r < n; r++ {
		if dBuf[r] > 0.0 {
			npos++
		}
	}
	if npos == 0 {
		for k := range out {
			out[k] = 0.0
		}
	} else if npos == n {
		copy(out, v)
	} else if npos*2 <= n {
		for k := range out {
			out[k] = 0.0
		}
		for r := 0; r < n; r++ {
			if dBuf[r] <= 0.0 {
				continue
			}
			qr := qtBuf[r*n : (r+1)*n]
			k := 0
			for i := 0; i < n; i++ {
				w := dBuf[r] * qr[i]
				w2 := sqrt2 * w
				out[k] += w * qr[i]
				k++
				for j := i + 1; j < n; j++ {
					out[k] += w2 * qr[j]
					k++
				}
			}
		}
	} else {
		copy(out, v)
		for r := 0; r < n; r++ {
			if dBuf[r] >= 0.0 {
				continue
			}
			lam := -dBuf[r]
			qr := qtBuf[r*n : (r+1)*n]
			k := 0
			for i := 0; i < n; i++ {
				w := lam * qr[i]
				w2 := sqrt2 * w
				out[k] += w * qr[i]
				k++
				for j := i + 1; j < n; j++ {
					out[k] += w2 * qr[j]
					k++
				}
			}
		}
	}
}

func cholFactor(a, l []float64, n int) bool {
	for k := range l {
		l[k] = 0.0
	}
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			s := a[i*n+j]
			for k := 0; k < j; k++ {
				s -= l[i*n+k] * l[j*n+k]
			}
			l[i*n+j] = s / l[j*n+j]
		}
		d := a[i*n+i]
		for k := 0; k < i; k++ {
			d -= l[i*n+k] * l[i*n+k]
		}
		if !(d > 0.0) {
			return false
		}
		l[i*n+i] = math.Sqrt(d)
	}
	return true
}

func cholSolve(l, rhs, x []float64, n int) {
	copy(x, rhs)
	for i := 0; i < n; i++ {
		s := x[i]
		for k := 0; k < i; k++ {
			s -= l[i*n+k] * x[k]
		}
		x[i] = s / l[i*n+i]
	}
	for i := n - 1; i >= 0; i-- {
		s := x[i]
		for k := i + 1; k < n; k++ {
			s -= l[k*n+i] * x[k]
		}
		x[i] = s / l[i*n+i]
	}
}

func cholInv(l, inv []float64, n int) {
	ej := make([]float64, n)
	col := make([]float64, n)
	for j := 0; j < n; j++ {
		for k := range ej {
			ej[k] = 0.0
		}
		ej[j] = 1.0
		cholSolve(l, ej, col, n)
		for i := 0; i < n; i++ {
			inv[i*n+j] = col[i]
		}
	}
}

func solveLMat(l, b, y []float64, n int) {
	copy(y, b)
	for i := 0; i < n; i++ {
		for k := 0; k < i; k++ {
			lik := l[i*n+k]
			if lik == 0.0 {
				continue
			}
			for j := 0; j < n; j++ {
				y[i*n+j] -= lik * y[k*n+j]
			}
		}
		invd := 1.0 / l[i*n+i]
		for j := 0; j < n; j++ {
			y[i*n+j] *= invd
		}
	}
}

func stepMaxCong(l, dm []float64, n int) float64 {
	nn := n * n
	y := make([]float64, nn)
	yt := make([]float64, nn)
	g := make([]float64, nn)
	d := make([]float64, n)
	qt := make([]float64, nn)
	solveLMat(l, dm, y, n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			yt[j*n+i] = y[i*n+j]
		}
	}
	solveLMat(l, yt, g, n)
	symEigQT(g, d, qt, n)
	if d[0] < 0.0 {
		return math.Min(1.0, -1.0/d[0])
	}
	return 1.0
}

func matmulSymR(a, bsym, dst []float64, n int) {
	for i := 0; i < n; i++ {
		ai := a[i*n : (i+1)*n]
		for j := 0; j < n; j++ {
			dst[i*n+j] = dotN(ai, bsym[j*n:(j+1)*n])
		}
	}
}

type admmProb struct {
	n, m, p int
	rptr    []int
	cols    []int
	vals    []float64
	cSv     []float64
	bVec    []float64
}

func runAdmm48(pr *admmProb) int64 {
	n, m, p, nnz := pr.n, pr.m, pr.p, len(pr.vals)
	aEq := append([]float64(nil), pr.vals...)
	dRow := make([]float64, m)
	for i := range dRow {
		dRow[i] = 1.0
	}
	eCone := 1.0
	for sw := 0; sw < 5; sw++ {
		for i := 0; i < m; i++ {
			ss := 0.0
			for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
				ss += aEq[k] * aEq[k]
			}
			rn := math.Sqrt(ss)
			if rn > 1e-8 {
				sc := clamp(1.0/math.Sqrt(rn), 1e-4, 1e4)
				for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
					aEq[k] *= sc
				}
				dRow[i] *= sc
			}
		}
		crms := norm2N(aEq) / math.Sqrt(float64(p))
		if crms > 1e-8 {
			es := clamp(1.0/math.Sqrt(crms), 1e-4, 1e4)
			for k := 0; k < nnz; k++ {
				aEq[k] *= es
			}
			eCone *= es
		}
	}
	bEq := make([]float64, m)
	for i := 0; i < m; i++ {
		bEq[i] = dRow[i] * pr.bVec[i]
	}
	nb := norm2N(bEq)
	sigB := 1.0
	if nb > 1e-8 {
		sigB = clamp(1.0/nb, 1e-4, 1e4)
	}
	for i := range bEq {
		bEq[i] *= sigB
	}
	cEq := make([]float64, p)
	for i := 0; i < p; i++ {
		cEq[i] = pr.cSv[i] * eCone
	}
	nc := norm2N(cEq)
	sigC := 1.0
	if nc > 1e-8 {
		sigC = clamp(1.0/nc, 1e-4, 1e4)
	}
	for i := range cEq {
		cEq[i] *= sigC
	}

	kmat := make([]float64, m*m)
	for i := 0; i < m; i++ {
		for j := i; j < m; j++ {
			ka, ha := pr.rptr[i], pr.rptr[i+1]
			kb, hb := pr.rptr[j], pr.rptr[j+1]
			s := 0.0
			for ka < ha && kb < hb {
				ca, cb := pr.cols[ka], pr.cols[kb]
				if ca == cb {
					s += aEq[ka] * aEq[kb]
					ka++
					kb++
				} else if ca < cb {
					ka++
				} else {
					kb++
				}
			}
			if i == j {
				kmat[i*m+i] = 1.0 + s
			} else {
				kmat[i*m+j] = s
				kmat[j*m+i] = s
			}
		}
	}
	lk := make([]float64, m*m)
	cholFactor(kmat, lk, m)

	gy := make([]float64, m)
	gx := append([]float64(nil), cEq...)
	rhsY := make([]float64, m)
	for i := 0; i < m; i++ {
		d := 0.0
		for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
			d += aEq[k] * cEq[pr.cols[k]]
		}
		rhsY[i] = -bEq[i] - d
	}
	cholSolve(lk, rhsY, gy, m)
	for i := 0; i < m; i++ {
		yi := gy[i]
		for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
			gx[pr.cols[k]] += yi * aEq[k]
		}
	}
	gam := 1.0 - dotN(bEq, gy) + dotN(cEq, gx)
	bnorm := normInfN(pr.bVec)
	cnorm := norm2N(pr.cSv)

	nv := m + p + 1
	z := make([]float64, nv)
	z[m+p] = 1.0
	zPrev := append([]float64(nil), z...)
	gPrev := make([]float64, nv)
	tzSafe := append([]float64(nil), z...)
	gnSafe := 1.0
	tz := make([]float64, nv)
	g := make([]float64, nv)
	x := make([]float64, p)
	s := make([]float64, p)
	wx := make([]float64, p)
	qy := make([]float64, m)
	qx := make([]float64, p)
	matBuf := make([]float64, n*n)
	dBuf := make([]float64, n)
	qtBuf := make([]float64, n*n)
	var dzH, dgH [][]float64
	triedAA := false

	for it := 0; it <= 5000; it++ {
		y := z[0:m]
		zx := z[m : m+p]
		zt := z[m+p]
		projectPsdSvec(zx, x, n, matBuf, dBuf, qtBuf)
		for i := 0; i < p; i++ {
			s[i] = x[i] - zx[i]
			wx[i] = x[i] + s[i]
		}
		tau := math.Max(0.0, zt)
		kap := tau - zt
		for i := 0; i < m; i++ {
			d := 0.0
			for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
				d += aEq[k] * wx[pr.cols[k]]
			}
			rhsY[i] = y[i] - d
		}
		cholSolve(lk, rhsY, qy, m)
		copy(qx, wx)
		for i := 0; i < m; i++ {
			yi := qy[i]
			for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
				qx[pr.cols[k]] += yi * aEq[k]
			}
		}
		tt := (tau + kap - dotN(bEq, qy) + dotN(cEq, qx)) / gam
		for i := 0; i < m; i++ {
			tz[i] = 1.5*(qy[i]-tt*gy[i]) - 0.5*y[i]
		}
		for i := 0; i < p; i++ {
			tz[m+i] = zx[i] + 1.5*((qx[i]-tt*gx[i])-x[i])
		}
		tz[m+p] = zt + 1.5*(tt-tau)
		for i := 0; i < nv; i++ {
			g[i] = tz[i] - z[i]
		}
		gn := norm2N(g)
		if triedAA && gn > 1.2*gnSafe {
			copy(z, tzSafe)
			dzH = nil
			dgH = nil
			triedAA = false
			it--
			continue
		}
		if it == 5000 || (it > 0 && it%25 == 0) {
			if tau > 1e-6*math.Max(1.0, kap) {
				sx := eCone / (sigB * tau)
				sy := 1.0 / (sigC * tau)
				ss := 1.0 / (sigC * eCone * tau)
				rpMax := 0.0
				for i := 0; i < m; i++ {
					d := 0.0
					for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
						d += pr.vals[k] * (x[pr.cols[k]] * sx)
					}
					if r := math.Abs(d - pr.bVec[i]); r > rpMax {
						rpMax = r
					}
				}
				for i := 0; i < p; i++ {
					qx[i] = s[i]*ss - pr.cSv[i]
				}
				for i := 0; i < m; i++ {
					yi := dRow[i] * y[i] * sy
					for k := pr.rptr[i]; k < pr.rptr[i+1]; k++ {
						qx[pr.cols[k]] += yi * pr.vals[k]
					}
				}
				relP := rpMax / (1.0 + bnorm)
				relD := norm2N(qx) / (1.0 + cnorm)
				pobj := dotN(pr.cSv, x) * sx
				dobj, ysum := 0.0, 0.0
				for i := 0; i < m; i++ {
					yi := dRow[i] * y[i] * sy
					dobj += pr.bVec[i] * yi
					ysum += yi
				}
				relG := math.Abs(pobj-dobj) / (1.0 + math.Abs(pobj) + math.Abs(dobj))
				if relP <= 1e-6 && relD <= 1e-6 && relG <= 1e-6 {
					trX := 0.0
					idx := 0
					for i := 0; i < n; i++ {
						trX += x[idx] * sx
						idx += n - i
					}
					h := mixVal(19, pobj, 1e3)
					h = mixVal(h, dobj, 1e3)
					h = mixVal(h, trX, 1e3)
					return mixVal(h, ysum, 1e3)
				}
			}
		}
		if it > 0 {
			dz := make([]float64, nv)
			dg := make([]float64, nv)
			for i := 0; i < nv; i++ {
				dz[i] = z[i] - zPrev[i]
				dg[i] = g[i] - gPrev[i]
			}
			dzH = append([][]float64{dz}, dzH...)
			dgH = append([][]float64{dg}, dgH...)
			if len(dzH) > 8 {
				dzH = dzH[:8]
				dgH = dgH[:8]
			}
		}
		copy(zPrev, z)
		copy(gPrev, g)
		copy(tzSafe, tz)
		gnSafe = gn
		triedAA = false
		hk := len(dgH)
		if hk > 0 {
			gm := make([]float64, hk*hk)
			gl := make([]float64, hk*hk)
			rhsAA := make([]float64, hk)
			gamAA := make([]float64, hk)
			tr := 0.0
			for i := 0; i < hk; i++ {
				rhsAA[i] = dotN(dgH[i], g)
				for j := i; j < hk; j++ {
					d := dotN(dgH[i], dgH[j])
					gm[i*hk+j] = d
					gm[j*hk+i] = d
				}
				tr += gm[i*hk+i]
			}
			reg := 1e-12 * (tr + 1e-16)
			for i := 0; i < hk; i++ {
				gm[i*hk+i] += reg
			}
			if cholFactor(gm, gl, hk) {
				cholSolve(gl, rhsAA, gamAA, hk)
				copy(z, tz)
				for j := 0; j < hk; j++ {
					gj := gamAA[j]
					for i := 0; i < nv; i++ {
						z[i] -= gj * (dzH[j][i] + dgH[j][i])
					}
				}
				triedAA = true
			} else {
				copy(z, tz)
				dzH = nil
				dgH = nil
			}
		} else {
			copy(z, tz)
		}
		unorm := norm2N(z)
		if unorm > 1e3 || (unorm > 0.0 && unorm < 1e-3) {
			scU := 10.0 / unorm
			for i := 0; i < nv; i++ {
				z[i] *= scU
				zPrev[i] *= scU
				gPrev[i] *= scU
				tzSafe[i] *= scU
			}
			gnSafe *= scU
			for j := range dzH {
				for i := 0; i < nv; i++ {
					dzH[j][i] *= scU
					dgH[j][i] *= scU
				}
			}
		}
	}
	return 0
}

func runIpm20(cMat, amats, bVec []float64, n, m int) int64 {
	nn := n * n
	bnorm := normInfN(bVec)
	cnorm := norm2N(cMat)
	amax, bp0 := 0.0, 1.0
	for i := 0; i < m; i++ {
		an := norm2N(amats[i*nn : (i+1)*nn])
		if an > amax {
			amax = an
		}
		if r := (1.0 + math.Abs(bVec[i])) / (1.0 + an); r > bp0 {
			bp0 = r
		}
	}
	bp := math.Max(1.0, math.Sqrt(float64(n))*bp0)
	bd := math.Max(1.0, math.Max(cnorm, amax))
	x := make([]float64, nn)
	s := make([]float64, nn)
	y := make([]float64, m)
	for i := 0; i < n; i++ {
		x[i*n+i] = bp
		s[i*n+i] = bd
	}

	rp := make([]float64, m)
	rd := make([]float64, nn)
	lx := make([]float64, nn)
	lxt := make([]float64, nn)
	ls := make([]float64, nn)
	sinv := make([]float64, nn)
	bmats := make([]float64, m*nn)
	tj := make([]float64, nn)
	mmat := make([]float64, m*m)
	lm := make([]float64, m*m)
	xrd := make([]float64, nn)
	tmp := make([]float64, nn)
	wbuf := make([]float64, nn)
	hvec := make([]float64, m)
	dyA := make([]float64, m)
	dsA := make([]float64, nn)
	dxA := make([]float64, nn)
	dxds := make([]float64, nn)
	dy := make([]float64, m)
	ds := make([]float64, nn)
	dx := make([]float64, nn)

	for it := 0; it <= 80; it++ {
		for i := 0; i < m; i++ {
			rp[i] = bVec[i] - dotN(amats[i*nn:(i+1)*nn], x)
		}
		for k := 0; k < nn; k++ {
			rd[k] = cMat[k] - s[k]
		}
		for i := 0; i < m; i++ {
			yi := y[i]
			if yi == 0.0 {
				continue
			}
			ai := amats[i*nn : (i+1)*nn]
			for k := 0; k < nn; k++ {
				rd[k] -= yi * ai[k]
			}
		}
		pobj := dotN(cMat, x)
		dobj := dotN(bVec, y)
		comp := dotN(x, s)
		mu := math.Max(0.0, comp) / float64(n)
		relP := normInfN(rp) / (1.0 + bnorm)
		relD := norm2N(rd) / (1.0 + cnorm)
		objSc := math.Max(1.0, 0.05*(math.Abs(pobj)+math.Abs(dobj)))
		relG := math.Abs(pobj-dobj) / objSc
		relC := math.Abs(comp) / objSc
		if relP <= 1e-10 && relD <= 1e-10 && relG <= 1e-10 && relC <= 2e-10 {
			h := mixVal(19, pobj, 1e8)
			h = mixVal(h, dobj, 1e8)
			for i := 0; i < m; i++ {
				h = mixVal(h, y[i], 1e4)
			}
			for i := 0; i < n; i++ {
				h = mixVal(h, x[i*n+i], 1e4)
			}
			return h
		}
		cholFactor(x, lx, n)
		cholFactor(s, ls, n)
		cholInv(ls, sinv, n)
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				lxt[j*n+i] = lx[i*n+j]
			}
		}
		for j := 0; j < m; j++ {
			solveLMat(ls, amats[j*nn:(j+1)*nn], tj, n)
			bj := bmats[j*nn : (j+1)*nn]
			for r := 0; r < n; r++ {
				for c := 0; c < n; c++ {
					acc := 0.0
					for k := c; k < n; k++ {
						acc += tj[r*n+k] * lxt[c*n+k]
					}
					bj[r*n+c] = acc
				}
			}
		}
		for i := 0; i < m; i++ {
			for j := i; j < m; j++ {
				d := dotN(bmats[i*nn:(i+1)*nn], bmats[j*nn:(j+1)*nn])
				mmat[i*m+j] = d
				mmat[j*m+i] = d
			}
		}
		cholFactor(mmat, lm, m)

		matmulSymR(x, rd, xrd, n)
		matmulSymR(xrd, sinv, tmp, n)
		for k := 0; k < nn; k++ {
			wbuf[k] = -x[k] - tmp[k]
		}
		for i := 0; i < m; i++ {
			hvec[i] = rp[i] - dotN(amats[i*nn:(i+1)*nn], wbuf)
		}
		cholSolve(lm, hvec, dyA, m)
		copy(dsA, rd)
		for i := 0; i < m; i++ {
			ai := amats[i*nn : (i+1)*nn]
			yi := dyA[i]
			for k := 0; k < nn; k++ {
				dsA[k] -= yi * ai[k]
			}
		}
		matmulSymR(x, dsA, wbuf, n)
		matmulSymR(wbuf, sinv, tmp, n)
		for k := 0; k < nn; k++ {
			wbuf[k] = -x[k] - tmp[k]
		}
		for i := 0; i < n; i++ {
			dxA[i*n+i] = wbuf[i*n+i]
			for j := i + 1; j < n; j++ {
				avg := 0.5 * (wbuf[i*n+j] + wbuf[j*n+i])
				dxA[i*n+j] = avg
				dxA[j*n+i] = avg
			}
		}
		apA := stepMaxCong(lx, dxA, n)
		adA := stepMaxCong(ls, dsA, n)
		muA := 0.0
		for k := 0; k < nn; k++ {
			muA += (x[k] + apA*dxA[k]) * (s[k] + adA*dsA[k])
		}
		muA = math.Max(0.0, muA) / float64(n)
		rat := 0.0
		if mu > 0.0 {
			rat = math.Min(1.0, muA/mu)
		}
		sig0 := math.Min(0.8, rat*rat*rat)
		amin := math.Min(apA, adA)
		sigma := sig0
		eta := 1.0
		if amin < 0.1 {
			sigma = math.Max(sig0, 0.25)
			eta = apA * adA
		}

		matmulSymR(dxA, dsA, dxds, n)
		for k := 0; k < nn; k++ {
			wbuf[k] = xrd[k] + eta*dxds[k]
		}
		matmulSymR(wbuf, sinv, tmp, n)
		smu := sigma * mu
		for k := 0; k < nn; k++ {
			wbuf[k] = smu*sinv[k] - x[k] - tmp[k]
		}
		for i := 0; i < m; i++ {
			hvec[i] = rp[i] - dotN(amats[i*nn:(i+1)*nn], wbuf)
		}
		cholSolve(lm, hvec, dy, m)
		copy(ds, rd)
		for i := 0; i < m; i++ {
			ai := amats[i*nn : (i+1)*nn]
			yi := dy[i]
			for k := 0; k < nn; k++ {
				ds[k] -= yi * ai[k]
			}
		}
		matmulSymR(x, ds, wbuf, n)
		for k := 0; k < nn; k++ {
			wbuf[k] += eta * dxds[k]
		}
		matmulSymR(wbuf, sinv, tmp, n)
		for k := 0; k < nn; k++ {
			wbuf[k] = smu*sinv[k] - x[k] - tmp[k]
		}
		for i := 0; i < n; i++ {
			dx[i*n+i] = wbuf[i*n+i]
			for j := i + 1; j < n; j++ {
				avg := 0.5 * (wbuf[i*n+j] + wbuf[j*n+i])
				dx[i*n+j] = avg
				dx[j*n+i] = avg
			}
		}
		apM := stepMaxCong(lx, dx, n)
		adM := stepMaxCong(ls, ds, n)
		gam := 0.98
		if math.Min(apM, adM) > 0.5 {
			gam = 0.99
		}
		ap := math.Min(1.0, gam*apM)
		ad := math.Min(1.0, gam*adM)
		for k := 0; k < nn; k++ {
			x[k] += ap * dx[k]
			s[k] += ad * ds[k]
		}
		for i := 0; i < m; i++ {
			y[i] += ad * dy[i]
		}
	}
	return 0
}

func runPsdBatch(mats []float64, cnt, n int) int64 {
	nn := n * n
	pos := make([]float64, nn)
	var h int64 = 19
	for b := 0; b < cnt; b++ {
		projectPsdMat(mats[b*nn:(b+1)*nn], pos, n)
		tr := 0.0
		for i := 0; i < n; i++ {
			tr += pos[i*n+i]
		}
		fn := norm2N(pos)
		h = mixVal(mixVal(h, tr, 1e6), fn, 1e6)
	}
	return h
}

func main() {
	if len(os.Args) != 4 {
		os.Exit(2)
	}
	job := os.Args[1]
	reps, err1 := strconv.Atoi(os.Args[2])
	warm, err2 := strconv.Atoi(os.Args[3])
	if err1 != nil || err2 != nil || reps <= 0 || warm < 0 {
		os.Exit(2)
	}

	n48 := 48
	c48 := make([]float64, n48*n48)
	for i := 0; i < n48; i++ {
		v1 := (i + 1) % n48
		v2 := (i + 3) % n48
		v3 := (i*7 + 17) % n48
		if v3 == i {
			v3 = (i + 2) % n48
		}
		ws := [3]float64{
			1.0 + 0.25*float64((i+17)%5),
			0.5 + 0.3*float64((i*3+1)%7),
			0.75 + 0.2*float64((i*5+2)%6),
		}
		vs := [3]int{v1, v2, v3}
		for e := 0; e < 3; e++ {
			q := 0.25 * ws[e]
			v := vs[e]
			c48[i*n48+i] -= q
			c48[v*n48+v] -= q
			c48[i*n48+v] += q
			c48[v*n48+i] += q
		}
	}
	rptr := make([]int, n48+1)
	cols := make([]int, n48)
	vals := make([]float64, n48)
	b48 := make([]float64, n48)
	diagK := 0
	for i := 0; i < n48; i++ {
		rptr[i] = i
		cols[i] = diagK
		vals[i] = 1.0
		b48[i] = 1.0
		diagK += n48 - i
	}
	rptr[n48] = n48
	pr48 := admmProb{n: n48, m: n48, p: n48 * (n48 + 1) / 2, rptr: rptr, cols: cols, vals: vals, cSv: svec(c48, n48), bVec: b48}

	n20, m24, nn20 := 20, 24, 400
	a24 := make([]float64, m24*nn20)
	for i := 0; i < m24; i++ {
		copy(a24[i*nn20:], symMat(n20, 100+int64(i)*37))
	}
	xt := symMat(n20, 7)
	st := symMat(n20, 13)
	for k := 0; k < nn20; k++ {
		xt[k] *= 0.05
		st[k] *= 0.05
	}
	for i := 0; i < n20; i++ {
		xt[i*n20+i] += 1.5
		st[i*n20+i] += 1.5
	}
	b24 := make([]float64, m24)
	c20 := append([]float64(nil), st...)
	for i := 0; i < m24; i++ {
		ai := a24[i*nn20 : (i+1)*nn20]
		b24[i] = dotN(ai, xt)
		yi := float64((i*13+7)%19)/10.0 - 0.9
		for k := 0; k < nn20; k++ {
			c20[k] += yi * ai[k]
		}
	}

	batch32 := make([]float64, 200*1024)
	for i := 0; i < 200; i++ {
		copy(batch32[i*1024:], symMat(32, 500+int64(i)*19))
	}

	var ck int64
	runOne := func() int64 {
		switch job {
		case "admm_maxcut48":
			return runAdmm48(&pr48)
		case "ipm_dense20":
			return runIpm20(c20, a24, b24, n20, m24)
		case "psd_proj32":
			return runPsdBatch(batch32, 200, 32)
		default:
			os.Exit(2)
			return 0
		}
	}
	for r := 0; r < warm; r++ {
		ck = runOne()
	}
	t0 := time.Now()
	for r := 0; r < reps; r++ {
		ck = runOne()
	}
	ms := float64(time.Since(t0).Nanoseconds()) / (1e6 * float64(reps))
	fmt.Printf("WORKLOAD %s MS %.6f CHECKSUM %d\n", job, ms, ck)
}
