// Exact apples-to-apples Go baseline for the six-language BVP collocation benchmark.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

const (
	piVal = 3.141592653589793
	fdEps = 1.4901161193847656e-8
	lobT1 = 0.17267316464601143
	lobT3 = 0.8273268353539886
)

func digestVec(v []float64) uint32 {
	var h uint32 = 2166136261
	for _, val := range v {
		x := val * 1.0e5
		var q int64
		if x < 0.0 {
			q = int64(x - 0.5)
		} else {
			q = int64(x + 0.5)
		}
		u := uint64(q)
		for b := 0; b < 4; b++ {
			h = (h ^ uint32(u&0xff)) * 16777619
			u >>= 8
		}
	}
	return h
}

func lcgNext(s int64) int64 {
	return (s*1664525 + 1013904223) % 2147483648
}

func fillRand(v []float64, s int64) int64 {
	for i := range v {
		s = lcgNext(s)
		v[i] = float64(s%20001)/10000.0 - 1.0
	}
	return s
}

func pow2InvScale(amax float64) float64 {
	if !(amax > 0.0) || math.IsNaN(amax) || math.IsInf(amax, 0) {
		return 0.0
	}
	_, exp := math.Frexp(amax)
	e := 1 - exp
	if e > 1020 { e = 1020 }
	if e < -1020 { e = -1020 }
	return math.Ldexp(1.0, e)
}

type abdFactor struct {
	m, n, k      int
	u, l         []float64
	fin          []float64
	piv          []int
	dRow, dCol   []float64
}

func abdFactorize(a, b, c, ga, gb, gp []float64, m, n, k int) (*abdFactor, bool) {
	nk := n + k
	rp := n + nk
	cp := n + rp
	m1 := m - 1
	nvars := (m+1)*n + k
	uRows := 0
	if m > 1 { uRows = m1*n + rp }
	u := make([]float64, uRows*cp)
	l := make([]float64, m1*n*nk)
	fin := make([]float64, rp*rp)
	piv := make([]int, m1*n+rp)
	dRow := make([]float64, nvars)
	dCol := make([]float64, nvars)
	rNorm := make([]float64, nvars)
	rs := make([]float64, rp)

	for blk := 0; blk < m; blk++ {
		for r := 0; r < n; r++ {
			abOff, cOff := blk*n*n+r*n, blk*n*k+r*k
			s := 0.0
			for j := 0; j < n; j++ {
				if v := math.Abs(a[abOff+j]); v > s { s = v }
				if v := math.Abs(b[abOff+j]); v > s { s = v }
			}
			for j := 0; j < k; j++ {
				if v := math.Abs(c[cOff+j]); v > s { s = v }
			}
			dr := pow2InvScale(s)
			if dr == 0.0 { return nil, false }
			idx := blk*n + r
			dRow[idx] = dr
			rn := dr * s
			if rn > 1.0 { rn = 1.0 }
			rNorm[idx] = rn
		}
	}
	for r := 0; r < nk; r++ {
		s := 0.0
		for j := 0; j < n; j++ {
			if v := math.Abs(ga[r*n+j]); v > s { s = v }
			if v := math.Abs(gb[r*n+j]); v > s { s = v }
		}
		for j := 0; j < k; j++ {
			if v := math.Abs(gp[r*k+j]); v > s { s = v }
		}
		dr := pow2InvScale(s)
		if dr == 0.0 { return nil, false }
		idx := m*n + r
		dRow[idx] = dr
		rn := dr * s
		if rn > 1.0 { rn = 1.0 }
		rNorm[idx] = rn
	}
	pCol0 := (m + 1) * n
	for blk := 0; blk < m; blk++ {
		c0 := blk * n
		for r := 0; r < n; r++ {
			dr := dRow[c0+r]
			abOff, cOff := blk*n*n+r*n, blk*n*k+r*k
			for j := 0; j < n; j++ {
				if v := math.Abs(dr * a[abOff+j]); v > dCol[c0+j] { dCol[c0+j] = v }
				if v := math.Abs(dr * b[abOff+j]); v > dCol[c0+n+j] { dCol[c0+n+j] = v }
			}
			for j := 0; j < k; j++ {
				if v := math.Abs(dr * c[cOff+j]); v > dCol[pCol0+j] { dCol[pCol0+j] = v }
			}
		}
	}
	for r := 0; r < nk; r++ {
		dr := dRow[m*n+r]
		for j := 0; j < n; j++ {
			if v := math.Abs(dr * ga[r*n+j]); v > dCol[j] { dCol[j] = v }
			if v := math.Abs(dr * gb[r*n+j]); v > dCol[m*n+j] { dCol[m*n+j] = v }
		}
		for j := 0; j < k; j++ {
			if v := math.Abs(dr * gp[r*k+j]); v > dCol[pCol0+j] { dCol[pCol0+j] = v }
		}
	}
	for j := 0; j < nvars; j++ {
		dc := pow2InvScale(dCol[j])
		if dc == 0.0 { return nil, false }
		dCol[j] = dc
	}

	copy(rs[:nk], rNorm[m*n:m*n+nk])

	if m == 1 {
		for r := 0; r < nk; r++ {
			dr := dRow[n+r]
			for j := 0; j < n; j++ {
				fin[r*rp+j] = (dr * ga[r*n+j]) * dCol[j]
				fin[r*rp+n+j] = (dr * gb[r*n+j]) * dCol[n+j]
			}
			for j := 0; j < k; j++ { fin[r*rp+2*n+j] = (dr * gp[r*k+j]) * dCol[2*n+j] }
		}
		for r := 0; r < n; r++ {
			row := nk + r
			dr := dRow[r]
			for j := 0; j < n; j++ {
				fin[row*rp+j] = (dr * a[r*n+j]) * dCol[j]
				fin[row*rp+n+j] = (dr * b[r*n+j]) * dCol[n+j]
			}
			for j := 0; j < k; j++ { fin[row*rp+2*n+j] = (dr * c[r*k+j]) * dCol[2*n+j] }
			rs[row] = rNorm[r]
		}
	} else {
		for r := 0; r < nk; r++ {
			dr := dRow[m*n+r]
			for j := 0; j < n; j++ {
				u[r*cp+j] = (dr * ga[r*n+j]) * dCol[j]
				u[r*cp+2*n+j] = (dr * gb[r*n+j]) * dCol[m*n+j]
			}
			for j := 0; j < k; j++ { u[r*cp+3*n+j] = (dr * gp[r*k+j]) * dCol[pCol0+j] }
		}
		for blk := 0; blk < m1; blk++ {
			base := blk * n
			for r := 0; r < n; r++ {
				row := base + nk + r
				abOff, cOff := blk*n*n+r*n, blk*n*k+r*k
				dr := dRow[base+r]
				for j := 0; j < n; j++ {
					u[row*cp+j] = (dr * a[abOff+j]) * dCol[base+j]
					u[row*cp+n+j] = (dr * b[abOff+j]) * dCol[base+n+j]
				}
				for j := 0; j < k; j++ { u[row*cp+3*n+j] = (dr * c[cOff+j]) * dCol[pCol0+j] }
				rs[nk+r] = rNorm[base+r]
			}
			for col := 0; col < n; col++ {
				pr := col
				best := -1.0
				for r := col; r < rp; r++ {
					if v := math.Abs(u[(base+r)*cp+col]); v > best { best = v; pr = r }
				}
				pval := u[(base+pr)*cp+col]
				pmag := math.Abs(pval)
				scale := rs[pr]
				if math.IsNaN(pval) || math.IsInf(pval, 0) || pmag == 0.0 || pmag <= 1.0e-14*scale {
					return nil, false
				}
				if pr != col {
					oc, op := (base+col)*cp, (base+pr)*cp
					for j := col; j < cp; j++ { u[oc+j], u[op+j] = u[op+j], u[oc+j] }
					rs[col], rs[pr] = rs[pr], rs[col]
				}
				piv[base+col] = pr
				oc := (base + col) * cp
				rc := u[oc : oc+cp]
				for r := col + 1; r < rp; r++ {
					oj := (base + r) * cp
					rj := u[oj : oj+cp]
					ajc := rj[col]
					if ajc == 0.0 { continue }
					mult := ajc / pval
					rj[col] = mult
					for j := col + 1; j < cp; j++ { rj[j] -= mult * rc[j] }
				}
			}
			for col := 0; col < n; col++ {
				loff := (base + col) * nk
				for s := 0; s < nk; s++ { l[loff+s] = u[(base+n+s)*cp+col] }
			}
			for s := 0; s < nk; s++ { rs[s] = rs[n+s] }
			if blk+1 < m1 {
				nb := (blk + 1) * n
				for r := 0; r < nk; r++ {
					ro := (nb + r) * cp
					for j := 0; j < n; j++ { u[ro+j] = u[ro+n+j]; u[ro+n+j] = 0.0 }
				}
			}
		}
		nb := m1 * n
		for r := 0; r < nk; r++ {
			uo := (nb+r)*cp + n
			copy(fin[r*rp:r*rp+rp], u[uo:uo+rp])
		}
		for r := 0; r < n; r++ {
			abOff, cOff := m1*n*n+r*n, m1*n*k+r*k
			dr := dRow[nb+r]
			fo := (nk + r) * rp
			for j := 0; j < n; j++ {
				fin[fo+j] = (dr * a[abOff+j]) * dCol[nb+j]
				fin[fo+n+j] = (dr * b[abOff+j]) * dCol[nb+n+j]
			}
			for j := 0; j < k; j++ { fin[fo+2*n+j] = (dr * c[cOff+j]) * dCol[pCol0+j] }
			rs[nk+r] = rNorm[nb+r]
		}
	}

	pivOff := m1 * n
	for col := 0; col < rp; col++ {
		pr := col
		best := -1.0
		for r := col; r < rp; r++ {
			if v := math.Abs(fin[r*rp+col]); v > best { best = v; pr = r }
		}
		pval := fin[pr*rp+col]
		pmag := math.Abs(pval)
		scale := rs[pr]
		if math.IsNaN(pval) || math.IsInf(pval, 0) || pmag == 0.0 || pmag <= 1.0e-14*scale {
			return nil, false
		}
		if pr != col {
			oc, op := col*rp, pr*rp
			for j := col; j < rp; j++ { fin[oc+j], fin[op+j] = fin[op+j], fin[oc+j] }
			rs[col], rs[pr] = rs[pr], rs[col]
		}
		piv[pivOff+col] = pr
		oc := col * rp
		rc := fin[oc : oc+rp]
		for r := col + 1; r < rp; r++ {
			oj := r * rp
			rj := fin[oj : oj+rp]
			ajc := rj[col]
			if ajc == 0.0 { continue }
			mult := ajc / pval
			rj[col] = mult
			for j := col + 1; j < rp; j++ { rj[j] -= mult * rc[j] }
		}
	}
	return &abdFactor{m: m, n: n, k: k, u: u, l: l, fin: fin, piv: piv, dRow: dRow, dCol: dCol}, true
}

func abdSolve(fac *abdFactor, rhs, z []float64) {
	m, n, k := fac.m, fac.n, fac.k
	nk := n + k
	rp := n + nk
	cp := n + rp
	m1 := m - 1
	nvars := (m+1)*n + k
	srhs := make([]float64, nvars)
	for i := 0; i < nvars; i++ { srhs[i] = rhs[i] * fac.dRow[i] }
	prhs := make([]float64, rp)
	rhsU := make([]float64, m1*n)

	copy(prhs[0:nk], srhs[m*n:m*n+nk])
	for blk := 0; blk < m1; blk++ {
		base := blk * n
		copy(prhs[nk:rp], srhs[base:base+n])
		for c := 0; c < n; c++ {
			pr := fac.piv[base+c]
			if pr != c { prhs[c], prhs[pr] = prhs[pr], prhs[c] }
			pc := prhs[c]
			for j := c + 1; j < n; j++ {
				if mult := fac.u[(base+j)*cp+c]; mult != 0.0 { prhs[j] -= mult * pc }
			}
			loff := (base + c) * nk
			for s := 0; s < nk; s++ {
				if mult := fac.l[loff+s]; mult != 0.0 { prhs[n+s] -= mult * pc }
			}
		}
		copy(rhsU[base:base+n], prhs[0:n])
		copy(prhs[0:nk], prhs[n:rp])
	}

	pivOff := m1 * n
	copy(prhs[nk:rp], srhs[pivOff:pivOff+n])
	for c := 0; c < rp; c++ {
		pr := fac.piv[pivOff+c]
		if pr != c { prhs[c], prhs[pr] = prhs[pr], prhs[c] }
		pc := prhs[c]
		for j := c + 1; j < rp; j++ {
			if mult := fac.fin[j*rp+c]; mult != 0.0 { prhs[j] -= mult * pc }
		}
	}
	for r := rp - 1; r >= 0; r-- {
		row := fac.fin[r*rp : r*rp+rp]
		sum := 0.0
		for j := r + 1; j < rp; j++ { sum += row[j] * prhs[j] }
		prhs[r] = (prhs[r] - sum) / row[r]
	}
	copy(z[pivOff:pivOff+rp], prhs[0:rp])

	zmOff := m * n
	pOff := (m + 1) * n
	for blk := m - 2; blk >= 0; blk-- {
		base := blk * n
		for r := n - 1; r >= 0; r-- {
			urow := fac.u[(base+r)*cp : (base+r)*cp+cp]
			sum := 0.0
			for j := r + 1; j < 2*n; j++ { sum += urow[j] * z[base+j] }
			for j := 0; j < n; j++ { sum += urow[2*n+j] * z[zmOff+j] }
			for j := 0; j < k; j++ { sum += urow[3*n+j] * z[pOff+j] }
			z[base+r] = (rhsU[base+r] - sum) / urow[r]
		}
	}
	for i := 0; i < nvars; i++ { z[i] *= fac.dCol[i] }
}

type odeFn func(x float64, y, p, out []float64)
type bcFn func(ya, yb, p, out []float64)

func fdPerturb(v float64) float64 {
	d := fdEps * (1.0 + math.Abs(v))
	vp := v + d
	if !math.IsNaN(vp) && !math.IsInf(vp, 0) && (vp-v) != 0.0 { return vp }
	return v - d
}

func hermiteEvalPoint(x, y, f []float64, n int, xq float64, out []float64) {
	lo, hi := 0, len(x)-1
	for hi-lo > 1 {
		mid := lo + ((hi - lo) >> 1)
		if xq < x[mid] { hi = mid } else { lo = mid }
	}
	h := x[lo+1] - x[lo]
	tv := (xq - x[lo]) / h
	o0, o1 := lo*n, (lo+1)*n
	for j := 0; j < n; j++ {
		y0, y1, f0, f1 := y[o0+j], y[o1+j], f[o0+j], f[o1+j]
		dy := y1 - y0
		a1 := h * f0
		a2 := 3.0*dy - h*(2.0*f0+f1)
		a3 := h*(f0+f1) - 2.0*dy
		out[j] = y0 + tv*(a1+tv*(a2+tv*a3))
	}
}

func vecNorm2(v []float64) float64 {
	s := 0.0
	for _, x := range v {
		if a := math.Abs(x); a > s { s = a }
	}
	if s == 0.0 { return 0.0 }
	inv := 1.0 / s
	acc := 0.0
	for _, x := range v {
		q := x * inv
		acc += q * q
	}
	return s * math.Sqrt(acc)
}

func collocResidual(fun odeFn, bc bcFn, x, y, p []float64, m, n, k int, res, fn, ym, fm []float64) bool {
	nx := m + 1
	for i := 0; i < nx; i++ {
		fun(x[i], y[i*n:i*n+n], p, fn[i*n:i*n+n])
		for j := 0; j < n; j++ {
			v := fn[i*n+j]
			if math.IsNaN(v) || math.IsInf(v, 0) { return false }
		}
	}
	for i := 0; i < m; i++ {
		h := x[i+1] - x[i]
		xm := x[i] + 0.5*h
		h8 := 0.125 * h
		h6 := h / 6.0
		o0, o1 := i*n, (i+1)*n
		for j := 0; j < n; j++ {
			ym[o0+j] = 0.5*(y[o0+j]+y[o1+j]) + h8*(fn[o0+j]-fn[o1+j])
		}
		fun(xm, ym[o0:o0+n], p, fm[o0:o0+n])
		for j := 0; j < n; j++ {
			if math.IsNaN(fm[o0+j]) || math.IsInf(fm[o0+j], 0) { return false }
			rv := (y[o1+j] - y[o0+j]) - h6*(fn[o0+j]+4.0*fm[o0+j]+fn[o1+j])
			if math.IsNaN(rv) || math.IsInf(rv, 0) { return false }
			res[o0+j] = rv
		}
	}
	bc(y[0:n], y[m*n:m*n+n], p, res[m*n:m*n+n+k])
	for j := 0; j < n+k; j++ {
		v := res[m*n+j]
		if math.IsNaN(v) || math.IsInf(v, 0) { return false }
	}
	return true
}

func fdPointJac(fun odeFn, x float64, y, p, f0 []float64, n, k int, jy, jp []float64) {
	var yp, pp, f1 [8]float64
	copy(yp[:n], y)
	for col := 0; col < n; col++ {
		vj := y[col]; vp := fdPerturb(vj); invD := 1.0 / (vp - vj)
		yp[col] = vp; fun(x, yp[:n], p, f1[:n]); yp[col] = vj
		for r := 0; r < n; r++ { jy[r*n+col] = (f1[r] - f0[r]) * invD }
	}
	if k > 0 {
		copy(pp[:k], p)
		for col := 0; col < k; col++ {
			vj := p[col]; vp := fdPerturb(vj); invD := 1.0 / (vp - vj)
			pp[col] = vp; fun(x, y, pp[:k], f1[:n]); pp[col] = vj
			for r := 0; r < n; r++ { jp[r*k+col] = (f1[r] - f0[r]) * invD }
		}
	}
}

func collocJacobian(fun odeFn, bc bcFn, x, y, p, res, fn, ym, fm []float64, m, n, k int, a, b, c, ga, gb, gp []float64) {
	nk := n + k
	ya, yb, g0 := y[0:n], y[m*n:m*n+n], res[m*n:m*n+nk]
	var tmp [8]float64
	var g1 [16]float64
	copy(tmp[:n], ya)
	for col := 0; col < n; col++ {
		vj := ya[col]; vp := fdPerturb(vj); invD := 1.0 / (vp - vj)
		tmp[col] = vp; bc(tmp[:n], yb, p, g1[:nk]); tmp[col] = vj
		for r := 0; r < nk; r++ { ga[r*n+col] = (g1[r] - g0[r]) * invD }
	}
	copy(tmp[:n], yb)
	for col := 0; col < n; col++ {
		vj := yb[col]; vp := fdPerturb(vj); invD := 1.0 / (vp - vj)
		tmp[col] = vp; bc(ya, tmp[:n], p, g1[:nk]); tmp[col] = vj
		for r := 0; r < nk; r++ { gb[r*n+col] = (g1[r] - g0[r]) * invD }
	}
	if k > 0 {
		copy(tmp[:k], p)
		for col := 0; col < k; col++ {
			vj := p[col]; vp := fdPerturb(vj); invD := 1.0 / (vp - vj)
			tmp[col] = vp; bc(ya, yb, tmp[:k], g1[:nk]); tmp[col] = vj
			for r := 0; r < nk; r++ { gp[r*k+col] = (g1[r] - g0[r]) * invD }
		}
	}
	var j0, j1, jm [64]float64
	var p0, p1, pm [32]float64
	fdPointJac(fun, x[0], y[0:n], p, fn[0:n], n, k, j0[:], p0[:])
	for i := 0; i < m; i++ {
		h := x[i+1] - x[i]
		xm := x[i] + 0.5*h
		h6 := h / 6.0
		h212 := (h * h) / 12.0
		o0, o1 := i*n, (i+1)*n
		fdPointJac(fun, x[i+1], y[o1:o1+n], p, fn[o1:o1+n], n, k, j1[:], p1[:])
		fdPointJac(fun, xm, ym[o0:o0+n], p, fm[o0:o0+n], n, k, jm[:], pm[:])
		abBase, cBase := i*n*n, i*n*k
		for r := 0; r < n; r++ {
			for col := 0; col < n; col++ {
				jmj0, jmj1 := 0.0, 0.0
				for t := 0; t < n; t++ {
					jmj0 += jm[r*n+t] * j0[t*n+col]
					jmj1 += jm[r*n+t] * j1[t*n+col]
				}
				diag := 0.0
				if r == col { diag = 1.0 }
				a[abBase+r*n+col] = -diag - h6*(j0[r*n+col]+2.0*jm[r*n+col]) - h212*jmj0
				b[abBase+r*n+col] = diag - h6*(j1[r*n+col]+2.0*jm[r*n+col]) + h212*jmj1
			}
			for col := 0; col < k; col++ {
				jmdp := 0.0
				for t := 0; t < n; t++ { jmdp += jm[r*n+t] * (p0[t*k+col] - p1[t*k+col]) }
				c[cBase+r*k+col] = -h6*(p0[r*k+col]+4.0*pm[r*k+col]+p1[r*k+col]) - h212*jmdp
			}
		}
		copy(j0[:n*n], j1[:n*n])
		if k > 0 { copy(p0[:n*k], p1[:n*k]) }
	}
}

func newtonConverged(x, res, fm []float64, m, n, k int, colTol, bcTol float64) bool {
	ce := 0.0
	for i := 0; i < m; i++ {
		h := x[i+1] - x[i]
		o0 := i * n
		for j := 0; j < n; j++ {
			if e := math.Abs(1.5*res[o0+j]) / (h * (1.0 + math.Abs(fm[o0+j]))); e > ce { ce = e }
		}
	}
	be := 0.0
	for r := 0; r < n+k; r++ {
		if e := math.Abs(res[m*n+r]); e > be { be = e }
	}
	return ce <= colTol && be <= bcTol
}

func lobattoRms(fun odeFn, x, y, p, fn, fm, res []float64, m, n int, rms []float64) {
	var s1, s3, f1, f3 [8]float64
	w1, w2 := 49.0/180.0, 16.0/45.0
	for i := 0; i < m; i++ {
		x0 := x[i]
		h := x[i+1] - x0
		invH := 1.0 / h
		o0, o1 := i*n, (i+1)*n
		for j := 0; j < n; j++ {
			y0, y1, f0, fn1 := y[o0+j], y[o1+j], fn[o0+j], fn[o1+j]
			dy := y1 - y0
			a1 := h * f0
			a2 := 3.0*dy - h*(2.0*f0+fn1)
			a3 := h*(f0+fn1) - 2.0*dy
			s1[j] = y0 + lobT1*(a1+lobT1*(a2+lobT1*a3))
			s3[j] = y0 + lobT3*(a1+lobT3*(a2+lobT3*a3))
		}
		fun(x0+lobT1*h, s1[:n], p, f1[:n])
		fun(x0+lobT3*h, s3[:n], p, f3[:n])
		q1, q2, q3 := 0.0, 0.0, 0.0
		for j := 0; j < n; j++ {
			y0, y1, f0, fn1 := y[o0+j], y[o1+j], fn[o0+j], fn[o1+j]
			dy := y1 - y0
			a1 := h * f0
			a2 := 3.0*dy - h*(2.0*f0+fn1)
			a3 := h*(f0+fn1) - 2.0*dy
			sp1 := invH * (a1 + lobT1*(2.0*a2+3.0*lobT1*a3))
			sp3 := invH * (a1 + lobT3*(2.0*a2+3.0*lobT3*a3))
			r1 := (sp1 - f1[j]) / (1.0 + math.Abs(f1[j]))
			r2 := (1.5 * res[o0+j]) / (h * (1.0 + math.Abs(fm[o0+j])))
			r3 := (sp3 - f3[j]) / (1.0 + math.Abs(f3[j]))
			q1 += r1 * r1; q2 += r2 * r2; q3 += r3 * r3
		}
		integ := w1*(q1+q3) + w2*q2
		if integ < 0.0 { integ = 0.0 }
		rms[i] = math.Sqrt(integ)
	}
}

type bvpSol struct {
	x, y, f, p []float64
}

func bvpSolve(fun odeFn, bc bcFn, x0, y0, p0 []float64, n, k int, tol float64, maxNodes int) bvpSol {
	x := append([]float64(nil), x0...)
	y := append([]float64(nil), y0...)
	p := append([]float64(nil), p0...)
	colTol := math.Max(1.0e-13, math.Min(1.0e-4, 0.05*tol))
	var fn []float64

	for meshIt := 0; meshIt <= 40; meshIt++ {
		nx := len(x)
		m := nx - 1
		nk := n + k
		nvars := nx*n + k
		res := make([]float64, nvars)
		res2 := make([]float64, nvars)
		negR := make([]float64, nvars)
		fn = make([]float64, nx*n)
		fn2 := make([]float64, nx*n)
		ym := make([]float64, m*n)
		ym2 := make([]float64, m*n)
		fm := make([]float64, m*n)
		fm2 := make([]float64, m*n)
		dz := make([]float64, nvars)
		dzSim := make([]float64, nvars)
		yTry := make([]float64, nx*n)
		pTry := make([]float64, k)
		a := make([]float64, m*n*n)
		b := make([]float64, m*n*n)
		c := make([]float64, m*n*k)
		ga := make([]float64, nk*n)
		gb := make([]float64, nk*n)
		gp := make([]float64, nk*k)
		rms := make([]float64, m)

		collocResidual(fun, bc, x, y, p, m, n, k, res, fn, ym, fm)
		var fac *abdFactor
		jacFresh := false
		reuseCnt := 0
		nConv := false

		for it := 0; it < 30; it++ {
			if fac == nil {
				collocJacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k, a, b, c, ga, gb, gp)
				var ok bool
				fac, ok = abdFactorize(a, b, c, ga, gb, gp, m, n, k)
				if !ok { break }
				for i := 0; i < nvars; i++ { negR[i] = -res[i] }
				abdSolve(fac, negR, dz)
				jacFresh = true; reuseCnt = 0
			}
			cost0 := vecNorm2(dz)
			if cost0 == 0.0 {
				if newtonConverged(x, res, fm, m, n, k, colTol, tol) { nConv = true; break }
				if !jacFresh { fac = nil; continue } else { break }
			}

			alpha := 1.0
			accepted := false
			for tr := 0; tr < 8; tr++ {
				for i := 0; i < nx*n; i++ { yTry[i] = y[i] + alpha*dz[i] }
				for i := 0; i < k; i++ { pTry[i] = p[i] + alpha*dz[nx*n+i] }
				if !collocResidual(fun, bc, x, yTry, pTry, m, n, k, res2, fn2, ym2, fm2) {
					alpha *= 0.5; continue
				}
				for i := 0; i < nvars; i++ { negR[i] = -res2[i] }
				abdSolve(fac, negR, dzSim)
				cost1 := vecNorm2(dzSim)
				snNew := math.Max(vecNorm2(yTry), vecNorm2(pTry))
				stepLim := math.Max(1.0e-30, tol*snNew)
				roBase := math.Max(1.0e-30, snNew)
				convOk := newtonConverged(x, res2, fm2, m, n, k, colTol, tol) && cost1 <= stepLim
				roOk := alpha == 1.0 && cost1 <= 1.0e-13*roBase && newtonConverged(x, res2, fm2, m, n, k, tol, tol)
				if convOk || roOk || cost1 < (1.0-0.1*alpha)*cost0 {
					copy(y, yTry); copy(p, pTry); copy(res, res2); copy(fn, fn2); copy(ym, ym2); copy(fm, fm2)
					accepted = true
					if convOk || roOk { nConv = true; break }
					if alpha == 1.0 && cost1 <= 0.5*cost0 && reuseCnt < 4 {
						copy(dz, dzSim); jacFresh = false; reuseCnt++
					} else {
						fac = nil; jacFresh = false; reuseCnt = 0
					}
					break
				}
				alpha *= 0.5
			}
			if nConv { break }
			if !accepted { if !jacFresh { fac = nil; continue } else { break } }
		}

		lobattoRms(fun, x, y, p, fn, fm, res, m, n, rms)
		mres := 0.0
		for _, v := range rms { if v > mres { mres = v } }
		bce := 0.0
		for r := 0; r < nk; r++ { if e := math.Abs(res[m*n+r]); e > bce { bce = e } }
		if (nConv && bce <= tol && mres <= tol) || !nConv || meshIt == 40 { break }
		ins := make([]int, m)
		tot := 0
		for i := 0; i < m; i++ {
			x0i, x1i := x[i], x[i+1]
			h := x1i - x0i
			if rms[i] <= tol { ins[i] = 0 } else if rms[i] > 100.0*tol {
				xa, xb := x0i+h/3.0, x0i+2.0*(h/3.0)
				if x0i < xa && xa < xb && xb < x1i { ins[i] = 2 } else if x0i < x0i+0.5*h && x0i+0.5*h < x1i { ins[i] = 1 }
			} else {
				xm := x0i + 0.5*h
				if x0i < xm && xm < x1i { ins[i] = 1 }
			}
			tot += ins[i]
		}
		if tot == 0 || nx+tot > maxNodes { break }
		nxNew := nx + tot
		xn := make([]float64, nxNew)
		yn := make([]float64, nxNew*n)
		dst := 0
		for i := 0; i < m; i++ {
			x0i, h := x[i], x[i+1]-x[i]
			xn[dst] = x0i
			copy(yn[dst*n:dst*n+n], y[i*n:i*n+n])
			dst++
			if ins[i] == 1 {
				xn[dst] = x0i + 0.5*h
				hermiteEvalPoint(x, y, fn, n, xn[dst], yn[dst*n:dst*n+n])
				dst++
			} else if ins[i] == 2 {
				h3 := h / 3.0
				xn[dst] = x0i + h3
				hermiteEvalPoint(x, y, fn, n, xn[dst], yn[dst*n:dst*n+n])
				dst++
				xn[dst] = x0i + 2.0*h3
				hermiteEvalPoint(x, y, fn, n, xn[dst], yn[dst*n:dst*n+n])
				dst++
			}
		}
		xn[dst] = x[m]
		copy(yn[dst*n:dst*n+n], y[m*n:m*n+n])
		x, y = xn, yn
	}
	return bvpSol{x: x, y: y, f: fn, p: p}
}

func linspace(a, b float64, n int) []float64 {
	v := make([]float64, n)
	for i := 0; i < n; i++ {
		if i == n-1 { v[i] = b } else { v[i] = a + (b-a)*float64(i)/float64(n-1) }
	}
	return v
}

func main() {
	if len(os.Args) < 2 { os.Exit(1) }
	work := os.Args[1]
	switch work {
	case "suite20":
		xb := linspace(0.0, 1.0, 11)
		yb := make([]float64, 22)
		xm := linspace(0.0, piVal, 21)
		ym := make([]float64, 42)
		for i := 0; i < 21; i++ { ym[2*i] = math.Cos(2.0 * xm[i]); ym[2*i+1] = -2.0 * math.Sin(2.0*xm[i]) }
		pm := []float64{7.0}
		xbl := linspace(0.0, 12.0, 13)
		ybl := make([]float64, 39)
		for i := 0; i < 13; i++ { ybl[3*i] = xbl[i]; ybl[3*i+1] = 1.0 }
		bratuOde := func(_ float64, y, _, out []float64) { out[0] = y[1]; out[1] = -math.Exp(y[0]) }
		bratuBc := func(ya, yb, _, out []float64) { out[0] = ya[0]; out[1] = yb[0] }
		mathieuOde := func(x float64, y, p, out []float64) { out[0] = y[1]; out[1] = -(p[0] - 10.0*math.Cos(2.0*x)) * y[0] }
		mathieuBc := func(ya, yb, _, out []float64) { out[0] = ya[1]; out[1] = yb[1]; out[2] = ya[0] - 1.0 }
		blasiusOde := func(_ float64, y, _, out []float64) { out[0] = y[1]; out[1] = y[2]; out[2] = -0.5 * y[0] * y[2] }
		blasiusBc := func(ya, yb, _, out []float64) { out[0] = ya[0]; out[1] = ya[1]; out[2] = yb[1] - 1.0 }
		var s1, s2, s3 bvpSol
		t0 := time.Now()
		for r := 0; r < 20; r++ {
			s1 = bvpSolve(bratuOde, bratuBc, xb, yb, nil, 2, 0, 1.0e-6, 15000)
			s2 = bvpSolve(mathieuOde, mathieuBc, xm, ym, pm, 2, 1, 1.0e-6, 15000)
			s3 = bvpSolve(blasiusOde, blasiusBc, xbl, ybl, nil, 3, 0, 1.0e-6, 15000)
		}
		ns := time.Since(t0).Nanoseconds()
		e1a, e1b, e2, e3a, e3b := make([]float64, 2), make([]float64, 2), make([]float64, 2), make([]float64, 3), make([]float64, 3)
		hermiteEvalPoint(s1.x, s1.y, s1.f, 2, 0.5, e1a)
		hermiteEvalPoint(s1.x, s1.y, s1.f, 2, 0.0, e1b)
		hermiteEvalPoint(s2.x, s2.y, s2.f, 2, piVal, e2)
		hermiteEvalPoint(s3.x, s3.y, s3.f, 3, 0.0, e3a)
		hermiteEvalPoint(s3.x, s3.y, s3.f, 3, 12.0, e3b)
		vals := []float64{e1a[0], e1b[1], s2.p[0], e2[0], e3a[2], e3b[0]}
		fmt.Printf("CHECK %d %d %d\n", digestVec(vals), len(s1.x)+len(s2.x)+len(s3.x), ns)
	case "layer":
		xl := linspace(-1.0, 1.0, 21)
		yl := make([]float64, 42)
		for i := 0; i < 21; i++ {
			yl[2*i] = math.Cos(piVal*xl[i]) + xl[i]
			yl[2*i+1] = -piVal*math.Sin(piVal*xl[i]) + 1.0
		}
		layerOde := func(x float64, y, _, out []float64) {
			eps := 1.0e-3
			rhs := -eps*piVal*piVal*math.Cos(piVal*x) - piVal*x*math.Sin(piVal*x)
			out[0] = y[1]
			out[1] = (rhs - x*y[1]) / eps
		}
		layerBc := func(ya, yb, _, out []float64) { out[0] = ya[0] + 2.0; out[1] = yb[0] }
		t0 := time.Now()
		s := bvpSolve(layerOde, layerBc, xl, yl, nil, 2, 0, 1.0e-8, 15000)
		ns := time.Since(t0).Nanoseconds()
		xqs := []float64{-0.5, -0.05, -0.02, 0.0, 0.02, 0.05, 0.5}
		ys := make([]float64, 14)
		for i, xq := range xqs { hermiteEvalPoint(s.x, s.y, s.f, 2, xq, ys[2*i:2*i+2]) }
		fmt.Printf("CHECK %d %d %d\n", digestVec(ys), len(s.x), ns)
	case "abd50":
		m, n, k := 500, 4, 2
		nk := n + k
		dim := (m+1)*n + k
		a, b, c := make([]float64, m*n*n), make([]float64, m*n*n), make([]float64, m*n*k)
		ga, gb, gp := make([]float64, nk*n), make([]float64, nk*n), make([]float64, nk*k)
		rhs, z := make([]float64, dim), make([]float64, dim)
		s := int64(12345)
		s = fillRand(a, s); s = fillRand(b, s); s = fillRand(c, s)
		s = fillRand(ga, s); s = fillRand(gb, s); s = fillRand(gp, s)
		fillRand(rhs, s)
		for i := 0; i < m; i++ {
			for r := 0; r < n; r++ {
				a[i*n*n+r*n+r] -= 4.0
				b[i*n*n+r*n+r] += 4.0
			}
		}
		t0 := time.Now()
		for rep := 0; rep < 50; rep++ {
			fac, ok := abdFactorize(a, b, c, ga, gb, gp, m, n, k)
			if !ok { os.Exit(2) }
			abdSolve(fac, rhs, z)
		}
		ns := time.Since(t0).Nanoseconds()
		fmt.Printf("CHECK %d 50 %d\n", digestVec(z), ns)
	}
}
