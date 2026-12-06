// Independent Go reference for the six-language Control Theory, DARE/LQR & ADMM MPC benchmark.
package main

import (
	"fmt"
	"math"
	"os"
)

func foldQ(h uint32, x, scale float64) uint32 {
	v := x * scale
	var q int64
	if v < 0 {
		q = int64(v - 0.5)
	} else {
		q = int64(v + 0.5)
	}
	return uint32((uint64(h)*65599 + uint64(q)) & 0x7fffffff)
}

func foldVec(h uint32, v []float64, scale float64) uint32 {
	for _, x := range v {
		h = foldQ(h, x, scale)
	}
	return h
}

func matMul(a, b, c []float64, r, k, cols int) {
	for i := 0; i < r; i++ {
		for j := 0; j < cols; j++ {
			s := 0.0
			for t := 0; t < k; t++ {
				s += a[i*k+t] * b[t*cols+j]
			}
			c[i*cols+j] = s
		}
	}
}

func matMulT(a, b, c []float64, r, k, cols int) {
	for i := 0; i < r; i++ {
		for j := 0; j < cols; j++ {
			s := 0.0
			for t := 0; t < k; t++ {
				s += a[i*k+t] * b[j*k+t]
			}
			c[i*cols+j] = s
		}
	}
}

func matTMul(a, b, c []float64, r, k, cols int) {
	for i := 0; i < r; i++ {
		for j := 0; j < cols; j++ {
			s := 0.0
			for t := 0; t < k; t++ {
				s += a[t*r+i] * b[t*cols+j]
			}
			c[i*cols+j] = s
		}
	}
}

func matVec(a, x, y []float64, r, c int) {
	for i := 0; i < r; i++ {
		s := 0.0
		for j := 0; j < c; j++ {
			s += a[i*c+j] * x[j]
		}
		y[i] = s
	}
}

func matTVec(a, x, y []float64, r, c int) {
	for j := 0; j < c; j++ {
		s := 0.0
		for i := 0; i < r; i++ {
			s += a[i*c+j] * x[i]
		}
		y[j] = s
	}
}

func symmetrize(a []float64, n int) {
	for i := 0; i < n; i++ {
		for j := 0; j < i; j++ {
			v := 0.5*a[i*n+j] + 0.5*a[j*n+i]
			a[i*n+j] = v
			a[j*n+i] = v
		}
	}
}

func normInf(a []float64, r, c int) float64 {
	mx := 0.0
	for i := 0; i < r; i++ {
		s := 0.0
		for j := 0; j < c; j++ {
			s += math.Abs(a[i*c+j])
		}
		if s > mx {
			mx = s
		}
	}
	return mx
}

func norm1(a []float64, r, c int) float64 {
	mx := 0.0
	for j := 0; j < c; j++ {
		s := 0.0
		for i := 0; i < r; i++ {
			s += math.Abs(a[i*c+j])
		}
		if s > mx {
			mx = s
		}
	}
	return mx
}

func cholFactor(a []float64, n int) []float64 {
	l := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j <= i; j++ {
			s := a[i*n+j]
			for t := 0; t < j; t++ {
				s -= l[i*n+t] * l[j*n+t]
			}
			if i == j {
				l[i*n+j] = math.Sqrt(s)
			} else {
				l[i*n+j] = s / l[j*n+j]
			}
		}
	}
	return l
}

func cholSolveVec(l, b, x []float64, n int) {
	for i := 0; i < n; i++ {
		s := b[i]
		for j := 0; j < i; j++ {
			s -= l[i*n+j] * x[j]
		}
		x[i] = s / l[i*n+i]
	}
	for i := n - 1; i >= 0; i-- {
		s := x[i]
		for j := i + 1; j < n; j++ {
			s -= l[j*n+i] * x[j]
		}
		x[i] = s / l[i*n+i]
	}
}

func cholSolveMat(l, b, x []float64, n, k int) {
	bc := make([]float64, n)
	xc := make([]float64, n)
	for c := 0; c < k; c++ {
		for i := 0; i < n; i++ {
			bc[i] = b[i*k+c]
		}
		cholSolveVec(l, bc, xc, n)
		for i := 0; i < n; i++ {
			x[i*k+c] = xc[i]
		}
	}
}

func luSolveMat(a, b, x []float64, n, k int) {
	s := n + k
	aug := make([]float64, n*s)
	sc := make([]float64, n)
	for r := 0; r < n; r++ {
		mx := 0.0
		for c := 0; c < n; c++ {
			v := a[r*n+c]
			aug[r*s+c] = v
			if math.Abs(v) > mx {
				mx = math.Abs(v)
			}
		}
		sc[r] = mx
		for c := 0; c < k; c++ {
			aug[r*s+n+c] = b[r*k+c]
		}
	}
	for p0 := 0; p0 < n; p0++ {
		piv := p0
		best := -1.0
		for i := p0; i < n; i++ {
			v := math.Abs(aug[i*s+p0]) / sc[i]
			if v > best {
				best = v
				piv = i
			}
		}
		if piv != p0 {
			for j := p0; j < s; j++ {
				aug[p0*s+j], aug[piv*s+j] = aug[piv*s+j], aug[p0*s+j]
			}
			sc[p0], sc[piv] = sc[piv], sc[p0]
		}
		pv := aug[p0*s+p0]
		for i := p0 + 1; i < n; i++ {
			f := aug[i*s+p0]
			if f == 0 {
				continue
			}
			q := f / pv
			for j := p0 + 1; j < s; j++ {
				aug[i*s+j] -= q * aug[p0*s+j]
			}
		}
	}
	for i := n - 1; i >= 0; i-- {
		for c := 0; c < k; c++ {
			v := aug[i*s+n+c]
			for j := i + 1; j < n; j++ {
				v -= aug[i*s+j] * x[j*k+c]
			}
			x[i*k+c] = v / aug[i*s+i]
		}
	}
}

func solveDare(a, b, q, r []float64, n, m int) ([]float64, []float64) {
	nn := n * n
	n2 := 2 * n
	lr := cholFactor(r, m)
	bt := make([]float64, m*n)
	for i := 0; i < n; i++ {
		for j := 0; j < m; j++ {
			bt[j*n+i] = b[i*m+j]
		}
	}
	rbt := make([]float64, m*n)
	cholSolveMat(lr, bt, rbt, m, n)
	gk := make([]float64, nn)
	matMul(b, rbt, gk, n, m, n)
	symmetrize(gk, n)
	ak := append([]float64(nil), a...)
	hk := append([]float64(nil), q...)
	wk := make([]float64, nn)
	rhs := make([]float64, n*n2)
	x12 := make([]float64, n*n2)
	x1, x2 := make([]float64, nn), make([]float64, nn)
	t1, t2 := make([]float64, nn), make([]float64, nn)
	an, gn, hn := make([]float64, nn), make([]float64, nn), make([]float64, nn)
	for it := 0; it < 60; it++ {
		matMul(gk, hk, wk, n, n, n)
		for i := 0; i < n; i++ {
			wk[i*n+i] += 1.0
		}
		for i := 0; i < n; i++ {
			copy(rhs[i*n2:i*n2+n], ak[i*n:(i+1)*n])
			copy(rhs[i*n2+n:i*n2+n2], gk[i*n:(i+1)*n])
		}
		luSolveMat(wk, rhs, x12, n, n2)
		for i := 0; i < n; i++ {
			copy(x1[i*n:(i+1)*n], x12[i*n2:i*n2+n])
			copy(x2[i*n:(i+1)*n], x12[i*n2+n:i*n2+n2])
		}
		matMul(ak, x1, an, n, n, n)
		matMulT(x2, ak, t1, n, n, n)
		matMul(ak, t1, t2, n, n, n)
		for i := 0; i < nn; i++ {
			gn[i] = gk[i] + t2[i]
		}
		symmetrize(gn, n)
		matMul(hk, x1, t1, n, n, n)
		matTMul(ak, t1, t2, n, n, n)
		for i := 0; i < nn; i++ {
			hn[i] = hk[i] + t2[i]
		}
		symmetrize(hn, n)
		for i := 0; i < nn; i++ {
			t1[i] = hn[i] - hk[i]
		}
		diff := normInf(t1, n, n)
		hnorm := math.Max(1.0, normInf(hn, n, n))
		anorm := normInf(an, n, n)
		copy(ak, an)
		copy(gk, gn)
		copy(hk, hn)
		if diff <= 1e-13*hnorm && (anorm < 1e-10 || (it >= 4 && diff == 0)) {
			break
		}
	}
	pb := make([]float64, n*m)
	matMul(hk, b, pb, n, n, m)
	smat := make([]float64, m*m)
	matTMul(b, pb, smat, m, n, m)
	for i := 0; i < m*m; i++ {
		smat[i] += r[i]
	}
	symmetrize(smat, m)
	ls := cholFactor(smat, m)
	pa := make([]float64, nn)
	matMul(hk, a, pa, n, n, n)
	btpa := make([]float64, m*n)
	matTMul(b, pa, btpa, m, n, n)
	kOut := make([]float64, m*n)
	cholSolveMat(ls, btpa, kOut, m, n)
	return hk, kOut
}

func expmPade6(a []float64, n int) []float64 {
	nn := n * n
	n1 := norm1(a, n, n)
	out := make([]float64, nn)
	if n1 == 0 {
		for i := 0; i < n; i++ {
			out[i*n+i] = 1.0
		}
		return out
	}
	s := 0
	pow2 := 1.0
	for n1 > 0.25*pow2 && s < 60 {
		s++
		pow2 *= 2.0
	}
	x := make([]float64, nn)
	for i := 0; i < nn; i++ {
		x[i] = a[i] / pow2
	}
	x2, x4, x6 := make([]float64, nn), make([]float64, nn), make([]float64, nn)
	matMul(x, x, x2, n, n, n)
	matMul(x2, x2, x4, n, n, n)
	matMul(x2, x4, x6, n, n, n)
	tm, v, u := make([]float64, nn), make([]float64, nn), make([]float64, nn)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			idx := i*n + j
			d1, d2 := 0.0, 0.0
			if i == j {
				d1, d2 = 332640.0, 665280.0
			}
			tm[idx] = d1 + 10080.0*x2[idx] + 42.0*x4[idx]
			v[idx] = d2 + 75600.0*x2[idx] + 840.0*x4[idx] + x6[idx]
		}
	}
	matMul(x, tm, u, n, n, n)
	d6, u2, rd := make([]float64, nn), make([]float64, nn), make([]float64, nn)
	for i := 0; i < nn; i++ {
		d6[i] = v[i] - u[i]
		u2[i] = 2.0 * u[i]
	}
	luSolveMat(d6, u2, rd, n, n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			d0 := 0.0
			if i == j {
				d0 = 1.0
			}
			out[i*n+j] = d0 + rd[i*n+j]
		}
	}
	for k := 0; k < s; k++ {
		matMul(out, out, x, n, n, n)
		copy(out, x)
	}
	return out
}

func c2dZoh(a, b []float64, n, m int, dt float64) ([]float64, []float64) {
	q := n + m
	mat := make([]float64, q*q)
	for r := 0; r < n; r++ {
		for c := 0; c < n; c++ {
			mat[r*q+c] = a[r*n+c] * dt
		}
		for c := 0; c < m; c++ {
			mat[r*q+n+c] = b[r*m+c] * dt
		}
	}
	em := expmPade6(mat, q)
	ad, bd := make([]float64, n*n), make([]float64, n*m)
	for r := 0; r < n; r++ {
		for c := 0; c < n; c++ {
			ad[r*n+c] = em[r*q+c]
		}
		for c := 0; c < m; c++ {
			bd[r*m+c] = em[r*q+n+c]
		}
	}
	return ad, bd
}

func clampBox(x, lo, hi float64) float64 {
	if x < lo {
		return lo
	}
	if x > hi {
		return hi
	}
	return x
}

func runDare() uint32 {
	var h uint32
	for t := 0; t < 100; t++ {
		a, b, q, r := make([]float64, 64), make([]float64, 24), make([]float64, 64), make([]float64, 9)
		s := 0.002 * float64(t)
		for j := 0; j < 4; j++ {
			r0, r1 := j*2, j*2+1
			ang := 0.12 + 0.05*float64(j) + s
			rad := 0.96 - 0.02*float64(j)
			if j == 0 {
				rad = 1.03 + 0.0004*float64(t)
			}
			ca, sa := rad*math.Cos(ang), rad*math.Sin(ang)
			a[r0*8+r0], a[r0*8+r1] = ca, sa
			a[r1*8+r0], a[r1*8+r1] = -sa, ca
			if j < 3 {
				a[r0*8+(j+1)*2] = 0.04 + 0.0005*float64(t)
			}
			c0, c1 := j%3, (j+1)%3
			g := 0.20 + 0.001*float64(t)
			b[r0*3+c0], b[r1*3+c0], b[r1*3+c1] = 0.25*g, g, 0.35*g
		}
		for i := 0; i < 8; i++ {
			q[i*8+i] = 1.0 + 0.25*float64(i) + 0.01*float64(t)
		}
		r[0], r[4], r[8] = 0.20+s, 0.30+s, 0.25+s
		_, k := solveDare(a, b, q, r, 8, 3)
		h = foldVec(h, k, 1e6)
	}
	return h
}

func runMpc() uint32 {
	const n, m, N, nu, nx, nc = 4, 1, 15, 15, 60, 45
	ac := []float64{0, 1, 0, 0, 0, -0.1, -0.981, 0, 0, 0, 0, 1, 0, 0.2, 21.582, 0}
	bc := []float64{0, 1, 0, -2}
	ad, bd := c2dZoh(ac, bc, n, m, 0.05)
	Q := []float64{2, 0, 0, 0, 0, 0.2, 0, 0, 0, 0, 15, 0, 0, 0, 0, 0.5}
	R := []float64{0.05}
	_, Kinf := solveDare(ad, bd, Q, R, n, m)
	acl := make([]float64, 16)
	for r := 0; r < n; r++ {
		for c := 0; c < n; c++ {
			acl[r*n+c] = ad[r*n+c] - bd[r]*Kinf[c]
		}
	}
	Sx, Sv := make([]float64, nx*n), make([]float64, nx*nu)
	apow := []float64{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1}
	apb := make([][]float64, N)
	for k := 0; k < N; k++ {
		apb[k] = make([]float64, 4)
		matMul(apow, bd, apb[k], n, n, m)
		an := make([]float64, 16)
		matMul(apow, acl, an, n, n, n)
		apow = an
		copy(Sx[k*16:(k+1)*16], apow)
	}
	for k := 0; k < N; k++ {
		for j := 0; j <= k; j++ {
			for r := 0; r < n; r++ {
				Sv[(k*n+r)*nu+j] = apb[k-j][r]
			}
		}
	}
	Ux, Uv := make([]float64, nu*n), make([]float64, nu*nu)
	for j := 0; j < nu; j++ {
		Uv[j*nu+j] = 1.0
	}
	for c := 0; c < n; c++ {
		Ux[c] = -Kinf[c]
	}
	for k := 1; k < N; k++ {
		for c := 0; c < n; c++ {
			s := 0.0
			for r := 0; r < n; r++ {
				s += Kinf[r] * Sx[((k-1)*n+r)*n+c]
			}
			Ux[k*n+c] = -s
		}
		for j := 0; j < nu; j++ {
			s := 0.0
			for r := 0; r < n; r++ {
				s += Kinf[r] * Sv[((k-1)*n+r)*nu+j]
			}
			Uv[k*nu+j] -= s
		}
	}
	Hs := make([]float64, nu*nu)
	for k := 0; k < nu; k++ {
		Hs[k*nu+k] = 1.0
	}

	Ac, Off := make([]float64, nc*nu), make([]float64, nc*n)
	scales, clo, chi := make([]float64, nc), make([]float64, nc), make([]float64, nc)
	smap := make([]int, nc)
	for k := 0; k < N; k++ {
		s2 := 0.0
		for j := 0; j < nu; j++ {
			s2 += Uv[k*nu+j] * Uv[k*nu+j]
		}
		sc := 1.0 / math.Sqrt(s2)
		for j := 0; j < nu; j++ {
			Ac[k*nu+j] = Uv[k*nu+j] * sc
		}
		for c := 0; c < n; c++ {
			Off[k*n+c] = Ux[k*n+c]
		}
		scales[k], clo[k], chi[k] = sc, -4.5, 4.5
		if k+1 < N {
			smap[k] = k + 1
		} else {
			smap[k] = k
		}
	}
	row := N
	coords := [2]int{0, 2}
	bnds := [2]float64{0.6, 0.30}
	for k := 0; k < N; k++ {
		for t := 0; t < 2; t++ {
			q := k*n + coords[t]
			s2 := 0.0
			for j := 0; j < nu; j++ {
				s2 += Sv[q*nu+j] * Sv[q*nu+j]
			}
			sc := 1.0 / math.Sqrt(s2)
			for j := 0; j < nu; j++ {
				Ac[row*nu+j] = Sv[q*nu+j] * sc
			}
			for c := 0; c < n; c++ {
				Off[row*n+c] = Sx[q*n+c]
			}
			scales[row], clo[row], chi[row] = sc, -bnds[t], bnds[t]
			if k+1 < N {
				smap[row] = row + 2
			} else {
				smap[row] = row
			}
			row++
		}
	}
	gram := make([]float64, nu*nu)
	matTMul(Ac, Ac, gram, nu, nc, nu)
	symmetrize(gram, nu)
	rho0 := clampBox(float64(nu)/float64(nc), 0.05, 1e4)
	Mmat := make([]float64, nu*nu)
	for i := 0; i < nu; i++ {
		for j := 0; j < nu; j++ {
			d0 := 0.0
			if i == j {
				d0 = 1e-6
			}
			Mmat[i*nu+j] = Hs[i*nu+j] + d0 + rho0*gram[i*nu+j]
		}
	}
	LM0 := cholFactor(Mmat, nu)

	x := []float64{-0.15, 0.0, 0.06, 0.0}
	vw, zw, yw := make([]float64, nu), make([]float64, nc), make([]float64, nc)
	hasWarm := false
	var h uint32
	off, lsc, hsc, av := make([]float64, nc), make([]float64, nc), make([]float64, nc), make([]float64, nc)
	v, z, y := make([]float64, nu), make([]float64, nc), make([]float64, nc)
	wbuf, atw, rhs, vt, avt := make([]float64, nc), make([]float64, nu), make([]float64, nu), make([]float64, nu), make([]float64, nc)
	hv, aty, xn := make([]float64, nu), make([]float64, nu), make([]float64, 4)
	LM := make([]float64, nu*nu)

	for step := 0; step < 400; step++ {
		if step%40 == 0 {
			sgn := 1.0
			if ((step / 40) & 1) != 0 {
				sgn = -1.0
			}
			x[1] += sgn * 0.12
			x[2] += sgn * 0.14
			x[3] += sgn * 0.18
		}
		matVec(Off, x, off, nc, n)
		vUnc := 0.0
		for i := 0; i < nc; i++ {
			lsc[i] = scales[i] * (clo[i] - off[i])
			hsc[i] = scales[i] * (chi[i] - off[i])
			e := math.Abs(clampBox(0.0, lsc[i], hsc[i])) / scales[i]
			if e > vUnc {
				vUnc = e
			}
		}
		if vUnc == 0 {
			for i := 0; i < nu; i++ {
				v[i] = 0
			}
			for i := 0; i < nc; i++ {
				z[i] = 0
				y[i] = 0
			}
		} else {
			if hasWarm {
				copy(v, vw)
				copy(z, zw)
				copy(y, yw)
			} else {
				for i := 0; i < nu; i++ {
					v[i] = 0
				}
				for i := 0; i < nc; i++ {
					z[i] = clampBox(0.0, lsc[i], hsc[i])
					y[i] = 0
				}
			}
			rho := rho0
			invRho := 1.0 / rho
			copy(LM, LM0)
			adapts := 0
			for it := 1; it <= 10000; it++ {
				for i := 0; i < nc; i++ {
					wbuf[i] = rho*z[i] - y[i]
				}
				matTVec(Ac, wbuf, atw, nc, nu)
				for i := 0; i < nu; i++ {
					rhs[i] = 1e-6*v[i] + atw[i]
				}
				cholSolveVec(LM, rhs, vt, nu)
				for i := 0; i < nu; i++ {
					v[i] = 1.6*vt[i] - 0.6*v[i]
				}
				matVec(Ac, vt, avt, nc, nu)
				for i := 0; i < nc; i++ {
					zhat := 1.6*avt[i] - 0.6*z[i]
					znew := clampBox(zhat+invRho*y[i], lsc[i], hsc[i])
					y[i] += rho * (zhat - znew)
					z[i] = znew
				}
				if it <= 3 || it%5 == 0 || it == 10000 {
					matVec(Ac, v, av, nc, nu)
					rp, ps := 0.0, 1.0
					for i := 0; i < nc; i++ {
						e1 := math.Abs(av[i]-clampBox(av[i], lsc[i], hsc[i])) / scales[i]
						e2 := math.Abs(av[i]-z[i]) / scales[i]
						s1 := math.Max(math.Abs(av[i]), math.Abs(z[i])) / scales[i]
						if e1 > rp {
							rp = e1
						}
						if e2 > rp {
							rp = e2
						}
						if s1 > ps {
							ps = s1
						}
					}
					matVec(Hs, v, hv, nu, nu)
					matTVec(Ac, y, aty, nc, nu)
					rd, ds := 0.0, 1.0
					for i := 0; i < nu; i++ {
						e := math.Abs(hv[i] + aty[i])
						d1 := math.Max(math.Abs(hv[i]), math.Abs(aty[i]))
						if e > rd {
							rd = e
						}
						if d1 > ds {
							ds = d1
						}
					}
					rpn, rdn := rp/ps, rd/ds
					if rpn <= 1e-8 && rdn <= 1e-8 {
						break
					}
					if it >= 50 && it%50 == 0 && adapts < 40 {
						ratio := math.Sqrt(math.Max(rpn, 1e-15) / math.Max(rdn, 1e-15))
						cand := clampBox(rho*ratio, 1e-6, 1e6)
						if cand > 2.5*rho || cand < 0.4*rho {
							rho = cand
							invRho = 1.0 / rho
							for i := 0; i < nu; i++ {
								for j := 0; j < nu; j++ {
									d0 := 0.0
									if i == j {
										d0 = 1e-6
									}
									Mmat[i*nu+j] = Hs[i*nu+j] + d0 + rho*gram[i*nu+j]
								}
							}
							LM = cholFactor(Mmat, nu)
						}
						adapts++
					}
				}
			}
		}
		u0 := 0.0
		for c := 0; c < n; c++ {
			u0 += Ux[c] * x[c]
		}
		for j := 0; j < nu; j++ {
			u0 += Uv[j] * v[j]
		}
		for k := 0; k < N-1; k++ {
			vw[k] = v[k+1]
		}
		vw[N-1] = 0.0
		for i := 0; i < nc; i++ {
			j := smap[i]
			zw[i] = z[j] * (scales[i] / scales[j])
			yw[i] = y[j] * (scales[j] / scales[i])
		}
		hasWarm = true
		for r := 0; r < 4; r++ {
			s := bd[r] * u0
			for c := 0; c < 4; c++ {
				s += ad[r*4+c] * x[c]
			}
			xn[r] = s
		}
		copy(x, xn)
		h = foldQ(h, u0, 1e5)
		h = foldVec(h, x, 1e5)
	}
	return h
}

func cdiv(ar, ai, br, bi float64) (float64, float64) {
	if math.Abs(br) >= math.Abs(bi) {
		q := bi / br
		d := br + bi*q
		return (ar + ai*q) / d, (ai - ar*q) / d
	}
	q := br / bi
	d := bi + br*q
	return (ar*q + ai) / d, (ai*q - ar) / d
}

func runBode() uint32 {
	const n, m, p, s = 8, 3, 3, 11
	a, b, c := make([]float64, 64), make([]float64, 24), make([]float64, 24)
	d := []float64{0.05, 0, 0, 0, 0.05, 0, 0, 0, 0.05}
	for k := 0; k < 4; k++ {
		r0, r1 := k*2, k*2+1
		wn, zeta := 1.5+2.2*float64(k), 0.18+0.06*float64(k)
		a[r0*8+r1] = 1.0
		a[r1*8+r0] = -wn * wn
		a[r1*8+r1] = -2.0 * zeta * wn
		if k < 3 {
			a[r1*8+(k+1)*2] = 0.6
		}
		b[r1*3+(k%3)] = 1.0
		b[r1*3+((k+1)%3)] = 0.3
	}
	for i := 0; i < 3; i++ {
		c[i*8+i*2] = 1.0
		c[i*8+i*2+2] = 0.4
	}
	var h uint32
	for i := 0; i < 10; i++ {
		ad, bd := c2dZoh(a, b, n, m, 0.01*float64(i+1))
		h = foldVec(h, ad, 1e6)
		h = foldVec(h, bd, 1e6)
	}
	lw0 := math.Log(0.1)
	dlw := (math.Log(1000.0) - lw0) / 999.0
	aug := make([]float64, 2*n*s)
	xr, xi := make([]float64, n*m), make([]float64, n*m)
	gre, gim := make([]float64, p*m), make([]float64, p*m)
	for f := 0; f < 1000; f++ {
		w := math.Exp(lw0 + float64(f)*dlw)
		for i := range aug {
			aug[i] = 0
		}
		for r := 0; r < n; r++ {
			for col := 0; col < n; col++ {
				idx := 2 * (r*s + col)
				aug[idx] = -a[r*n+col]
				if r == col {
					aug[idx+1] = w
				}
			}
			for col := 0; col < m; col++ {
				aug[2*(r*s+n+col)] = b[r*m+col]
			}
		}
		for k := 0; k < n; k++ {
			piv, best := k, -1.0
			for i := k; i < n; i++ {
				idx := 2 * (i*s + k)
				mag := math.Hypot(aug[idx], aug[idx+1])
				if mag > best {
					best = mag
					piv = i
				}
			}
			if piv != k {
				for j := k; j < s; j++ {
					i1, i2 := 2*(k*s+j), 2*(piv*s+j)
					aug[i1], aug[i2] = aug[i2], aug[i1]
					aug[i1+1], aug[i2+1] = aug[i2+1], aug[i1+1]
				}
			}
			pr, pi := aug[2*(k*s+k)], aug[2*(k*s+k)+1]
			for i := k + 1; i < n; i++ {
				ik := 2 * (i*s + k)
				ar, ai := aug[ik], aug[ik+1]
				if ar == 0 && ai == 0 {
					continue
				}
				qr, qi := cdiv(ar, ai, pr, pi)
				for j := k + 1; j < s; j++ {
					ij, kj := 2*(i*s+j), 2*(k*s+j)
					kr, ki := aug[kj], aug[kj+1]
					aug[ij] -= qr*kr - qi*ki
					aug[ij+1] -= qr*ki + qi*kr
				}
			}
		}
		for i := n - 1; i >= 0; i-- {
			dr, di := aug[2*(i*s+i)], aug[2*(i*s+i)+1]
			for col := 0; col < m; col++ {
				sr, si := 0.0, 0.0
				for j := i + 1; j < n; j++ {
					ij := 2 * (i*s + j)
					ar, ai := aug[ij], aug[ij+1]
					br, bi := xr[j*m+col], xi[j*m+col]
					sr += ar*br - ai*bi
					si += ar*bi + ai*br
				}
				rb := 2 * (i*s + n + col)
				xr[i*m+col], xi[i*m+col] = cdiv(aug[rb]-sr, aug[rb+1]-si, dr, di)
			}
		}
		matMul(c, xr, gre, p, n, m)
		for i := 0; i < p*m; i++ {
			gre[i] += d[i]
		}
		matMul(c, xi, gim, p, n, m)
		h = foldVec(h, gre, 1e6)
		h = foldVec(h, gim, 1e6)
	}
	return h
}

func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	var h uint32
	switch os.Args[1] {
	case "dare":
		h = runDare()
	case "mpc":
		h = runMpc()
	case "bode":
		h = runBode()
	default:
		os.Exit(2)
	}
	fmt.Printf("CHECK %d\n", h)
}
