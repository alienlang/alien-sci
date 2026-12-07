package main

import (
	"fmt"
	"math"
	"time"
)

func mix32(h uint32, q int64) uint32 {
	return (h ^ uint32(q)) * 16777619
}

func hashVec(v []float64, sc float64, h uint32) uint32 {
	for _, val := range v {
		x := val * sc
		var q int64
		if x < 0.0 {
			q = int64(x - 0.5)
		} else {
			q = int64(x + 0.5)
		}
		h = mix32(h, q)
	}
	return h
}

func triWave(p int) float64 {
	if p < 10 {
		return 0.1 * float64(p)
	}
	if p < 30 {
		return 0.1 * float64(20-p)
	}
	return 0.1 * float64(p-40)
}

func expm1K(x float64) float64 {
	if math.Abs(x) < 0.02 {
		return x * (1.0 + x*(0.5+x*(0.16666666666666666+
			x*(0.041666666666666664+x*(0.008333333333333333+
				x*(0.001388888888888889+x*0.0001984126984126984))))))
	}
	return math.Exp(x) - 1.0
}

func log1pK(x float64) float64 {
	u := 1.0 + x
	if u == 1.0 {
		return x
	}
	if math.Abs(x) < 0.5 {
		return math.Log(u) - ((u-1.0)-x)/u
	}
	return math.Log(u)
}

func symSlot(i, j int) int {
	if i == j {
		return i
	}
	s := i + j
	if s == 1 {
		return 3
	}
	if s == 2 {
		return 5
	}
	return 4
}

func sym3Eigen(a *[6]float64, q *[9]float64) {
	*q = [9]float64{1, 0, 0, 0, 1, 0, 0, 0, 1}
	for iter := 0; iter < 36; iter++ {
		xy, yz, xz := math.Abs(a[3]), math.Abs(a[4]), math.Abs(a[5])
		sc := math.Abs(a[0]) + math.Abs(a[1]) + math.Abs(a[2]) + xy + yz + xz
		tol := 1e-16 * sc
		if xy <= tol && yz <= tol && xz <= tol {
			break
		}
		var i, j, k, p int
		if yz <= xy && xz <= xy {
			i, j, k, p = 0, 1, 2, 3
		} else if xz <= yz {
			i, j, k, p = 1, 2, 0, 4
		} else {
			i, j, k, p = 0, 2, 1, 5
		}
		off, ai, aj := a[p], a[i], a[j]
		dif := 0.5 * (aj - ai)
		ad, ao := math.Abs(dif), math.Abs(off)
		m := ad
		if ao > m {
			m = ao
		}
		uu, dd := off/m, dif/m
		var t0 float64
		if dif == 0.0 {
			t0 = 1.0
		} else {
			h := math.Sqrt(dd*dd + uu*uu)
			if dd < 0.0 {
				h = -h
			}
			t0 = uu / (dd + h)
		}
		cs := 1.0 / math.Sqrt(1.0+t0*t0)
		sn := t0 * cs
		ik, jk := symSlot(i, k), symSlot(j, k)
		aik, ajk, del := a[ik], a[jk], t0*off
		a[i], a[j], a[p] = ai-del, aj+del, 0.0
		a[ik] = cs*aik - sn*ajk
		a[jk] = sn*aik + cs*ajk
		for r := 0; r < 3; r++ {
			u, v := q[3*r+i], q[3*r+j]
			q[3*r+i] = cs*u - sn*v
			q[3*r+j] = sn*u + cs*v
		}
	}
	ord := [3][2]int{{0, 1}, {1, 2}, {0, 1}}
	for _, pr := range ord {
		i, j := pr[0], pr[1]
		if a[i] < a[j] {
			a[i], a[j] = a[j], a[i]
			for r := 0; r < 3; r++ {
				q[3*r+i], q[3*r+j] = q[3*r+j], q[3*r+i]
			}
		}
	}
}

func ogdenGab(mus, als [3]float64, lama, lamb, lba, sa, sb, tvma float64) float64 {
	diff := lamb - lama
	sc := lama
	if lamb > sc {
		sc = lamb
	}
	if math.Abs(diff) >= 1e-2*sc {
		return 2.0 * (sa - sb) / (lama - lamb)
	}
	u := diff / lama
	s0 := 0.0
	for p := 0; p < 3; p++ {
		q := 0.5*als[p] - 1.0
		dd := q
		if u != 0.0 {
			dd = expm1K(q*log1pK(u)) / u
		}
		s0 += mus[p] * math.Exp(als[p]*lba) * dd
	}
	return 2.0 * (s0/(lama*lama) - tvma/(lama*lamb))
}

func benchOgden() uint32 {
	const N = 5000
	mus := [3]float64{0.63, 0.012, -0.01}
	als := [3]float64{1.3, 5.0, -2.0}
	const kp = 12.0

	fs := make([]float64, N*9)
	psis := make([]float64, N)
	pk2s := make([]float64, N*6)
	caus := make([]float64, N*6)
	tans := make([]float64, N*36)

	for g := 0; g < N; g++ {
		f := fs[g*9 : g*9+9]
		if g%50 == 0 {
			lam := 1.25 + 0.001*float64(g%37)
			f[0], f[4], f[8] = lam, lam, 0.85
		} else {
			u := 0.008 * float64(g%97-48)
			v := 0.006 * float64((g*13)%89-44)
			w := 0.005 * float64((g*29)%83-41)
			f[0], f[1], f[2] = 1.0+u, 0.4*v, -0.3*w
			f[3], f[4], f[5] = -0.25*v, 1.0+0.3*w-0.5*u, 0.35*u
			f[6], f[7], f[8] = 0.2*w, -0.3*v, 1.0+0.4*v-0.2*u
		}
	}

	pairs := [3][2]int{{0, 1}, {1, 2}, {0, 2}}
	for g := 0; g < N; g++ {
		f := fs[g*9 : g*9+9]
		f00, f01, f02 := f[0], f[1], f[2]
		f10, f11, f12 := f[3], f[4], f[5]
		f20, f21, f22 := f[6], f[7], f[8]
		j := f00*(f11*f22-f12*f21) + f02*(f10*f21-f11*f20) - f01*(f10*f22-f12*f20)
		a := [6]float64{
			f00*f00 + f10*f10 + f20*f20,
			f01*f01 + f11*f11 + f21*f21,
			f02*f02 + f12*f12 + f22*f22,
			f00*f01 + f10*f11 + f20*f21,
			f01*f02 + f11*f12 + f21*f22,
			f00*f02 + f10*f12 + f20*f22,
		}
		var q [9]float64
		sym3Eigen(&a, &q)
		l0, l1, l2 := a[0], a[1], a[2]
		ln0, ln1, ln2 := 0.5*math.Log(l0), 0.5*math.Log(l1), 0.5*math.Log(l2)
		lnj := ln0 + ln1 + ln2
		mean := lnj / 3.0
		lb0, lb1 := ln0-mean, ln1-mean
		psiIso, a0, a1, a2, b0, b1, b2 := 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
		for p := 0; p < 3; p++ {
			mu, al := mus[p], als[p]
			ma := mu * al
			e0, e1 := math.Exp(al*lb0), math.Exp(al*lb1)
			e2 := 1.0 / (e0 * e1)
			psiIso += (mu / al) * (e0 + e1 + e2 - 3.0)
			a0 += mu * e0
			a1 += mu * e1
			a2 += mu * e2
			b0 += ma * e0
			b1 += ma * e1
			b2 += ma * e2
		}
		abar, bbar := (a0+a1+a2)/3.0, (b0+b1+b2)/3.0
		j2 := j * j
		tv := 0.5 * kp * (j2 - 1.0)
		tvma := tv - abar
		t0, t1, t2 := (a0-abar)+tv, (a1-abar)+tv, (a2-abar)+tv
		s0, s1, s2 := t0/l0, t1/l1, t2/l2
		kv := bbar/3.0 + kp*j2
		c00, c11, c22 := b0/3.0+kv, b1/3.0+kv, b2/3.0+kv
		c01, c12, c02 := kv-(b0+b1)/3.0, kv-(b1+b2)/3.0, kv-(b0+b2)/3.0
		gm := [9]float64{
			(c00 - 2.0*t0) / (l0 * l0), c01 / (l0 * l1), c02 / (l0 * l2),
			c01 / (l1 * l0), (c11 - 2.0*t1) / (l1 * l1), c12 / (l1 * l2),
			c02 / (l2 * l0), c12 / (l2 * l1), (c22 - 2.0*t2) / (l2 * l2),
		}
		var m [3][6]float64
		for c := 0; c < 3; c++ {
			n0, n1, n2 := q[c], q[3+c], q[6+c]
			m[c] = [6]float64{n0 * n0, n1 * n1, n2 * n2, n0 * n1, n1 * n2, n0 * n2}
		}
		var e [3][6]float64
		for c := 0; c < 3; c++ {
			ca, cb := pairs[c][0], pairs[c][1]
			ax, ay, az := q[ca], q[3+ca], q[6+ca]
			bx, by, bz := q[cb], q[3+cb], q[6+cb]
			e[c] = [6]float64{2 * ax * bx, 2 * ay * by, 2 * az * bz, ax*by + ay*bx, ay*bz + az*by, ax*bz + az*bx}
		}
		pk := pk2s[g*6 : g*6+6]
		for k := 0; k < 6; k++ {
			pk[k] = s0*m[0][k] + s1*m[1][k] + s2*m[2][k]
		}
		g01 := ogdenGab(mus, als, l0, l1, lb0, s0, s1, tvma)
		g12 := ogdenGab(mus, als, l1, l2, lb1, s1, s2, tvma)
		g02 := ogdenGab(mus, als, l0, l2, lb0, s0, s2, tvma)
		tn := tans[g*36 : g*36+36]
		for i := 0; i < 6; i++ {
			for r := 0; r < 6; r++ {
				p0 := gm[0]*m[0][r] + gm[1]*m[1][r] + gm[2]*m[2][r]
				p1 := gm[3]*m[0][r] + gm[4]*m[1][r] + gm[5]*m[2][r]
				p2 := gm[6]*m[0][r] + gm[7]*m[1][r] + gm[8]*m[2][r]
				diag := m[0][i]*p0 + m[1][i]*p1 + m[2][i]*p2
				sh := 0.5 * (g01*e[0][i]*e[0][r] + g12*e[1][i]*e[1][r] + g02*e[2][i]*e[2][r])
				tn[i*6+r] = diag + sh
			}
		}
		psis[g] = psiIso + 0.25*kp*(j2-1.0-2.0*lnj)
		s00, s11, s22, s01, s12, s02 := pk[0], pk[1], pk[2], pk[3], pk[4], pk[5]
		p00, p01, p02 := f00*s00+f01*s01+f02*s02, f00*s01+f01*s11+f02*s12, f00*s02+f01*s12+f02*s22
		p10, p11, p12 := f10*s00+f11*s01+f12*s02, f10*s01+f11*s11+f12*s12, f10*s02+f11*s12+f12*s22
		p20, p21, p22 := f20*s00+f21*s01+f22*s02, f20*s01+f21*s11+f22*s12, f20*s02+f21*s12+f22*s22
		ij := 1.0 / j
		ca := caus[g*6 : g*6+6]
		ca[0] = ij * (p00*f00 + p01*f01 + p02*f02)
		ca[1] = ij * (p10*f10 + p11*f11 + p12*f12)
		ca[2] = ij * (p20*f20 + p21*f21 + p22*f22)
		ca[3] = ij * (p00*f10 + p01*f11 + p02*f12)
		ca[4] = ij * (p10*f20 + p11*f21 + p12*f22)
		ca[5] = ij * (p00*f20 + p01*f21 + p02*f22)
	}

	h := uint32(2166136261)
	h = hashVec(psis, 100000.0, h)
	h = hashVec(pk2s, 100000.0, h)
	h = hashVec(caus, 100000.0, h)
	return hashVec(tans, 100000.0, h)
}

func benchJ2() uint32 {
	const E, nu, sy0, H, Q, del, ck, gk = 210000.0, 0.3, 250.0, 1500.0, 180.0, 15.0, 12000.0, 60.0
	const K = E / (3.0 * (1.0 - 2.0*nu))
	const G = E / (2.0 * (1.0 + nu))
	const s15, s6, s23 = 1.224744871391589, 2.449489742783178, 0.816496580927726
	const NG, NT = 50, 200

	eps := make([]float64, NT*6)
	sigs := make([]float64, NT*6)
	tans := make([]float64, NT*36)
	eqs := make([]float64, NT)
	diss := make([]float64, NT)
	h := uint32(2166136261)

	for g := 0; g < NG; g++ {
		a := 0.004 + 0.00015*float64(g%25)
		for t := 0; t < NT; t++ {
			w1 := triWave((t + (g*7)%40) % 40)
			w2 := triWave((t + 10 + (g*11)%40) % 40)
			e := eps[t*6 : t*6+6]
			e[0], e[1], e[2] = a*w1, a*(-0.35*w1+0.3*w2), a*(-0.35*w1-0.3*w2)
			e[3], e[4], e[5] = 0.7*a*w2, 0.25*a*w1, -0.2*a*w2
		}
		var ep, al [6]float64
		eqp := 0.0
		for t := 0; t < NT; t++ {
			e := eps[t*6 : t*6+6]
			var et [6]float64
			for k := 0; k < 6; k++ {
				et[k] = e[k] - ep[k]
			}
			ev := et[0] + et[1] + et[2]
			em, p := ev/3.0, K*ev
			d0, d1 := et[0]-em, et[1]-em
			d2 := -(d0 + d1)
			st := [6]float64{2 * G * d0, 2 * G * d1, 2 * G * d2, G * et[3], G * et[4], G * et[5]}
			ss := st[0]*st[0] + st[1]*st[1] + st[2]*st[2] + 2*(st[3]*st[3]+st[4]*st[4]+st[5]*st[5])
			sa := st[0]*al[0] + st[1]*al[1] + st[2]*al[2] + 2*(st[3]*al[3]+st[4]*al[4]+st[5]*al[5])
			aa := al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2*(al[3]*al[3]+al[4]*al[4]+al[5]*al[5])
			et2 := ss + aa - 2*sa
			if et2 < 0 {
				et2 = 0
			}
			qtr := math.Sqrt(1.5 * et2)
			om0 := -expm1K(-del * eqp)
			syCur := sy0 + H*eqp + Q*om0
			syp0 := H + Q*del*(1.0-om0)
			ftr := qtr - syCur
			sg := sigs[t*6 : t*6+6]
			tn := tans[t*36 : t*36+36]
			if ftr <= 0.0 {
				sg[0], sg[1], sg[2] = p+st[0], p+st[1], p+st[2]
				sg[3], sg[4], sg[5] = st[3], st[4], st[5]
				clear(tn)
				diag, off := K+(4.0/3.0)*G, K-(2.0/3.0)*G
				tn[0], tn[1], tn[2] = diag, off, off
				tn[6], tn[7], tn[8] = off, diag, off
				tn[12], tn[13], tn[14] = off, off, diag
				tn[21], tn[28], tn[35] = G, G, G
				eqs[t], diss[t] = eqp, 0.0
			} else {
				sc := sy0
				if qtr > sc {
					sc = qtr
				}
				tol := 1e-15 * sc
				lo, hi := 0.0, s15*(math.Sqrt(ss)+math.Sqrt(aa))/(3.0*G)
				dg := ftr / (3.0*G + ck + syp0)
				if !(dg > lo && dg < hi) {
					dg = 0.5 * hi
				}
				for it := 0; it < 64; it++ {
					th := 1.0 / (1.0 + gk*dg)
					th2 := th * th
					xi2 := ss + th2*aa - 2*th*sa
					xi := 0.0
					if xi2 > 0 {
						xi = math.Sqrt(xi2)
					}
					ep1 := eqp + dg
					om := -expm1K(-del * ep1)
					sy := sy0 + H*ep1 + Q*om
					syp := H + Q*del*(1.0-om)
					res := s15*xi - (3.0*G+ck*th)*dg - sy
					if math.Abs(res) <= tol || (hi-lo) <= 1e-15*(1.0+dg) {
						break
					}
					if res > 0 {
						lo = dg
					} else {
						hi = dg
					}
					xia := sa - th*aa
					dxi := 0.0
					if xi > 0 {
						dxi = s15 * gk * th2 * xia / xi
					}
					dres := dxi - (3.0*G + ck*th2 + syp)
					cand := 0.5 * (lo + hi)
					if dres < -1e-30 {
						cand = dg - res/dres
					}
					if cand > lo && cand < hi {
						dg = cand
					} else {
						dg = 0.5 * (lo + hi)
					}
				}
				th := 1.0 / (1.0 + gk*dg)
				th2 := th * th
				x := [6]float64{st[0] - th*al[0], st[1] - th*al[1], 0, st[3] - th*al[3], st[4] - th*al[4], st[5] - th*al[5]}
				x[2] = -(x[0] + x[1])
				xi := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2] + 2*(x[3]*x[3]+x[4]*x[4]+x[5]*x[5]))
				ixi := 1.0 / xi
				n := [6]float64{x[0] * ixi, x[1] * ixi, x[2] * ixi, x[3] * ixi, x[4] * ixi, x[5] * ixi}
				na := n[0]*al[0] + n[1]*al[1] + n[2]*al[2] + 2*(n[3]*al[3]+n[4]*al[4]+n[5]*al[5])
				ap := [6]float64{al[0] - na*n[0], al[1] - na*n[1], al[2] - na*n[2], al[3] - na*n[3], al[4] - na*n[4], al[5] - na*n[5]}
				ep1 := eqp + dg
				om1 := -expm1K(-del * ep1)
				sy1 := sy0 + H*ep1 + Q*om1
				syp1 := H + Q*del*(1.0-om1)
				den := 3.0*G + ck*th2 + syp1 - s15*gk*th2*na
				fac := s6 * G * dg / xi
				b1 := 2.0 * G * (1.0 - fac)
				b2 := 2.0 * G * (fac - 3.0*G/den)
				b3 := -6.0 * G * G * dg * gk * th2 / (xi * den)
				for i := 0; i < 6; i++ {
					for j := 0; j < 6; j++ {
						base := 0.0
						if i < 3 && j < 3 {
							if i == j {
								base = K + b1*0.6666666666666666
							} else {
								base = K - b1*0.3333333333333333
							}
						} else if i == j {
							base = 0.5 * b1
						}
						tn[i*6+j] = base + b2*n[i]*n[j] + b3*ap[i]*n[j]
					}
				}
				c15, c6 := s15*dg, s6*dg
				ep[0] += c15 * n[0]
				ep[1] += c15 * n[1]
				ep[2] = -(ep[0] + ep[1])
				ep[3] += c6 * n[3]
				ep[4] += c6 * n[4]
				ep[5] += c6 * n[5]
				ckd := s23 * ck * dg
				al[0] = th * (al[0] + ckd*n[0])
				al[1] = th * (al[1] + ckd*n[1])
				al[2] = -(al[0] + al[1])
				al[3] = th * (al[3] + ckd*n[3])
				al[4] = th * (al[4] + ckd*n[4])
				al[5] = th * (al[5] + ckd*n[5])
				eqp = ep1
				ds := s6 * G * dg
				sg[0], sg[1], sg[2] = p+st[0]-ds*n[0], p+st[1]-ds*n[1], p+st[2]-ds*n[2]
				sg[3], sg[4], sg[5] = st[3]-ds*n[3], st[4]-ds*n[4], st[5]-ds*n[5]
				aln2 := al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2*(al[3]*al[3]+al[4]*al[4]+al[5]*al[5])
				eqs[t] = eqp
				diss[t] = dg * (sy1 + 1.5*gk*aln2/ck)
			}
		}
		h = hashVec(sigs, 1000.0, h)
		h = hashVec(tans, 10.0, h)
		h = hashVec(eqs, 10000000.0, h)
		h = hashVec(diss, 1000.0, h)
	}
	return h
}

func dissCbb(x, e1 float64) float64 {
	if x == 0.0 {
		return 0.0
	}
	if x < 0.05 {
		return x * (0.3333333333333333 + x*(-0.25+x*(0.11666666666666667+
			x*(-0.041666666666666664+x*(0.012301587301587301+x*(-0.003125+
				x*(0.0006999559082892416+x*-0.00014054232804232805)))))))
	}
	return (x - e1 - 0.5*e1*e1) / (x * x)
}

func benchVisco() uint32 {
	const G0, K0, gi = 1000.0, 2500.0, 0.27
	ws := [6]float64{0.18, 0.16, 0.14, 0.11, 0.08, 0.06}
	ts := [6]float64{0.005, 0.02, 0.08, 0.35, 1.5, 6.0}
	const NG, NT = 100, 500

	eps := make([]float64, NT*6)
	dts := make([]float64, NT)
	sigs := make([]float64, NT*6)
	tans := make([]float64, NT*36)
	diss := make([]float64, NT)
	h := uint32(2166136261)

	for g := 0; g < NG; g++ {
		a := 0.005 + 0.0002*float64(g%20)
		for t := 0; t < NT; t++ {
			w1 := triWave((t + (g*5)%40) % 40)
			w2 := triWave((t + 13 + (g*9)%40) % 40)
			e := eps[t*6 : t*6+6]
			e[0], e[1], e[2] = a*w1, -0.4*a*w1, 0.25*a*w2
			e[3], e[4], e[5] = 0.8*a*w2, -0.35*a*w1, 0.45*a*w2
			dts[t] = 0.004 + 0.001*float64((t+g)%7)
		}
		var s0Prev [6]float64
		var hb [6][6]float64
		clear(tans)
		for t := 0; t < NT; t++ {
			e := eps[t*6 : t*6+6]
			dt := dts[t]
			ev := e[0] + e[1] + e[2]
			em, p := ev/3.0, K0*ev
			d0, d1 := e[0]-em, e[1]-em
			d2 := -(d0 + d1)
			ns := [6]float64{2 * G0 * d0, 2 * G0 * d1, 2 * G0 * d2, G0 * e[3], G0 * e[4], G0 * e[5]}
			var ds [6]float64
			for k := 0; k < 6; k++ {
				ds[k] = ns[k] - s0Prev[k]
				s0Prev[k] = ns[k]
			}
			sg := [6]float64{p + gi*ns[0], p + gi*ns[1], p + gi*ns[2], gi * ns[3], gi * ns[4], gi * ns[5]}
			geff, dstep := G0*gi, 0.0
			dsd := ds[0]*ds[0] + ds[1]*ds[1] + ds[2]*ds[2] + 2*(ds[3]*ds[3]+ds[4]*ds[4]+ds[5]*ds[5])
			for m := 0; m < 6; m++ {
				gm, x := ws[m], dt/ts[m]
				e1 := -expm1K(-x)
				al, bt := 1.0-e1, e1/x
				gb := gm * bt
				hm := &hb[m]
				h0, h1, h2, h3, h4, h5 := hm[0], hm[1], hm[2], hm[3], hm[4], hm[5]
				aa := h0*h0 + h1*h1 + h2*h2 + 2*(h3*h3+h4*h4+h5*h5)
				ab := gm * (h0*ds[0] + h1*ds[1] + h2*ds[2] + 2*(h3*ds[3]+h4*ds[4]+h5*ds[5]))
				bb := gm * gm * dsd
				caa := 0.5 * e1 * (2.0 - e1)
				cab := (e1 * e1) / (2.0 * x)
				cbb := dissCbb(x, e1)
				dm := (caa*aa + 2.0*cab*ab + cbb*bb) / (2.0 * G0 * gm)
				if dm > 0 {
					dstep += dm
				}
				hm[0] = al*h0 + gb*ds[0]
				hm[1] = al*h1 + gb*ds[1]
				hm[2] = -(hm[0] + hm[1])
				hm[3] = al*h3 + gb*ds[3]
				hm[4] = al*h4 + gb*ds[4]
				hm[5] = al*h5 + gb*ds[5]
				for k := 0; k < 6; k++ {
					sg[k] += hm[k]
				}
				geff += G0 * gb
			}
			copy(sigs[t*6:t*6+6], sg[:])
			tn := tans[t*36 : t*36+36]
			diag, off := K0+1.3333333333333333*geff, K0-0.6666666666666666*geff
			tn[0], tn[1], tn[2] = diag, off, off
			tn[6], tn[7], tn[8] = off, diag, off
			tn[12], tn[13], tn[14] = off, off, diag
			tn[21], tn[28], tn[35] = geff, geff, geff
			diss[t] = dstep
		}
		h = hashVec(sigs, 10000.0, h)
		h = hashVec(tans, 100.0, h)
		h = hashVec(diss, 100000.0, h)
	}
	return h
}

func main() {
	_ = benchOgden() ^ benchJ2() ^ benchVisco()
	t0 := time.Now()
	h1 := benchOgden()
	d1 := time.Since(t0).Nanoseconds()
	t1 := time.Now()
	h2 := benchJ2()
	d2 := time.Since(t1).Nanoseconds()
	t2 := time.Now()
	h3 := benchVisco()
	d3 := time.Since(t2).Nanoseconds()
	fmt.Printf("%d %d %d %d %d %d\n", d1, d2, d3, h1, h2, h3)
}
