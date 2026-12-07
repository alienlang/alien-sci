// bench/quad_nd/baseline.go -- Go arm for 6-language QAGS / QAWO / HCubature benchmark.
package main

import (
	"fmt"
	"math"
	"math/bits"
	"time"
)

const (
	epsF64   = 2.220446049250313e-16
	uflowF64 = 2.2250738585072014e-308
	oflowF64 = 1.7976931348623157e308
	gmL2     = 0.3585685828003181
	gmL4     = 0.9486832980505138
	gmL5     = 0.6882472016116853
)

var cos24 = [13]float64{
	1.0, 0.9914448613738104, 0.9659258262890683, 0.9238795325112867,
	0.8660254037844387, 0.7933533402912352, 0.7071067811865476, 0.6087614290087207,
	0.5, 0.38268343236508984, 0.25881904510252074, 0.13052619222005157, 0.0,
}

func fnvVec(v []float64) uint32 {
	var h uint32 = 2166136261
	for _, x := range v {
		s := x * 1048576.0
		var q int64
		if s < 0.0 {
			q = int64(s - 0.5)
		} else {
			q = int64(s + 0.5)
		}
		h = (h ^ uint32(uint64(q)&0xffffffff)) * 16777619
	}
	return h
}

func qkError(err0, resasc, resabs float64) float64 {
	e1 := err0
	if resasc != 0.0 && err0 != 0.0 {
		q := (200.0 * err0) / resasc
		if q < 1.0 {
			e1 = resasc * q * math.Sqrt(q)
		} else {
			e1 = resasc
		}
	}
	fl := 50.0 * epsF64 * resabs
	if resabs > uflowF64/(50.0*epsF64) && fl > e1 {
		e1 = fl
	}
	return e1
}

var xg15 = [7]float64{
	0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
	0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
	0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
	0.207784955007898467600689403773245,
}
var wk15 = [7]float64{
	0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
	0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
	0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
	0.204432940075298892414161999234649,
}
var wg15 = [4]float64{
	0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
	0.381830050505118944950369775488975, 0.417959183673469387755102040816327,
}

func gk15Raw(f func(float64) float64, a, b float64) (float64, float64, float64, float64) {
	c, h := 0.5*a+0.5*b, 0.5*b-0.5*a
	dh := math.Abs(h)
	fc := f(c)
	var fv1, fv2 [7]float64
	resk := fc * 0.209482141084727828012999174891714
	resg := fc * wg15[3]
	rabs := math.Abs(fc) * 0.209482141084727828012999174891714
	for j := 0; j < 7; j++ {
		u := h * xg15[j]
		fv1[j], fv2[j] = f(c-u), f(c+u)
		s := fv1[j] + fv2[j]
		resk += wk15[j] * s
		rabs += wk15[j] * (math.Abs(fv1[j]) + math.Abs(fv2[j]))
		if j&1 != 0 {
			resg += wg15[j>>1] * s
		}
	}
	mean := 0.5 * resk
	rasc := 0.209482141084727828012999174891714 * math.Abs(fc-mean)
	for j := 0; j < 7; j++ {
		rasc += wk15[j] * (math.Abs(fv1[j]-mean) + math.Abs(fv2[j]-mean))
	}
	rabs *= dh
	rasc *= dh
	return resk * h, qkError(math.Abs((resk-resg)*h), rasc, rabs), rabs, rasc
}

var xg21 = [10]float64{
	0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
	0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
	0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
	0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
	0.294392862701460198131126603103866, 0.148874338981631210884826001129720,
}
var wk21 = [10]float64{
	0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
	0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
	0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
	0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
	0.142775938577060080797094273138717, 0.147739104901338491374841515972068,
}
var wg21 = [5]float64{
	0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
	0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
	0.295524224714752870173892994651338,
}

func gk21Raw(f func(float64) float64, a, b float64) (float64, float64, float64, float64) {
	c, h := 0.5*a+0.5*b, 0.5*b-0.5*a
	dh := math.Abs(h)
	fc := f(c)
	var fv1, fv2 [10]float64
	resk := fc * 0.149445554002916905664936468389821
	resg := 0.0
	rabs := math.Abs(fc) * 0.149445554002916905664936468389821
	for j := 0; j < 10; j++ {
		u := h * xg21[j]
		fv1[j], fv2[j] = f(c-u), f(c+u)
		s := fv1[j] + fv2[j]
		resk += wk21[j] * s
		rabs += wk21[j] * (math.Abs(fv1[j]) + math.Abs(fv2[j]))
		if j&1 != 0 {
			resg += wg21[j>>1] * s
		}
	}
	mean := 0.5 * resk
	rasc := 0.149445554002916905664936468389821 * math.Abs(fc-mean)
	for j := 0; j < 10; j++ {
		rasc += wk21[j] * (math.Abs(fv1[j]-mean) + math.Abs(fv2[j]-mean))
	}
	rabs *= dh
	rasc *= dh
	return resk * h, qkError(math.Abs((resk-resg)*h), rasc, rabs), rabs, rasc
}

func wynnStep(ep *[52]float64, r3 *[3]float64, pn, pnres *int) (float64, float64) {
	n := *pn
	cur := ep[n-1]
	if n < 3 {
		return cur, oflowF64
	}
	*pnres++
	newelm := (n - 1) / 2
	ep[n+1] = cur
	ep[n-1] = oflowF64
	num, k1 := n, n-1
	bestR, bestE, early := cur, oflowF64, false
	for i := 1; i <= newelm; i++ {
		k2, k3 := k1-1, k1-2
		res, e0, e1 := ep[k1+2], ep[k3], ep[k2]
		e2 := res
		e1abs := math.Abs(e1)
		d2 := e2 - e1
		err2, tol2 := math.Abs(d2), math.Max(math.Abs(e2), e1abs)*epsF64
		d3 := e1 - e0
		err3, tol3 := math.Abs(d3), math.Max(e1abs, math.Abs(e0))*epsF64
		if err2 <= tol2 && err3 <= tol3 {
			bestR, bestE, early = res, err2+err3, true
			break
		}
		e3 := ep[k1]
		ep[k1] = e1
		d1 := e1 - e3
		err1, tol1 := math.Abs(d1), math.Max(e1abs, math.Abs(e3))*epsF64
		if err1 <= tol1 || err2 <= tol2 || err3 <= tol3 {
			n = i + i - 1
			break
		}
		ss := 1.0/d1 + 1.0/d2 - 1.0/d3
		if math.IsNaN(ss) || math.IsInf(ss, 0) || math.Abs(ss*e1) <= 1.0e-4 {
			n = i + i - 1
			break
		}
		rn := e1 + 1.0/ss
		ep[k1] = rn
		k1 -= 2
		er := err2 + math.Abs(rn-e2) + err3
		if er <= bestE {
			bestE, bestR = er, rn
		}
	}
	if early {
		*pn = n
		return bestR, math.Max(bestE, 5.0*epsF64*math.Abs(bestR))
	}
	if n == 50 {
		n = 49
	}
	ib := 0
	if num&1 == 0 {
		ib = 1
	}
	for i := 0; i <= newelm; i++ {
		ep[ib] = ep[ib+2]
		ib += 2
	}
	if num != n {
		off := num - n
		for i := 0; i < n; i++ {
			ep[i] = ep[off+i]
		}
	}
	var e0 float64
	if *pnres < 4 {
		r3[*pnres-1] = bestR
		e0 = oflowF64
	} else {
		e0 = math.Abs(bestR-r3[2]) + math.Abs(bestR-r3[1]) + math.Abs(bestR-r3[0])
		r3[0], r3[1], r3[2] = r3[1], r3[2], bestR
	}
	*pn = n
	return bestR, math.Max(e0, 5.0*epsF64*math.Abs(bestR))
}

func heapPush4(buf []float64, sz int, a, b, v, e float64) {
	pos := sz
	buf[4*pos], buf[4*pos+1], buf[4*pos+2], buf[4*pos+3] = a, b, v, e
	for pos > 0 {
		par := (pos - 1) / 2
		if buf[4*pos+3] > buf[4*par+3] {
			for k := 0; k < 4; k++ {
				buf[4*pos+k], buf[4*par+k] = buf[4*par+k], buf[4*pos+k]
			}
			pos = par
		} else {
			break
		}
	}
}

func heapPop4(buf []float64, psz *int) (float64, float64, float64, float64) {
	a, b, v, e := buf[0], buf[1], buf[2], buf[3]
	*psz--
	nsz := *psz
	if nsz == 0 {
		return a, b, v, e
	}
	for k := 0; k < 4; k++ {
		buf[k] = buf[4*nsz+k]
	}
	pos := 0
	for {
		l, r := 2*pos+1, 2*pos+2
		if l >= nsz {
			break
		}
		best := l
		if r < nsz && buf[4*r+3] > buf[4*l+3] {
			best = r
		}
		if buf[4*best+3] > buf[4*pos+3] {
			for k := 0; k < 4; k++ {
				buf[4*pos+k], buf[4*best+k] = buf[4*best+k], buf[4*pos+k]
			}
			pos = best
		} else {
			break
		}
	}
	return a, b, v, e
}

func quadQags(f func(float64) float64, a, b, atol, rtol float64, cap int) float64 {
	v0, e0, _, _ := gk21Raw(f, a, b)
	ebnd := math.Max(atol, rtol*math.Abs(v0))
	if e0 <= ebnd || cap <= 1 {
		return v0
	}
	buf := make([]float64, cap*4)
	var ep [52]float64
	var r3 [3]float64
	buf[0], buf[1], buf[2], buf[3] = a, b, v0, e0
	ep[0] = v0
	area, errsum, resBest, errBest := v0, e0, v0, oflowF64
	erlarg, ertest, small := e0, ebnd, math.Abs(b-a)*0.375
	n, hsz, dsz, epN, nres, ktmin := 1, 1, 0, 1, 0, 0
	ir1, ir2, ir3, ierro := 0, 0, 0, 0
	extrap, noext := false, false
	for {
		var a1, b2, rOld, eOld float64
		if !noext && extrap {
			doExt := ierro >= 3 || erlarg <= ertest
			if !doExt {
				found := false
				for hsz > 0 {
					a1, b2, rOld, eOld = heapPop4(buf, &hsz)
					if math.Abs(b2-a1) > small {
						found = true
						break
					}
					dst := cap - dsz - 1
					buf[4*dst], buf[4*dst+1], buf[4*dst+2], buf[4*dst+3] = a1, b2, rOld, eOld
					dsz++
				}
				if !found {
					doExt = true
				}
			}
			if doExt {
				ep[epN] = area
				epN++
				reseps, abseps := wynnStep(&ep, &r3, &epN, &nres)
				ktmin++
				if ktmin > 5 && errBest < 1.0e-3*errsum {
					break
				}
				if !math.IsNaN(reseps) && !math.IsInf(reseps, 0) && !math.IsNaN(abseps) && !math.IsInf(abseps, 0) && abseps < errBest {
					ktmin = 0
					resBest, errBest = reseps, abseps
					ertest = math.Max(atol, rtol*math.Abs(reseps))
					if errBest <= ertest {
						return resBest
					}
				}
				if epN == 1 {
					noext = true
				}
				for dsz > 0 {
					src := cap - dsz
					heapPush4(buf, hsz, buf[4*src], buf[4*src+1], buf[4*src+2], buf[4*src+3])
					hsz++
					dsz--
				}
				small *= 0.5
				erlarg = errsum
				extrap = false
				continue
			}
		} else {
			if hsz == 0 {
				break
			}
			a1, b2, rOld, eOld = heapPop4(buf, &hsz)
			if !noext && n > 1 && math.Abs(b2-a1) <= small {
				dst := cap - dsz - 1
				buf[4*dst], buf[4*dst+1], buf[4*dst+2], buf[4*dst+3] = a1, b2, rOld, eOld
				dsz++
				extrap = true
				continue
			}
		}
		mid := 0.5*a1 + 0.5*b2
		if mid == a1 || mid == b2 || math.Abs(b2-a1) <= 100.0*epsF64*(math.Abs(a1)+math.Abs(b2))+1000.0*uflowF64 {
			heapPush4(buf, hsz, a1, b2, rOld, eOld)
			hsz++
			break
		}
		v1, e1, _, sc1 := gk21Raw(f, a1, mid)
		v2, e2, _, sc2 := gk21Raw(f, mid, b2)
		a12, e12 := v1+v2, e1+e2
		area += a12 - rOld
		errsum = math.Max(0.0, errsum+e12-eOld)
		if sc1 != e1 && sc2 != e2 && math.Abs(rOld-a12) <= 1.0e-5*math.Abs(a12) && e12 >= 0.99*eOld {
			if extrap {
				ir2++
			} else {
				ir1++
			}
		}
		if n > 10 && e12 > eOld {
			ir3++
		}
		if ir2 >= 5 {
			ierro = 3
		}
		ebnd = math.Max(atol, rtol*math.Abs(area))
		ertest = ebnd
		erlarg = math.Max(0.0, erlarg-eOld)
		if math.Abs(mid-a1) > small {
			erlarg += e12
		}
		heapPush4(buf, hsz, a1, mid, v1, e1)
		hsz++
		heapPush4(buf, hsz, mid, b2, v2, e2)
		hsz++
		n++
		if errsum <= ebnd || ir1+ir2 >= 10 || ir3 >= 20 || n >= cap {
			break
		}
	}
	sv, se := 0.0, 0.0
	for i := 0; i < hsz; i++ {
		sv += buf[4*i+2]
		se += buf[4*i+3]
	}
	for i := cap - dsz; i < cap; i++ {
		sv += buf[4*i+2]
		se += buf[4*i+3]
	}
	if !math.IsNaN(resBest) && !math.IsInf(resBest, 0) && !math.IsNaN(errBest) && !math.IsInf(errBest, 0) && errBest < se {
		return resBest
	}
	return sv
}

func cos24At(idx int) float64 {
	r := idx % 48
	if r <= 12 {
		return cos24[r]
	} else if r <= 24 {
		return -cos24[24-r]
	} else if r <= 36 {
		return -cos24[r-24]
	}
	return cos24[48-r]
}

func solveTriAnchor(ap, p2, sp, cp, m1, m2 float64, startM int, vout *[48]float64) float64 {
	sz := 49 - startM
	var asub, d0, u1, u2, rhs [48]float64
	for idx := 0; idx < sz; idx++ {
		m := idx + startM
		k := float64(2 * m)
		if m == 1 {
			d0[idx], u1[idx] = 2.0-p2/12.0, p2/24.0
			rhs[idx] = -4.0*cp/3.0 - ap*m1 - ap*sp/12.0
		} else {
			asub[idx] = p2 / (2.0 * (k - 1.0) * (k - 2.0))
			d0[idx] = 2.0 - p2/(k*k-1.0)
			u1[idx] = p2 / (2.0 * (k + 1.0) * (k + 2.0))
			rhs[idx] = -4.0*cp/(k*k-1.0) -
				2.0*ap*sp/((k+1.0)*((k+1.0)*(k+1.0)-1.0)) +
				2.0*ap*sp/((k-1.0)*((k-1.0)*(k-1.0)-1.0))
		}
	}
	if startM == 2 {
		rhs[0] -= asub[0] * m2
	}
	rhs[sz-1] -= u1[sz-1] * (-2.0 * cp / (98.0*98.0 - 1.0))
	mpiv := oflowF64
	for i := 0; i < sz-1; i++ {
		if math.Abs(asub[i+1]) > math.Abs(d0[i]) {
			d0[i], asub[i+1] = asub[i+1], d0[i]
			u1[i], d0[i+1] = d0[i+1], u1[i]
			u2[i], u1[i+1] = u1[i+1], u2[i]
			rhs[i], rhs[i+1] = rhs[i+1], rhs[i]
		}
		if math.Abs(d0[i]) < mpiv {
			mpiv = math.Abs(d0[i])
		}
		fac := 0.0
		if d0[i] != 0.0 {
			fac = asub[i+1] / d0[i]
		}
		d0[i+1] -= fac * u1[i]
		u1[i+1] -= fac * u2[i]
		rhs[i+1] -= fac * rhs[i]
	}
	if math.Abs(d0[sz-1]) < mpiv {
		mpiv = math.Abs(d0[sz-1])
	}
	vout[sz-1] = rhs[sz-1] / d0[sz-1]
	vout[sz-2] = (rhs[sz-2] - u1[sz-2]*vout[sz-1]) / d0[sz-2]
	for i := sz - 3; i >= 0; i-- {
		vout[i] = (rhs[i] - u1[i]*vout[i+1] - u2[i]*vout[i+2]) / d0[i]
	}
	return mpiv
}

func qawoMoments(p float64) [25]float64 {
	ap := math.Abs(p)
	sp, cp, p2 := math.Sin(ap), math.Cos(ap), ap*ap
	m0 := 2.0 * sp / ap
	m1 := 2.0 * (sp - ap*cp) / p2
	m2 := (2.0*(p2-4.0)*sp + 8.0*ap*cp) / (p2 * ap)
	var m [25]float64
	m[0], m[1], m[2] = m0, m1, m2
	if ap > 24.0 {
		for k := 2; k < 24; k++ {
			kf := float64(k)
			k2m1 := kf*kf - 1.0
			if k&1 != 0 {
				m[k+1] = (kf + 1.0) * (m[k-1]/(kf-1.0) - (2.0*m[k]+4.0*sp/k2m1)/ap)
			} else {
				m[k+1] = (kf + 1.0) * (m[k-1]/(kf-1.0) + (2.0*m[k]+4.0*cp/k2m1)/ap)
			}
		}
	} else {
		var v2, v1 [48]float64
		piv2 := solveTriAnchor(ap, p2, sp, cp, m1, m2, 2, &v2)
		res2 := math.Abs((2.0-p2/12.0)*m2 + (p2/24.0)*v2[0] - (-4.0*cp/3.0 - ap*m1 - ap*sp/12.0))
		sm := 2
		vsel := &v2
		if !(res2 <= 1.0e-10 && piv2 >= 1.0e-3) {
			solveTriAnchor(ap, p2, sp, cp, m1, m2, 1, &v1)
			if math.Abs(v1[0]-m2) <= res2 {
				sm = 1
				vsel = &v1
			}
		}
		for i := 1; i <= 12; i++ {
			if i == 1 && sm == 2 {
				m[2*i] = m2
			} else {
				m[2*i] = vsel[i-sm]
			}
		}
		for i := 1; i < 12; i++ {
			k := float64(2*i + 1)
			m[2*i+1] = -2.0*sp/(k*k-1.0) - 0.5*ap*(m[2*i+2]/(k+1.0)-m[2*i]/(k-1.0))
		}
	}
	if p < 0.0 {
		for k := 1; k < 25; k += 2 {
			m[k] = -m[k]
		}
	}
	return m
}

func qawoPanel(a, b, aa, bb, omega float64, isCos bool) (float64, float64) {
	c, h := 0.5*a+0.5*b, 0.5*b-0.5*a
	pp := omega * h
	ap := math.Abs(pp)
	if ap <= 4.0 {
		v, e, _, _ := gk15Raw(func(x float64) float64 {
			d := x - 0.6
			fv := math.Exp(-aa*x) / (1.0 + bb*d*d)
			if isCos {
				return fv * math.Cos(omega*x)
			}
			return fv * math.Sin(omega*x)
		}, a, b)
		return v, e
	}
	var fe [13]float64
	var fo [12]float64
	for j := 0; j < 12; j++ {
		d := h * cos24[j]
		xp, xm := c+d, c-d
		dp, dm := xp-0.6, xm-0.6
		fp := math.Exp(-aa*xp) / (1.0 + bb*dp*dp)
		fm := math.Exp(-aa*xm) / (1.0 + bb*dm*dm)
		fe[j], fo[j] = 0.5*(fp+fm), 0.5*(fp-fm)
	}
	dc := c - 0.6
	fe[12] = math.Exp(-aa*c) / (1.0 + bb*dc*dc)
	var c24 [25]float64
	var c12 [13]float64
	for k := 0; k <= 24; k++ {
		if k&1 == 0 {
			endSgn := 0.5
			if (k>>1)&1 != 0 {
				endSgn = -0.5
			}
			s := 0.5*fe[0] + endSgn*fe[12]
			for j := 1; j < 12; j++ {
				s += fe[j] * cos24At(k*j)
			}
			v := s * (2.0 / 12.0)
			if k == 0 || k == 24 {
				c24[k] = 0.5 * v
			} else {
				c24[k] = v
			}
		} else {
			s := 0.5 * fo[0]
			for j := 1; j < 12; j++ {
				s += fo[j] * cos24At(k*j)
			}
			c24[k] = s * (2.0 / 12.0)
		}
	}
	for k := 0; k <= 12; k++ {
		if k&1 == 0 {
			endSgn := 0.5
			if (k>>1)&1 != 0 {
				endSgn = -0.5
			}
			s := 0.5*fe[0] + endSgn*fe[12]
			for j := 1; j < 6; j++ {
				s += fe[2*j] * cos24At(k*j*2)
			}
			v := s * (2.0 / 6.0)
			if k == 0 || k == 12 {
				c12[k] = 0.5 * v
			} else {
				c12[k] = v
			}
		} else {
			s := 0.5 * fo[0]
			for j := 1; j < 6; j++ {
				s += fo[2*j] * cos24At(k*j*2)
			}
			c12[k] = s * (2.0 / 6.0)
		}
	}
	ms := qawoMoments(pp)
	ev24, od24, ev12, od12 := 0.0, 0.0, 0.0, 0.0
	for k := 0; k <= 24; k += 2 {
		ev24 += c24[k] * ms[k]
	}
	for k := 1; k < 24; k += 2 {
		od24 += c24[k] * ms[k]
	}
	for k := 0; k <= 12; k += 2 {
		ev12 += c12[k] * ms[k]
	}
	for k := 1; k < 12; k += 2 {
		od12 += c12[k] * ms[k]
	}
	co, si := math.Cos(omega*c), math.Sin(omega*c)
	var v24, v12 float64
	if isCos {
		v24, v12 = h*(co*ev24-si*od24), h*(co*ev12-si*od12)
	} else {
		v24, v12 = h*(si*ev24+co*od24), h*(si*ev12+co*od12)
	}
	tail := math.Abs(c24[22]) + math.Abs(c24[23]) + math.Abs(c24[24])
	return v24, math.Max(math.Max(math.Abs(v24-v12), math.Abs(h)*tail*(2.0/ap)), 50.0*epsF64*math.Abs(v24))
}

func quadQawo(a, b, aa, bb, omega float64, isCos bool, atol, rtol float64, cap int) float64 {
	v0, e0 := qawoPanel(a, b, aa, bb, omega, isCos)
	if e0 <= math.Max(atol, rtol*math.Abs(v0)) || cap <= 1 {
		return v0
	}
	buf := make([]float64, cap*4)
	buf[0], buf[1], buf[2], buf[3] = a, b, v0, e0
	n, hsz, stall := 1, 1, 0
	area, errsum := v0, e0
	for {
		a1, b2, r0, eOld := heapPop4(buf, &hsz)
		mid := 0.5*a1 + 0.5*b2
		if mid == a1 || mid == b2 {
			heapPush4(buf, hsz, a1, b2, r0, eOld)
			hsz++
			break
		}
		v1, e1 := qawoPanel(a1, mid, aa, bb, omega, isCos)
		v2, e2 := qawoPanel(mid, b2, aa, bb, omega, isCos)
		a12, e12 := v1+v2, e1+e2
		area += a12 - r0
		errsum = math.Max(0.0, errsum+e12-eOld)
		if math.Abs(r0-a12) <= 1.0e-5*math.Abs(a12) && e12 >= 0.99*eOld {
			stall++
		}
		heapPush4(buf, hsz, a1, mid, v1, e1)
		hsz++
		heapPush4(buf, hsz, mid, b2, v2, e2)
		hsz++
		n++
		if errsum <= math.Max(atol, rtol*math.Abs(area)) || stall >= 15 || n >= cap {
			break
		}
	}
	sv := 0.0
	for i := 0; i < hsz; i++ {
		sv += buf[4*i+2]
	}
	return sv
}

func gm7Eval(f func([]float64) float64, c, h []float64, d int) (float64, float64, int) {
	var pt [12]float64
	copy(pt[:d], c[:d])
	s1 := f(pt[:d])
	s2, s3 := 0.0, 0.0
	bestAx, bestD4, bestHw := -1, -1.0, -1.0
	for i := 0; i < d; i++ {
		ci, hi := c[i], h[i]
		ahi := math.Abs(hi)
		d2, d3 := gmL2*hi, gmL4*hi
		pt[i] = ci + d2
		f2p := f(pt[:d])
		pt[i] = ci - d2
		f2m := f(pt[:d])
		pt[i] = ci + d3
		f3p := f(pt[:d])
		pt[i] = ci - d3
		f3m := f(pt[:d])
		pt[i] = ci
		v2, v3 := f2p+f2m, f3p+f3m
		s2 += v2
		s3 += v3
		d4 := math.Abs((v3 - 2.0*s1) - 7.0*(v2-2.0*s1))
		can := ahi > 100.0*epsF64*(math.Abs(ci)+ahi)+1000.0*uflowF64 && ci-0.5*ahi != ci && ci+0.5*ahi != ci
		if can && (bestAx < 0 || d4 > 1.1*bestD4 || (d4 >= 0.9*bestD4 && ahi > bestHw)) {
			bestAx, bestD4, bestHw = i, d4, ahi
		}
	}
	s4 := 0.0
	for i := 0; i < d-1; i++ {
		ci, di := c[i], gmL4*h[i]
		for j := i + 1; j < d; j++ {
			cj, dj := c[j], gmL4*h[j]
			pt[i], pt[j] = ci+di, cj+dj
			s4 += f(pt[:d])
			pt[j] = cj - dj
			s4 += f(pt[:d])
			pt[i], pt[j] = ci-di, cj+dj
			s4 += f(pt[:d])
			pt[j] = cj - dj
			s4 += f(pt[:d])
			pt[j] = cj
		}
		pt[i] = ci
	}
	for i := 0; i < d; i++ {
		pt[i] = c[i] - gmL5*h[i]
	}
	s5 := 0.0
	ncorn, gcur := 1<<d, 0
	for step := 0; step < ncorn; step++ {
		s5 += f(pt[:d])
		nxt := step + 1
		if nxt < ncorn {
			gnxt := nxt ^ (nxt >> 1)
			diff := gcur ^ gnxt
			bit := bits.TrailingZeros(uint(diff))
			if gnxt&diff != 0 {
				pt[bit] = c[bit] + gmL5*h[bit]
			} else {
				pt[bit] = c[bit] - gmL5*h[bit]
			}
			gcur = gnxt
		}
	}
	vol := 1.0
	for i := 0; i < d; i++ {
		vol *= 2.0 * h[i]
	}
	df := float64(d)
	w1 := (12824.0 - 9120.0*df + 400.0*df*df) / 19683.0
	w2, w3 := 980.0/6561.0, (1820.0-400.0*df)/19683.0
	w4, w5 := 200.0/19683.0, 6859.0/(19683.0*float64(ncorn))
	wp1 := (729.0 - 950.0*df + 50.0*df*df) / 729.0
	wp2, wp3, wp4 := 245.0/486.0, (265.0-100.0*df)/1458.0, 25.0/729.0
	i7 := vol * (w1*s1 + w2*s2 + w3*s3 + w4*s4 + w5*s5)
	i5 := vol * (wp1*s1 + wp2*s2 + wp3*s3 + wp4*s4)
	return i7, math.Abs(i7 - i5), bestAx
}

func bheapPush(buf []float64, sz, d, stride int, c, h []float64, val, err float64, ax int) {
	pos, eoff := sz, 2*d+1
	base := pos * stride
	copy(buf[base:base+d], c[:d])
	copy(buf[base+d:base+2*d], h[:d])
	buf[base+2*d], buf[base+eoff], buf[base+2*d+2] = val, err, float64(ax)
	for pos > 0 {
		par := (pos - 1) / 2
		if buf[pos*stride+eoff] > buf[par*stride+eoff] {
			for k := 0; k < stride; k++ {
				buf[pos*stride+k], buf[par*stride+k] = buf[par*stride+k], buf[pos*stride+k]
			}
			pos = par
		} else {
			break
		}
	}
}

func bheapDrop(buf []float64, psz *int, d, stride int) {
	*psz--
	nsz, eoff := *psz, 2*d+1
	if nsz == 0 {
		return
	}
	copy(buf[:stride], buf[nsz*stride:(nsz+1)*stride])
	pos := 0
	for {
		l, r := 2*pos+1, 2*pos+2
		if l >= nsz {
			break
		}
		best := l
		if r < nsz && buf[r*stride+eoff] > buf[l*stride+eoff] {
			best = r
		}
		if buf[best*stride+eoff] > buf[pos*stride+eoff] {
			for k := 0; k < stride; k++ {
				buf[pos*stride+k], buf[best*stride+k] = buf[best*stride+k], buf[pos*stride+k]
			}
			pos = best
		} else {
			break
		}
	}
}

func quadHcubature(f func([]float64) float64, d int, atol, rtol float64, cap int) float64 {
	var c0, h0 [12]float64
	for i := 0; i < d; i++ {
		c0[i], h0[i] = 0.5, 0.5
	}
	v0, e0, ax0 := gm7Eval(f, c0[:d], h0[:d], d)
	if e0 <= math.Max(atol, rtol*math.Abs(v0)) || cap <= 1 {
		return v0
	}
	stride := 2*d + 3
	buf := make([]float64, cap*stride)
	bheapPush(buf, 0, d, stride, c0[:d], h0[:d], v0, e0, ax0)
	n, area, errsum := 1, v0, e0
	for {
		ax := int(buf[2*d+2])
		if ax < 0 {
			break
		}
		var cc, hh, cl, cr [12]float64
		copy(cc[:d], buf[:d])
		copy(hh[:d], buf[d:2*d])
		vo, eo := buf[2*d], buf[2*d+1]
		bheapDrop(buf, &n, d, stride)
		hhalf, ca := 0.5*hh[ax], cc[ax]
		hh[ax] = hhalf
		copy(cl[:d], cc[:d])
		copy(cr[:d], cc[:d])
		cl[ax], cr[ax] = ca-hhalf, ca+hhalf
		vl, el, axl := gm7Eval(f, cl[:d], hh[:d], d)
		vr, er, axr := gm7Eval(f, cr[:d], hh[:d], d)
		area += (vl + vr) - vo
		errsum = math.Max(0.0, errsum+(el+er)-eo)
		bheapPush(buf, n, d, stride, cl[:d], hh[:d], vl, el, axl)
		n++
		bheapPush(buf, n, d, stride, cr[:d], hh[:d], vr, er, axr)
		n++
		if errsum <= math.Max(atol, rtol*math.Abs(area)) {
			sv, se := 0.0, 0.0
			for i := 0; i < n; i++ {
				sv += buf[i*stride+2*d]
				se += buf[i*stride+2*d+1]
			}
			if se <= math.Max(atol, rtol*math.Abs(sv)) || n >= cap {
				return sv
			}
			area, errsum = sv, se
		} else if n >= cap {
			break
		}
	}
	sv := 0.0
	for i := 0; i < n; i++ {
		sv += buf[i*stride+2*d]
	}
	return sv
}

func main() {
	out1 := make([]float64, 500)
	out2 := make([]float64, 200)
	out3 := make([]float64, 6)
	t0 := time.Now()
	for i := 0; i < 500; i++ {
		switch i % 3 {
		case 0:
			alpha := 0.2 + 0.72*(float64(i/3)/167.0)
			beta := 0.25 + 0.01*float64(i%29)
			out1[i] = quadQags(func(x float64) float64 { return math.Pow(x, -alpha) * math.Exp(-beta*x) }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
		case 1:
			om := 6.0 + float64(i%25)
			cc := 20.0 + 2.0*float64(i%31)
			pk := 0.2 + 0.6*(float64(i%17)/17.0)
			out1[i] = quadQags(func(x float64) float64 { d := x - pk; return math.Cos(om*x) / (1.0 + cc*d*d) }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
		default:
			aa := 0.5 + 0.02*float64(i%41)
			bb := 0.5 + 0.1*float64(i%19)
			out1[i] = quadQags(func(t float64) float64 {
				u := (1.0 - t) / t
				fx := 2.0 * math.Exp(-aa*u*u) * math.Cos(bb*u)
				if fx == 0.0 {
					return 0.0
				}
				return (fx / t) / t
			}, 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
		}
	}
	ns1 := time.Since(t0).Nanoseconds()
	t1 := time.Now()
	for i := 0; i < 200; i++ {
		omega := 100.0 + 49900.0*(float64(i)/199.0)
		aa := 0.3 + 0.02*float64(i%37)
		bb := 10.0 + 1.5*float64(i%23)
		out2[i] = quadQawo(0.0, 1.5, aa, bb, omega, i&1 == 0, 1.0e-11, 1.0e-11, 200)
	}
	ns2 := time.Since(t1).Nanoseconds()
	t2 := time.Now()
	out3[0] = quadHcubature(func(x []float64) float64 {
		d0, d1, d2 := x[0]-0.35, x[1]-0.52, x[2]-0.68
		return 1.0 / ((0.25 + d0*d0) * (0.25 + d1*d1) * (0.25 + d2*d2))
	}, 3, 1.0e-8, 1.0e-8, 4000)
	out3[1] = quadHcubature(func(x []float64) float64 {
		s := 1.0 + 0.6*x[0] + 0.5*x[1] + 0.4*x[2]
		s2 := s * s
		return 1.0 / (s2 * s2)
	}, 3, 1.0e-8, 1.0e-8, 4000)
	out3[2] = quadHcubature(func(x []float64) float64 {
		return math.Exp(-(1.5*x[0]*x[0] + 2.5*x[1]*x[1] + 3.5*x[2]*x[2]))
	}, 3, 1.0e-8, 1.0e-8, 4000)
	out3[3] = quadHcubature(func(x []float64) float64 {
		d0, d1, d2, d3 := x[0]-0.3, x[1]-0.45, x[2]-0.55, x[3]-0.7
		return 1.0 / ((0.36 + d0*d0) * (0.36 + d1*d1) * (0.36 + d2*d2) * (0.36 + d3*d3))
	}, 4, 1.0e-8, 1.0e-8, 6000)
	out3[4] = quadHcubature(func(x []float64) float64 {
		s := 1.0 + 0.35*x[0] + 0.3*x[1] + 0.25*x[2] + 0.2*x[3]
		s2 := s * s
		return 1.0 / (s2 * s2 * s)
	}, 4, 1.0e-8, 1.0e-8, 6000)
	out3[5] = quadHcubature(func(x []float64) float64 {
		return math.Exp(-(0.5*x[0]*x[0] + x[1]*x[1] + 1.5*x[2]*x[2] + 2.0*x[3]*x[3]))
	}, 4, 1.0e-8, 1.0e-8, 6000)
	ns3 := time.Since(t2).Nanoseconds()
	fmt.Printf("%d %d %d %d %d %d\n", ns1, ns2, ns3, fnvVec(out1), fnvVec(out2), fnvVec(out3))
}
