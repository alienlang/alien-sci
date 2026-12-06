// bench/quant/quant.go: Go arm of bench/quant, a line-by-line port of the exp.sobol, exp.pde_fd and exp.quant
// algorithms with the same operation order as the Alien and C arms (build with GOAMD64=v1 so nothing is fused).
// Usage: quant asian|psor|iv [threads].
package main

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
	"sync"
	"time"
)

func maxF(x, y float64) float64 {
	if x > y {
		return x
	}
	return y
}
func minF(x, y float64) float64 {
	if x < y {
		return x
	}
	return y
}
func absF(x float64) float64 {
	if x < 0.0 {
		return 0.0 - x
	}
	return x
}
func finiteF(x float64) bool { return x-x == 0.0 }

func pow2(n int64) float64 {
	acc := 1.0
	for {
		if n > 59 {
			acc = acc * 5.764607523034235e+17
			n -= 59
		} else if n < -59 {
			acc = acc * 1.734723475976807e-18
			n += 59
		} else if n >= 0 {
			return acc * float64(int64(1)<<uint(n))
		} else {
			return acc / float64(int64(1)<<uint(-n))
		}
	}
}
func scale2(y float64, k int64) float64 {
	if y == 0.0 || !(y-y == 0.0) {
		return y
	}
	for left := 2; ; left-- {
		if k > 1023 && left > 0 {
			y = y * 8.98846567431158e+307
			k -= 1023
		} else if k < -1022 && left > 0 {
			y = y * 2.004168360008973e-292
			k += 969
		} else if k > 1023 {
			return y * pow2(1023)
		} else if k < -1022 {
			return y * pow2(-1022)
		} else {
			return y * pow2(k)
		}
	}
}
func expKernel(hi, lo float64) float64 {
	r := hi - lo
	t2 := r * r
	p := (1.66666666666666019037e-01 + (t2 * (-2.77777777770155933842e-03 + (t2 * (6.61375632143793436117e-05 + (t2 * (-1.65339022054652515390e-06 + (t2 * 4.13813679705723846039e-08))))))))
	c := r - t2*p
	return 1.0 - ((lo - (r*c)/(2.0-c)) - hi)
}
func expReduced(x float64) float64 {
	if !(x == x) {
		return x
	}
	if x > 7.09782712893383973096e+02 {
		return math.Inf(1)
	}
	if x < -7.45133219101941108420e+02 {
		return 0.0
	}
	u := x * 1.4426950408889634
	var k int64
	if x < 0.0 {
		k = int64(u - 0.5)
	} else {
		k = int64(u + 0.5)
	}
	dk := float64(k)
	return scale2(expKernel(x-dk*6.93147180369123816490e-01, dk*1.90821492927058770002e-10), k)
}
func qexp(x float64) float64 {
	a := absF(x)
	if !(a < 0.3465) {
		return expReduced(x)
	}
	if a < 3.725290298461914e-09 {
		return 1.0 + x
	}
	return expKernel(x, 0.0)
}
func logPoly(m, dk float64) float64 {
	f := m - 1.0
	s := f / (2.0 + f)
	s2 := s * s
	s4 := s2 * s2
	t1 := s2 * (6.666666666666735130e-01 + s4*(2.857142874366239149e-01+s4*(1.818357216161805012e-01+s4*1.479819860511658591e-01)))
	t2 := s4 * (3.999999999940941908e-01 + s4*(2.222219843214978396e-01+s4*1.531383769920937332e-01))
	hfsq := (0.5 * f) * f
	return dk*6.93147180369123816490e-01 - ((hfsq - (s*(hfsq+(t1+t2)) + dk*1.90821492927058770002e-10)) - f)
}
func logScale(m, dk float64) float64 {
	for {
		if !(m < 4294967296.0) {
			m = m * 2.3283064365386963e-10
			dk = dk + 32.0
		} else if m < 2.3283064365386963e-10 {
			m = m * 4294967296.0
			dk = dk - 32.0
		} else if !(m < 256.0) {
			m = m * 0.00390625
			dk = dk + 8.0
		} else if m < 0.00390625 {
			m = m * 256.0
			dk = dk - 8.0
		} else if !(m < 2.0) {
			m = m * 0.5
			dk = dk + 1.0
		} else if m < 1.0 {
			m = m * 2.0
			dk = dk - 1.0
		} else if !(m < 1.4142135623730951) {
			return logPoly(m*0.5, dk+1.0)
		} else {
			return logPoly(m, dk)
		}
	}
}
func qlog(x float64) float64 {
	if !(x > 0.0) {
		if x == 0.0 {
			return math.Inf(-1)
		}
		return math.NaN()
	}
	if x > 1.7976931348623157e+308 {
		return x
	}
	if x == 1.0 {
		return 0.0
	}
	return logScale(x, 0.0)
}
func vhi(x float64) float64 {
	c := 134217729.0 * x
	return c - (c - x)
}

func erfSmallRatio(z float64) float64 {
	return ((1.28379167095512558561e-01 + (z * (-3.25042107247001499370e-01 + (z * (-2.84817495755985104766e-02 + (z * (-5.77027029648944159157e-03 + (z * -2.37630166566501626084e-05)))))))) / (1.0 + (z * (3.97917223959155352819e-01 + (z * (6.50222499887672944485e-02 + (z * (5.08130628187576562776e-03 + (z * (1.32494738004321644526e-04 + (z * -3.96022827877536812320e-06)))))))))))
}
func erfMidRatio(s float64) float64 {
	return ((-2.36211856075265944077e-03 + (s * (4.14856118683748331666e-01 + (s * (-3.72207876035701323847e-01 + (s * (3.18346619901161753674e-01 + (s * (-1.10894694282396677476e-01 + (s * (3.54783043256182359371e-02 + (s * -2.16637559486879084300e-03)))))))))))) / (1.0 + (s * (1.06420880400844228286e-01 + (s * (5.40397917702171048937e-01 + (s * (7.18286544141962662868e-02 + (s * (1.26171219808761642112e-01 + (s * (1.36370839120290507362e-02 + (s * 1.19844998467991074170e-02)))))))))))))
}
func erfcNearRatio(s float64) float64 {
	return ((-9.86494403484714822705e-03 + (s * (-6.93858572707181764372e-01 + (s * (-1.05586262253232909814e+01 + (s * (-6.23753324503260060396e+01 + (s * (-1.62396669462573470355e+02 + (s * (-1.84605092906711035994e+02 + (s * (-8.12874355063065934246e+01 + (s * -9.81432934416914548592e+00)))))))))))))) / (1.0 + (s * (1.96512716674392571292e+01 + (s * (1.37657754143519042600e+02 + (s * (4.34565877475229228821e+02 + (s * (6.45387271733267880336e+02 + (s * (4.29008140027567833386e+02 + (s * (1.08635005541779435134e+02 + (s * (6.57024977031928170135e+00 + (s * -6.04244152148580987438e-02)))))))))))))))))
}
func erfcFarRatio(s float64) float64 {
	return ((-9.86494292470009928597e-03 + (s * (-7.99283237680523006574e-01 + (s * (-1.77579549177547519889e+01 + (s * (-1.60636384855821916062e+02 + (s * (-6.37566443368389627722e+02 + (s * (-1.02509513161107724954e+03 + (s * -4.83519191608651397019e+02)))))))))))) / (1.0 + (s * (3.03380607434824582924e+01 + (s * (3.25792512996573918826e+02 + (s * (1.53672958608443695994e+03 + (s * (3.19985821950859553908e+03 + (s * (2.55305040643316442583e+03 + (s * (4.74528541206955367215e+02 + (s * -2.24409524465858183362e+01)))))))))))))))
}
func erfSmall(t float64) float64 { return t + t*erfSmallRatio(t*t) }
func erfcSmall(x float64) float64 {
	if x < 1.3877787807814457e-17 {
		return 1.0 - x
	}
	if x < 0.25 {
		return 1.0 - erfSmall(x)
	}
	if x < 0.84375 {
		return 0.5 - (x*erfSmallRatio(x*x) + (x - 0.5))
	}
	return (1.0 - 8.45062911510467529297e-01) - erfMidRatio(x-1.0)
}
func tailRatio(a float64) float64 {
	s := 2.0 / (a * a)
	if a < 4.040610178208843 {
		return erfcNearRatio(s)
	}
	return erfcFarRatio(s)
}
func lowerTailFar(a float64) float64 {
	ah := vhi(a)
	al := a - ah
	b := 0.0 - al*(ah+0.5*al)
	e1 := qexp((-0.5*ah)*ah - 0.5625)
	e2 := qexp(tailRatio(a) + b)
	return ((0.7071067811865476 / a) * e1) * e2
}
func lowerTail(a float64) float64 {
	if !(a < 1.7677669529663689) {
		if a > 38.5 {
			return 0.0
		}
		return lowerTailFar(a)
	}
	return 0.5 * erfcSmall(a*0.7071067811865476)
}
func normPdf(x float64) float64 {
	a := absF(x)
	if !(x == x) {
		return x
	}
	if a > 40.0 {
		return 0.0
	}
	if a < 1.0 {
		return 0.3989422804014327 * qexp((-0.5*a)*a)
	}
	ah := vhi(a)
	al := a - ah
	b := 0.0 - al*(ah+0.5*al)
	eb := 1.0 + b*(1.0+b*(0.5+b*0.16666666666666666))
	return (0.3989422804014327 * qexp((-0.5*ah)*ah)) * eb
}
func normCdf(x float64) float64 {
	if !(x == x) {
		return x
	}
	if x < 0.0 {
		return lowerTail(0.0 - x)
	}
	return 1.0 - lowerTail(x)
}
func acklamCenter(q float64) float64 {
	u := q - 0.5
	r := u * u
	return (((2.506628277459239e+00 + (r * (-3.066479806614716e+01 + (r * (1.383577518672690e+02 + (r * (-2.759285104469687e+02 + (r * (2.209460984245205e+02 + (r * -3.969683028665376e+01)))))))))) * u) / (1.0 + (r * (-1.328068155288572e+01 + (r * (6.680131188771972e+01 + (r * (-1.556989798598866e+02 + (r * (1.615858368580409e+02 + (r * -5.447609879822406e+01)))))))))))
}
func acklamTail(r float64) float64 {
	return ((2.938163982698783e+00 + (r * (4.374664141464968e+00 + (r * (-2.549732539343734e+00 + (r * (-2.400758277161838e+00 + (r * (-3.223964580411365e-01 + (r * -7.784894002430293e-03)))))))))) / (1.0 + (r * (3.754408661907416e+00 + (r * (2.445134137142996e+00 + (r * (3.224671290700398e-01 + (r * 7.784695709041462e-03)))))))))
}
func halleyTail(x, lq float64) float64 {
	a := 0.0 - x
	ah := vhi(a)
	al := a - ah
	b := 0.0 - al*(ah+0.5*al)
	pre := 0.7071067811865476 / a
	rs := tailRatio(a)
	lphi := (-0.5*ah)*ah + ((qlog(pre) - 0.5625) + (rs + b))
	g := lphi - lq
	m := (pre / 0.3989422804014327) * qexp(rs-0.5625)
	return x - (g*m)/(1.0+(g*(x*m+1.0))*0.5)
}
func halleyCenter(x, q float64) float64 {
	var e float64
	if q < 0.25 {
		e = lowerTail(0.0-x) - q
	} else {
		e = -0.5*erfSmall((0.0-x)*0.7071067811865476) - (q - 0.5)
	}
	u := e / normPdf(x)
	return x - u/(1.0+(x*u)*0.5)
}
func lowerQuantile(q float64) float64 {
	if q < 0.02425 {
		lq := qlog(q)
		return halleyTail(acklamTail(math.Sqrt(-2.0*lq)), lq)
	}
	return halleyCenter(acklamCenter(q), q)
}
func normInvCdf(p float64) float64 {
	if !(p > 0.0 && p < 1.0) {
		if p == 0.0 {
			return math.Inf(-1)
		}
		if p == 1.0 {
			return math.Inf(1)
		}
		return math.NaN()
	}
	if !(p > 0.5) {
		return lowerQuantile(p)
	}
	return 0.0 - lowerQuantile(1.0-p)
}

var jk = []int64{1, 0, 1, 2, 1, 1, 3, 3, 1, 1, 3, 1, 3, 2, 1, 1, 1, 4, 1, 1, 1, 3, 3, 4, 4, 1, 3, 5, 13,
	5, 2, 1, 1, 5, 5, 17, 5, 4, 1, 1, 5, 5, 5, 5, 7, 1, 1, 7, 11, 19, 5, 11, 1, 1, 5, 1, 1, 5, 13, 1, 1, 1, 3, 11,
	5, 14, 1, 3, 5, 5, 31, 6, 1, 1, 3, 3, 9, 7, 49, 6, 13, 1, 1, 1, 15, 21, 21, 6, 16, 1, 3, 1, 13, 27, 49,
	6, 19, 1, 1, 1, 15, 7, 5, 6, 22, 1, 3, 1, 15, 13, 25, 6, 25, 1, 1, 5, 5, 19, 61, 7, 1, 1, 3, 7, 11, 23, 15, 103,
	7, 4, 1, 3, 7, 13, 13, 15, 69}

func sobolDirs(dim int) []int64 {
	v := make([]int64, dim*32)
	for k := 1; k <= 32; k++ {
		v[k-1] = int64(1) << uint(32-k)
	}
	off := 0
	for j := 1; j < dim; j++ {
		s, a := jk[off], jk[off+1]
		base := j * 32
		for k := 1; k <= 32; k++ {
			if int64(k) <= s {
				v[base+k-1] = jk[off+2+k-1] << uint(32-k)
				continue
			}
			w := v[base+(k-int(s))-1]
			acc := w ^ (w >> uint(s))
			for i := int64(1); i < s; i++ {
				if (a>>uint((s-1)-i))&1 == 1 {
					acc ^= v[base+k-int(i+1)]
				}
			}
			v[base+k-1] = acc
		}
		off += 2 + int(s)
	}
	return v
}
func grayBit(n int64) int {
	c := 0
	for n&1 == 1 {
		n >>= 1
		c++
	}
	return c
}
func stateAt(dirs []int64, dim int, index int64, x []int64) {
	g := index ^ (index >> 1)
	for j := 0; j < dim; j++ {
		var acc int64
		gg := g
		for k := 0; gg != 0; k++ {
			if gg&1 == 1 {
				acc ^= dirs[j*32+k]
			}
			gg >>= 1
		}
		x[j] = acc
	}
}

func sliceStart(c, nc, n int64) int64 { return (n/nc)*c + ((n%nc)*c)/nc }

func runSlices(fn func(a, b int64) (float64, float64), n, nc int64, threads int) (float64, float64) {
	s := make([]float64, nc)
	s2 := make([]float64, nc)
	if threads < 1 {
		threads = 1
	}
	var wg sync.WaitGroup
	for t := 0; t < threads; t++ {
		wg.Add(1)
		go func(tid int) {
			defer wg.Done()
			for c := int64(tid); c < nc; c += int64(threads) {
				s[c], s2[c] = fn(sliceStart(c, nc, n), sliceStart(c+1, nc, n))
			}
		}(t)
	}
	wg.Wait()
	a, b := 0.0, 0.0
	for c := int64(0); c < nc; c++ {
		a = a + s[c]
		b = b + s2[c]
	}
	return a, b
}

type asianCtx struct {
	n              int
	ints           [63]int64
	reals          [63]float64
	dirs           []int64
	s, k, mdt, vdt float64
	half           int64
}

func bridgePlan(A *asianCtx) {
	n := A.n
	var mp [21]int64
	mp[n-1] = 1
	A.ints[0] = int64(n - 1)
	A.reals[2] = math.Sqrt(float64(n))
	j0 := int64(0)
	for i := 1; i < n; i++ {
		j := j0
		for mp[j] != 0 {
			j++
		}
		k := j
		for mp[k] == 0 {
			k++
		}
		l := j + (((k - 1) - j) >> 1)
		tl, tk, tj := float64(l+1), float64(k+1), float64(j)
		lw := (tk - tl) / (tk - tj)
		rw := (tl - tj) / (tk - tj)
		sd := math.Sqrt(((tl - tj) * (tk - tl)) / (tk - tj))
		if k+1 >= int64(n) {
			j0 = 0
		} else {
			j0 = k + 1
		}
		mp[l] = int64(i)
		A.ints[3*i], A.ints[3*i+1], A.ints[3*i+2] = l, j, k
		A.reals[3*i], A.reals[3*i+1], A.reals[3*i+2] = lw, rw, sd
	}
}
func asianSlice(A *asianCtx, a, b int64) (float64, float64) {
	n := A.n
	var st [21]int64
	var ws [42]float64
	s1, s2 := 0.0, 0.0
	if a >= b {
		return 0.0, 0.0
	}
	stateAt(A.dirs, n, a, st[:])
	for idx := a; idx < b; idx++ {
		for j := 0; j < n; j++ {
			ws[j] = normInvCdf(float64(st[j]+A.half) * 2.3283064365386963e-10)
		}
		for i := 0; i < n; i++ {
			l, j, k := A.ints[3*i], A.ints[3*i+1], A.ints[3*i+2]
			zi := A.reals[3*i+2] * ws[i]
			var w float64
			if i == 0 {
				w = zi
			} else if j == 0 {
				w = A.reals[3*i+1]*ws[int64(n)+k] + zi
			} else {
				w = (A.reals[3*i]*ws[int64(n)+(j-1)] + A.reals[3*i+1]*ws[int64(n)+k]) + zi
			}
			ws[int64(n)+l] = w
		}
		x, ax, wprev := A.s, 0.0, 0.0
		for j := 0; j < n; j++ {
			w := ws[n+j]
			dw := A.vdt * (w - wprev)
			x = x * qexp(A.mdt+dw)
			ax = ax + x
			wprev = w
		}
		val := maxF(ax/float64(n)-A.k, 0.0)
		s1 = s1 + val
		s2 = s2 + val*val
		if idx+1 < b {
			c := grayBit(idx)
			for j := 0; j < n; j++ {
				st[j] ^= A.dirs[j*32+c]
			}
		}
	}
	return s1, s2
}
func asian(threads int) float64 {
	s, k, tau, r, q, sigma := 100.0, 100.0, 1.0, 0.05, 0.02, 0.2
	steps := 12
	paths := int64(524288)
	A := &asianCtx{n: steps, s: s, k: k}
	dt := tau / float64(steps)
	A.mdt = ((r - q) - 0.5*(sigma*sigma)) * dt
	A.vdt = sigma * math.Sqrt(dt)
	m, p := int64(0), int64(1)
	for p < paths {
		m++
		p *= 2
	}
	A.half = int64(1) << uint(31-m)
	A.dirs = sobolDirs(steps)
	bridgePlan(A)
	nc := int64(64)
	if paths < 64 {
		nc = paths
	}
	sum, _ := runSlices(func(a, b int64) (float64, float64) { return asianSlice(A, a, b) }, paths, nc, threads)
	mean := sum / float64(paths)
	return qexp(0.0-r*tau) * mean
}

func psor() float64 {
	s, k, tau, r, q, sigma := 100.0, 100.0, 1.0, 0.05, 0.02, 0.2
	space, steps := 200, 2000
	m := space + space%2
	i0 := m / 2
	sdv := sigma * math.Sqrt(tau)
	drift := absF(((r - q) - 0.5*(sigma*sigma)) * tau)
	z := maxF(maxF(5.0*sdv, absF(qlog(k/s))+3.0*sdv), drift+4.0*sdv)
	dx := (2.0 * z) / float64(m)
	xmin := qlog(s) - z
	nu := 0.5 * (sigma * sigma)
	mu := (r - q) - nu
	halfMu := 0.5 * (absF(mu) * dx)
	nf := nu
	if halfMu > nu {
		e := qexp((-2.0 * halfMu) / nu)
		nf = halfMu * ((1.0 + e) / (1.0 - e))
	}
	fit := nf > nu
	lo := nf/(dx*dx) - mu/(2.0*dx)
	up := nf/(dx*dx) + mu/(2.0*dx)
	di := (-2.0*nu)/(dx*dx) - r
	theta := 0.5
	if fit {
		di = (0.0 - (lo + up)) - r
		theta = 1.0
	}
	tol := 1e-12 * maxF(1.0, k)
	dt := tau / float64(steps)
	if !((theta*dt)*(0.0-r) < 1.0) {
		fmt.Fprintln(os.Stderr, "pde: time step too large for the negative rate")
		os.Exit(2)
	}
	v := make([]float64, m+1)
	ob := make([]float64, m+1)
	wk := make([]float64, m+1)
	sv := make([]float64, m+1)
	eh := qexp(0.5 * dx)
	lk := qlog(k)
	for i := 0; i <= m; i++ {
		sv[i] = s * qexp(float64(i-i0)*dx)
	}
	for i := 0; i <= m; i++ {
		si := sv[i]
		x := xmin + float64(i)*dx
		xl, xr := x-0.5*dx, x+0.5*dx
		sl, sr := si/eh, si*eh
		var c float64
		if !(xl < lk) {
			c = 0.0
		} else if !(xr > lk) {
			c = k - (sr-sl)/dx
		} else {
			c = ((k * (lk - xl)) - (k - sl)) / dx
		}
		v[i] = c
		ob[i] = maxF(k-si, 0.0)
	}
	s0 := sv[0]
	thetas := [2]float64{theta, 1.0}
	hs := [2]float64{dt, 0.5 * dt}
	var sub, dia, sup, w, om [2]float64
	for t := 0; t < 2; t++ {
		th, h := thetas[t], hs[t]
		sub[t] = 0.0 - (th*h)*lo
		dia[t] = 1.0 - (th*h)*di
		sup[t] = 0.0 - (th*h)*up
		rho := 0.0
		if sub[t]*sup[t] > 0.0 {
			rho = (2.0 * math.Sqrt(sub[t]*sup[t])) / dia[t]
		}
		om[t] = 1.0
		if rho > 0.0 && rho < 1.0 {
			om[t] = 2.0 / (1.0 + math.Sqrt(1.0-rho*rho))
		}
		w[t] = (1.0 - th) * h
	}
	sweeps := int64(0)
	for n := 0; n < steps; n++ {
		cap := 64*int64(steps) + 1000
		lim := int64(268435456 / m)
		budget := lim
		if cap < lim {
			budget = cap
		}
		budget -= sweeps
		taun := float64(n+1) * dt
		half := taun - 0.5*dt
		parts, t := 1, 0
		if n < 2 {
			parts, t = 2, 1
		}
		used := 0.0
		for ph := 0; ph < parts; ph++ {
			tt := taun
			if parts == 2 && ph == 0 {
				tt = half
			}
			for i := 1; i < m; i++ {
				wk[i] = v[i] + w[t]*((lo*v[i-1]+di*v[i])+up*v[i+1])
			}
			fwd := maxF(k*qexp(0.0-r*tt)-s0*qexp(0.0-q*tt), 0.0)
			v[0] = maxF(fwd, k-s0)
			v[m] = 0.0
			it := int64(0)
			var u float64
			for {
				err := 0.0
				for i := 1; i < m; i++ {
					vi := v[i]
					gs := ((wk[i] - sub[t]*v[i-1]) - sup[t]*v[i+1]) / dia[t]
					vn := maxF(ob[i], vi+om[t]*(gs-vi))
					d := absF(vn - vi)
					v[i] = vn
					if d > err || !(d == d) {
						err = d
					}
				}
				if !(err == err) {
					u = -1.0
					break
				}
				if !(err > tol) {
					u = float64(it + 1)
					break
				}
				if it+1 >= budget || it >= 1000 {
					u = -1.0
					break
				}
				it++
			}
			if u < 0.0 {
				fmt.Fprintln(os.Stderr, "PSOR budget exhausted")
				os.Exit(2)
			}
			used = used + u
		}
		sweeps += int64(used)
	}
	return maxF(v[i0], 0.0)
}

type ivp struct {
	call                   bool
	a, b, lnfk, rt, target float64
}

func logRatio(a, b float64) float64 {
	x := a / b
	if x > 2.2250738585072014e-308 && x < 1.7976931348623157e+308 {
		return qlog(x)
	}
	return qlog(a) - qlog(b)
}

// erfQ is erf for |x| < 0.84375, the only range black reaches (|d| < 0.25, so |d / sqrt 2| < 0.18).
func erfQ(x float64) float64               { return erfSmall(x) }
func otmCall(a, b, d1, d2 float64) float64 { return maxF(a*normCdf(d1)-b*normCdf(d2), 0.0) }
func otmPut(a, b, d1, d2 float64) float64  { return maxF(b*normCdf(0.0-d2)-a*normCdf(0.0-d1), 0.0) }
func atmCall(a, b, d1, d2 float64) float64 {
	return 0.5*(a-b) + 0.5*(a*erfQ(d1*0.7071067811865476)-b*erfQ(d2*0.7071067811865476))
}
func black(call bool, a, b, lnfk, sd float64) float64 {
	d1 := lnfk/sd + 0.5*sd
	d2 := d1 - sd
	if absF(d1) < 0.25 && absF(d2) < 0.25 {
		c := atmCall(a, b, d1, d2)
		if call {
			return maxF(c, maxF(a-b, 0.0))
		}
		return maxF(c-(a-b), maxF(b-a, 0.0))
	}
	if a > b {
		if call {
			return (a - b) + otmPut(a, b, d1, d2)
		}
		return otmPut(a, b, d1, d2)
	}
	if call {
		return otmCall(a, b, d1, d2)
	}
	return (b - a) + otmCall(a, b, d1, d2)
}
func blackScale(a, b, lnfk, sd float64) float64 {
	d1 := lnfk/sd + 0.5*sd
	d2 := d1 - sd
	if absF(d1) < 0.25 && absF(d2) < 0.25 {
		return 0.5*absF(a-b) + 0.5*(absF(a*erfQ(d1*0.7071067811865476))+absF(b*erfQ(d2*0.7071067811865476)))
	}
	if a > b {
		return (a - b) + (b*normCdf(0.0-d2) + a*normCdf(0.0-d1))
	}
	return (b - a) + (a*normCdf(d1) + b*normCdf(d2))
}
func residual(p *ivp, sigma float64) float64 {
	sd := sigma * p.rt
	var v float64
	if sd > 0.0 {
		v = black(p.call, p.a, p.b, p.lnfk, sd)
	} else if p.call {
		v = maxF(p.a-p.b, 0.0)
	} else {
		v = maxF(p.b-p.a, 0.0)
	}
	return v - p.target
}
func brent(p *ivp, a, fa, b, fb, c, fc, d, e float64) float64 {
	for n := int64(0); ; n++ {
		if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
			c, fc, d, e = a, fa, b-a, b-a
		}
		if absF(fc) < absF(fb) {
			a, fa, b, fb, c, fc = b, fb, c, fc, b, fb
		}
		tol1 := 4.440892098500626e-16*absF(b) + 1e-320
		xm := 0.5 * (c - b)
		if !(absF(xm) > tol1) || fb == 0.0 || n >= 200 {
			return b
		}
		interp := !(absF(e) < tol1) && absF(fa) > absF(fb)
		pp, qq := 0.0, 1.0
		if interp {
			s := fb / fa
			if a == c {
				pp = (2.0 * xm) * s
				qq = 1.0 - s
			} else {
				qf, rf := fa/fc, fb/fc
				pp = s * (((2.0*xm)*qf)*(qf-rf) - (b-a)*(rf-1.0))
				qq = ((qf - 1.0) * (rf - 1.0)) * (s - 1.0)
			}
		}
		q0 := qq
		if pp > 0.0 {
			q0 = 0.0 - qq
		}
		p0 := absF(pp)
		accept := interp && (2.0*p0 < minF((3.0*xm)*q0-absF(tol1*q0), absF(e*q0)))
		d2, e2 := xm, xm
		if accept {
			d2, e2 = p0/q0, d
		}
		var step float64
		if absF(d2) > tol1 {
			step = d2
		} else if xm < 0.0 {
			step = 0.0 - tol1
		} else {
			step = tol1
		}
		bn := b + step
		a, fa, b, fb, d, e = b, fb, bn, residual(p, bn), d2, e2
	}
}
func halley(p *ivp, sigma, lo, hi float64) float64 {
	for n := int64(0); ; n++ {
		sd := sigma * p.rt
		d1 := p.lnfk/sd + 0.5*sd
		d2 := d1 - sd
		f := residual(p, sigma)
		vega := (p.a * normPdf(d1)) * p.rt
		lo2, hi2 := lo, hi
		if f < 0.0 {
			lo2 = sigma
		}
		if f > 0.0 {
			hi2 = sigma
		}
		dn := f / vega
		corr := 1.0 - (0.5*dn)*((d1*d2)/sigma)
		step := dn
		if corr > 0.5 && corr < 2.0 {
			step = dn / corr
		}
		cand := sigma - step
		next := 0.5 * (lo2 + hi2)
		if cand > lo2 && cand < hi2 {
			next = cand
		}
		if f == 0.0 {
			return sigma
		}
		if !(absF(next-sigma) > 1e-15*next) {
			return next
		}
		if n >= 60 {
			flo, fhi := residual(p, lo2), residual(p, hi2)
			return brent(p, lo2, flo, hi2, fhi, lo2, flo, hi2-lo2, hi2-lo2)
		}
		sigma, lo, hi = next, lo2, hi2
	}
}
func impliedVol(call bool, s, k, tau, r, q, price float64) float64 {
	a := s * qexp(0.0-q*tau)
	b := k * qexp(0.0-r*tau)
	var lower, upper float64
	if call {
		lower, upper = maxF(a-b, 0.0), a
	} else {
		lower, upper = maxF(b-a, 0.0), b
	}
	if !(finiteF(a) && finiteF(b) && a > 0.0 && b > 0.0) || price < lower || !(price < upper) || price == lower {
		return 0.0
	}
	p := &ivp{call, a, b, logRatio(a, b), math.Sqrt(tau), price}
	x := absF(p.lnfk)
	var g0 float64
	if x > 1e-12 {
		g0 = math.Sqrt((2.0 * x) / tau)
	} else {
		g0 = p.target / ((0.3989422804014327 * p.a) * p.rt)
	}
	g := g0
	if !(g0 > 1e-300) {
		g = 1e-300
	} else if g0 > 10.0 {
		g = 10.0
	}
	var lo, hi float64
	if residual(p, g) > 0.0 {
		lo, hi = 0.0, g
	} else {
		lo, hi = g, 2.0*g
		for !(residual(p, hi) > 0.0 || hi > 16384.0) {
			lo, hi = hi, 2.0*hi
		}
	}
	if !(residual(p, hi) > 0.0) {
		return 0.0
	}
	start := 0.5 * (lo + hi)
	if !(g < lo) && !(g > hi) {
		start = g
	}
	sigma := halley(p, start, lo, hi)
	if !(finiteF(sigma) && sigma > 0.0) {
		return 0.0
	}
	if absF(residual(p, sigma)) > 1e-9*p.target+1.4210854715202004e-14*blackScale(p.a, p.b, p.lnfk, sigma*p.rt) {
		return 0.0
	}
	return sigma
}
func bsValue(call bool, s, k, tau, r, q, sigma float64) float64 {
	a := s * qexp(0.0-q*tau)
	b := k * qexp(0.0-r*tau)
	sd := sigma * math.Sqrt(tau)
	if !(tau > 0.0) {
		if call {
			return maxF(s-k, 0.0)
		}
		return maxF(k-s, 0.0)
	}
	if !(sd > 0.0) || a == 0.0 || b == 0.0 {
		if call {
			return maxF(a-b, 0.0)
		}
		return maxF(b-a, 0.0)
	}
	return black(call, a, b, logRatio(a, b), sd)
}
func ivCase(i int64) float64 {
	u := (float64((i*7919)%100000) + 0.5) / 100000.0
	v := (float64((i*104729)%99991) + 0.5) / 99991.0
	w := (float64((i*15485863)%99989) + 0.5) / 99989.0
	call := i%2 == 0
	k := 100.0 * qexp(0.8*u-0.4)
	tau := 0.25 + 1.75*v
	sig := 0.1 + 0.5*w
	price := bsValue(call, 100.0, k, tau, 0.03, 0.01, sig)
	if !finiteF(price) {
		price = 0.0
	}
	return impliedVol(call, 100.0, k, tau, 0.03, 0.01, price)
}
func iv(threads int) float64 {
	sum, _ := runSlices(func(a, b int64) (float64, float64) {
		acc := 0.0
		for i := a; i < b; i++ {
			acc = acc + ivCase(i)
		}
		return acc, 0.0
	}, 100000, 64, threads)
	return sum
}

func main() {
	wl := "asian"
	threads := 1
	if len(os.Args) > 1 {
		wl = os.Args[1]
	}
	if len(os.Args) > 2 {
		threads, _ = strconv.Atoi(os.Args[2])
	}
	t0 := time.Now()
	var x float64
	switch wl {
	case "psor":
		x = psor()
	case "iv":
		x = iv(threads)
	default:
		x = asian(threads)
	}
	ms := float64(time.Since(t0).Nanoseconds()) / 1e6
	rss := "0"
	if st, err := os.ReadFile("/proc/self/status"); err == nil {
		for _, ln := range strings.Split(string(st), "\n") {
			if strings.HasPrefix(ln, "VmHWM:") {
				rss = strings.TrimSuffix(strings.TrimSpace(ln[6:]), " kB")
			}
		}
	}
	fmt.Printf("ms=%.3f sum=%016x value=%s rss_kb=%s\n", ms, math.Float64bits(x), strconv.FormatFloat(x, 'g', 17, 64), rss)
}
