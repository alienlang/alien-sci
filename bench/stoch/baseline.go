// Apples-to-apples Go baseline for bench/stoch.
package main

import (
	"fmt"
	"math"
	"math/bits"
	"os"
	"runtime"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

func quant(x, scale float64) int64 {
	y := x * scale
	if y < 0 {
		return int64(y - 0.5)
	}
	return int64(y + 0.5)
}

func sm64Mix(z uint64) uint64 {
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9
	z = (z ^ (z >> 27)) * 0x94D049BB133111EB
	return z ^ (z >> 31)
}

type rngState struct {
	s0, s1, s2, s3 uint64
}

func seedRng(seed, stream int64) rngState {
	const gamma uint64 = 0x9E3779B97F4A7C15
	m0 := sm64Mix(uint64(seed) + gamma)
	st := sm64Mix(m0 ^ (uint64(stream) + gamma))
	st += gamma
	s0 := sm64Mix(st)
	st += gamma
	s1 := sm64Mix(st)
	st += gamma
	s2 := sm64Mix(st)
	st += gamma
	s3 := sm64Mix(st)
	if (s0 | s1 | s2 | s3) == 0 {
		s0 = 1
	}
	return rngState{s0, s1, s2, s3}
}

func (r *rngState) next() uint64 {
	res := bits.RotateLeft64(r.s1*5, 7) * 9
	t := r.s1 << 17
	r.s2 ^= r.s0
	r.s3 ^= r.s1
	r.s1 ^= r.s2
	r.s0 ^= r.s3
	r.s2 ^= t
	r.s3 = bits.RotateLeft64(r.s3, 45)
	return res
}

type zigTables struct {
	ki [256]uint64
	wi [256]float64
	fi [257]float64
}

func newZigTables() *zigTables {
	const rCut = 3.6541528853610092
	const vArea = 0.0049286732339746484
	zt := &zigTables{}
	var xs [257]float64
	fr := math.Exp(-0.5 * rCut * rCut)
	xs[0] = vArea / fr
	xs[1] = rCut
	zt.fi[0] = 0.0
	zt.fi[1] = fr
	for i := 2; i < 256; i++ {
		fn := zt.fi[i-1] + vArea/xs[i-1]
		if fn >= 1.0 {
			xs[i] = 0.0
		} else {
			xs[i] = math.Sqrt(-2.0 * math.Log(fn))
		}
		zt.fi[i] = math.Exp(-0.5 * xs[i] * xs[i])
	}
	xs[256] = 0.0
	zt.fi[256] = 1.0
	for i := 0; i < 256; i++ {
		xnext := xs[i+1]
		if i == 0 {
			xnext = rCut
		}
		ratio := (xnext / xs[i]) * 9007199254740992.0
		if ratio > 0.0 && ratio < 9007199254740992.0 {
			zt.ki[i] = uint64(ratio)
		}
		zt.wi[i] = xs[i] * 1.1102230246251565e-16
	}
	return zt
}

func (zt *zigTables) slow(r *rngState, i int, neg uint64, u53 uint64) float64 {
	tries := 0
	for {
		if i == 0 {
			for t := 0; ; t++ {
				u1 := float64((r.next()>>11)+1) * 1.1102230246251565e-16
				u2 := float64((r.next()>>11)+1) * 1.1102230246251565e-16
				tx := -math.Log(u1) / 3.6541528853610092
				ty := -math.Log(u2)
				if 2.0*ty >= tx*tx || t >= 64 {
					mag := 3.6541528853610092 + tx
					if neg != 0 {
						return -mag
					}
					return mag
				}
			}
		}
		x := float64(u53) * zt.wi[i]
		u := float64(r.next()>>11) * 1.1102230246251565e-16
		y0 := zt.fi[i]
		y1 := zt.fi[i+1]
		if y0+u*(y1-y0) < math.Exp(-0.5*x*x) || tries >= 64 {
			if neg != 0 {
				return -x
			}
			return x
		}
		w := r.next()
		u53 = w >> 11
		i = int(w & 255)
		neg = (w >> 8) & 1
		if u53 < zt.ki[i] {
			mag := float64(u53) * zt.wi[i]
			if neg != 0 {
				return -mag
			}
			return mag
		}
		tries++
	}
}

func (zt *zigTables) normal(r *rngState) float64 {
	w := r.next()
	u53 := w >> 11
	i := int(w & 255)
	neg := (w >> 8) & 1
	if u53 < zt.ki[i] {
		mag := float64(u53) * zt.wi[i]
		if neg != 0 {
			return -mag
		}
		return mag
	}
	return zt.slow(r, i, neg, u53)
}

func sortedQ(s []float64, q float64) float64 {
	n := len(s)
	if n <= 1 {
		return s[0]
	}
	pos := q * float64(n-1)
	lo := int(pos)
	hi := lo
	if lo+1 < n {
		hi = lo + 1
	}
	frac := pos - float64(lo)
	return s[lo] + frac*(s[hi]-s[lo])
}

func runSde4d(threads int) string {
	const N = 32768
	dt := 0.005
	sdt := math.Sqrt(dt)
	corr := [16]float64{
		1.0, 0.65, -0.25, 0.15,
		0.65, 1.0, -0.15, 0.35,
		-0.25, -0.15, 1.0, -0.55,
		0.15, 0.35, -0.55, 1.0,
	}
	var chol [16]float64
	for j := 0; j < 4; j++ {
		s := 0.0
		for k := 0; k < j; k++ {
			s += chol[j*4+k] * chol[j*4+k]
		}
		chol[j*4+j] = math.Sqrt(corr[j*4+j] - s)
		for i := j + 1; i < 4; i++ {
			s2 := 0.0
			for k := 0; k < j; k++ {
				s2 += chol[i*4+k] * chol[j*4+k]
			}
			chol[i*4+j] = (corr[i*4+j] - s2) / chol[j*4+j]
		}
	}
	var l [16]float64
	for i := 0; i < 16; i++ {
		l[i] = chol[i] * sdt
	}
	zt := newZigTables()
	term := make([]float64, N*4)
	worker := func(lo, hi int) {
		p1 := [4]float64{0.05, 0.03, 1.8, 1.2}
		p2 := [4]float64{0.0, 0.0, 0.2, -0.1}
		sig := [4]float64{0.22, 0.28, 0.45, 0.40}
		for p := lo; p < hi; p++ {
			r := seedRng(20261206, int64(p))
			x0, x1, x2, x3 := 1.0, 1.0, 0.5, -0.5
			for k := 0; k < 200; k++ {
				z0 := zt.normal(&r)
				z1 := zt.normal(&r)
				z2 := zt.normal(&r)
				z3 := zt.normal(&r)
				dw0 := l[0] * z0
				dw1 := l[4]*z0 + l[5]*z1
				dw2 := (l[8]*z0 + l[9]*z1) + l[10]*z2
				dw3 := ((l[12]*z0+l[13]*z1)+l[14]*z2) + l[15]*z3
				x0 = (x0 + (p1[0]*x0)*dt) + (sig[0]*x0)*dw0 + (0.5*(sig[0]*sig[0]))*x0*(dw0*dw0-dt)
				x1 = (x1 + (p1[1]*x1)*dt) + (sig[1]*x1)*dw1 + (0.5*(sig[1]*sig[1]))*x1*(dw1*dw1-dt)
				x2 = (x2 + (p1[2]*(p2[2]-x2))*dt) + sig[2]*dw2
				x3 = (x3 + (p1[3]*(p2[3]-x3))*dt) + sig[3]*dw3
			}
			term[4*p+0] = x0
			term[4*p+1] = x1
			term[4*p+2] = x2
			term[4*p+3] = x3
		}
	}
	if threads <= 1 {
		worker(0, N)
	} else {
		if threads > 64 {
			threads = 64
		}
		var wg sync.WaitGroup
		for c := 0; c < threads; c++ {
			lo := (N * c) / threads
			hi := (N * (c + 1)) / threads
			wg.Add(1)
			go func(a, b int) {
				defer wg.Done()
				worker(a, b)
			}(lo, hi)
		}
		wg.Wait()
	}
	parts := make([]string, 0, 12)
	col := make([]float64, N)
	for d := 0; d < 4; d++ {
		s := 0.0
		for p := 0; p < N; p++ {
			v := term[4*p+d]
			col[p] = v
			s += v
		}
		mean := s / float64(N)
		sq := 0.0
		for _, v := range col {
			e := v - mean
			sq += e * e
		}
		vr := sq / float64(N-1)
		sort.Float64s(col)
		q50 := sortedQ(col, 0.5)
		parts = append(parts, strconv.FormatInt(quant(mean, 1e6), 10),
			strconv.FormatInt(quant(vr, 1e6), 10),
			strconv.FormatInt(quant(q50, 1e6), 10))
	}
	return strings.Join(parts, ":")
}

func gbLess(ta float64, ra int, tb float64, rb int) bool {
	return ta < tb || (ta == tb && ra < rb)
}

func gbSiftDown(hr, rp []int, tau []float64, pos, m int) {
	for {
		l := (pos << 1) + 1
		if l >= m {
			return
		}
		r := l + 1
		best := l
		if r < m && gbLess(tau[hr[r]], hr[r], tau[hr[l]], hr[l]) {
			best = r
		}
		if gbLess(tau[hr[best]], hr[best], tau[hr[pos]], hr[pos]) {
			r1, r2 := hr[pos], hr[best]
			hr[pos], hr[best] = r2, r1
			rp[r2], rp[r1] = pos, best
			pos = best
		} else {
			return
		}
	}
}

func gbSiftUp(hr, rp []int, tau []float64, pos int) {
	for pos > 0 {
		par := (pos - 1) >> 1
		if gbLess(tau[hr[pos]], hr[pos], tau[hr[par]], hr[par]) {
			r1, r2 := hr[pos], hr[par]
			hr[pos], hr[par] = r2, r1
			rp[r2], rp[r1] = pos, par
			pos = par
		} else {
			return
		}
	}
}

func runSsa200() string {
	const NS, M, maxEv = 100, 200, 250000
	pop := make([]int64, NS)
	rKind := make([]uint8, M)
	rS1 := make([]int, M)
	stoichSp := make([]int, M)
	stoichDv := make([]int64, M)
	rate := make([]float64, M)
	prop := make([]float64, M)
	tau := make([]float64, M)
	depOff := make([]int, M+1)
	depRxn := make([]int, 0, 400)
	hr := make([]int, M)
	rp := make([]int, M)

	for s := 0; s < NS; s++ {
		pop[s] = 10
		r0, r1 := 2*s, 2*s+1
		if s == 0 {
			rKind[r0] = 0
			rate[r0] = 12.0
		} else {
			rKind[r0] = 1
			rS1[r0] = s - 1
			rate[r0] = 1.0
		}
		stoichSp[r0] = s
		stoichDv[r0] = 1
		rKind[r1] = 1
		rS1[r1] = s
		rate[r1] = 1.0
		stoichSp[r1] = s
		stoichDv[r1] = -1
	}
	for j := 0; j < M; j++ {
		depOff[j] = len(depRxn)
		s := stoichSp[j]
		deg := 2*s + 1
		if deg != j {
			depRxn = append(depRxn, deg)
		}
		if s+1 < NS {
			act := 2 * (s + 1)
			if act != j {
				depRxn = append(depRxn, act)
			}
		}
	}
	depOff[M] = len(depRxn)

	rng := seedRng(20261206, 0)
	for r := 0; r < M; r++ {
		a := 0.0
		if rKind[r] == 0 {
			a = rate[r]
		} else if pop[rS1[r]] > 0 {
			a = rate[r] * float64(pop[rS1[r]])
		}
		prop[r] = a
		if a > 0.0 {
			u := float64((rng.next()>>11)+1) * 1.1102230246251565e-16
			tau[r] = -math.Log(u) / a
		} else {
			tau[r] = math.Inf(1)
		}
		hr[r] = r
		rp[r] = r
	}
	for i := (M >> 1) - 1; i >= 0; i-- {
		gbSiftDown(hr, rp, tau, i, M)
	}
	tCur := 0.0
	events := 0
	for events < maxEv {
		mu := hr[0]
		tNext := tau[mu]
		if math.IsInf(tNext, 0) || math.IsNaN(tNext) || tNext > 1.0e9 {
			break
		}
		tCur = tNext
		events++
		pop[stoichSp[mu]] += stoichDv[mu]
		anew := 0.0
		if rKind[mu] == 0 {
			anew = rate[mu]
		} else if pop[rS1[mu]] > 0 {
			anew = rate[mu] * float64(pop[rS1[mu]])
		}
		prop[mu] = anew
		if anew > 0.0 {
			u := float64((rng.next()>>11)+1) * 1.1102230246251565e-16
			tau[mu] = tCur + (-math.Log(u) / anew)
		} else {
			tau[mu] = math.Inf(1)
		}
		gbSiftDown(hr, rp, tau, 0, M)
		for d := depOff[mu]; d < depOff[mu+1]; d++ {
			r := depRxn[d]
			aold := prop[r]
			an := 0.0
			if rKind[r] == 0 {
				an = rate[r]
			} else if pop[rS1[r]] > 0 {
				an = rate[r] * float64(pop[rS1[r]])
			}
			if an == aold {
				continue
			}
			told := tau[r]
			prop[r] = an
			var tf float64
			if an <= 0.0 {
				tf = math.Inf(1)
			} else if aold > 0.0 && !math.IsInf(told, 0) && !math.IsNaN(told) {
				rem := told - tCur
				if rem < 0.0 {
					rem = 0.0
				}
				tf = tCur + (aold/an)*rem
				if math.IsInf(tf, 0) || math.IsNaN(tf) {
					tf = math.Inf(1)
				}
			} else {
				u := float64((rng.next()>>11)+1) * 1.1102230246251565e-16
				tf = tCur + (-math.Log(u) / an)
			}
			tau[r] = tf
			if tf < told {
				gbSiftUp(hr, rp, tau, rp[r])
			} else {
				gbSiftDown(hr, rp, tau, rp[r], M)
			}
		}
	}
	var sumPop int64
	for _, v := range pop {
		sumPop += v
	}
	return fmt.Sprintf("%d:%d:%d:%d:%d:%d:%d:%d",
		events, sumPop, pop[0], pop[25], pop[50], pop[75], pop[99], quant(tCur, 1e4))
}

func runOufpt(threads int) string {
	const N = 65536
	dt := 0.005
	tMax := 400.0 * dt
	sigSdt := math.Sqrt(dt)
	zt := newZigTables()
	fpts := make([]float64, N)
	worker := func(lo, hi int) int {
		hits := 0
		for p := lo; p < hi; p++ {
			r := seedRng(20261206, int64(p))
			x := 0.0
			fpt := -1.0
			for k := 0; ; k++ {
				if x >= 1.0 {
					fpt = float64(k) * dt
					hits++
					break
				}
				if k == 400 {
					break
				}
				z := zt.normal(&r)
				x = (x + (1.5*(0.0-x))*dt) + sigSdt*z
			}
			fpts[p] = fpt
		}
		return hits
	}
	hits := 0
	if threads <= 1 {
		hits = worker(0, N)
	} else {
		if threads > 64 {
			threads = 64
		}
		counts := make([]int, threads)
		var wg sync.WaitGroup
		for c := 0; c < threads; c++ {
			lo := (N * c) / threads
			hi := (N * (c + 1)) / threads
			wg.Add(1)
			go func(idx, a, b int) {
				defer wg.Done()
				counts[idx] = worker(a, b)
			}(c, lo, hi)
		}
		wg.Wait()
		for _, hc := range counts {
			hits += hc
		}
	}
	sumH, sumC := 0.0, 0.0
	hbuf := make([]float64, 0, hits)
	for _, v := range fpts {
		if v >= 0.0 {
			sumH += v
			sumC += v
			hbuf = append(hbuf, v)
		} else {
			sumC += tMax
		}
	}
	hprob := float64(hits) / float64(N)
	mfpt := 0.0
	if hits > 0 {
		mfpt = sumH / float64(hits)
	}
	sq := 0.0
	for _, v := range hbuf {
		e := v - mfpt
		sq += e * e
	}
	vfpt := 0.0
	if hits > 1 {
		vfpt = sq / float64(hits-1)
	}
	mcens := sumC / float64(N)
	q50 := tMax
	if hits > 0 {
		sort.Float64s(hbuf)
		q50 = sortedQ(hbuf, 0.5)
	}
	return fmt.Sprintf("%d:%d:%d:%d:%d:%d",
		hits, quant(hprob, 1e6), quant(mfpt, 1e6), quant(vfpt, 1e6), quant(mcens, 1e6), quant(q50, 1e6))
}

func dispatch(work string, threads int) string {
	switch work {
	case "sde4d":
		return runSde4d(threads)
	case "ssa200":
		return runSsa200()
	case "oufpt":
		return runOufpt(threads)
	default:
		panic("unknown workload: " + work)
	}
}

func main() {
	if len(os.Args) < 4 {
		fmt.Fprintf(os.Stderr, "usage: %s <work> <threads> <reps>\n", os.Args[0])
		os.Exit(1)
	}
	work := os.Args[1]
	threads, _ := strconv.Atoi(os.Args[2])
	reps, _ := strconv.Atoi(os.Args[3])
	runtime.GOMAXPROCS(threads)
	chk := dispatch(work, threads)
	best := -1.0
	for i := 0; i < reps; i++ {
		t0 := time.Now()
		cur := dispatch(work, threads)
		dt := float64(time.Since(t0).Nanoseconds()) * 1e-6
		if cur != chk {
			panic("checksum drift")
		}
		if best < 0 || dt < best {
			best = dt
		}
	}
	fmt.Printf("%.3f %s\n", best, chk)
}
