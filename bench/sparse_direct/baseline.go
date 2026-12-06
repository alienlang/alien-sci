// Go reference baseline for the 6-language sparse direct & eigen benchmark.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func lcgStep(s uint32) uint32 { return uint32(uint64(s)*1664525 + 1013904223) }

func fold6(h int32, v float64) int32 {
	x := v * 1.0e6
	var q int64
	if x < 0.0 {
		q = int64(x - 0.5)
	} else {
		q = int64(x + 0.5)
	}
	return int32((int64(h)*65599 + q) & 0x7FFFFFFF)
}

type Csr struct {
	nrows, ncols int
	indptr       []int
	indices      []int
	data         []float64
}

func csrPoisson2d(nx, ny int) Csr {
	n := nx * ny
	nnz := 5*n - 2*(nx+ny)
	indptr := make([]int, n+1)
	indices := make([]int, 0, nnz)
	data := make([]float64, 0, nnz)
	for i := 0; i < nx; i++ {
		for j := 0; j < ny; j++ {
			k := i*ny + j
			indptr[k] = len(indices)
			if i > 0 { indices = append(indices, k-ny); data = append(data, -1.0) }
			if j > 0 { indices = append(indices, k-1); data = append(data, -1.0) }
			indices = append(indices, k); data = append(data, 4.0)
			if j+1 < ny { indices = append(indices, k+1); data = append(data, -1.0) }
			if i+1 < nx { indices = append(indices, k+ny); data = append(data, -1.0) }
		}
	}
	indptr[n] = len(indices)
	return Csr{n, n, indptr, indices, data}
}

func csrTranspose(a Csr) Csr {
	indptr := make([]int, a.ncols+1)
	for _, c := range a.indices { indptr[c+1]++ }
	for i := 0; i < a.ncols; i++ { indptr[i+1] += indptr[i] }
	cur := make([]int, a.ncols)
	copy(cur, indptr)
	indices := make([]int, len(a.indices))
	data := make([]float64, len(a.data))
	for i := 0; i < a.nrows; i++ {
		for k := a.indptr[i]; k < a.indptr[i+1]; k++ {
			c := a.indices[k]
			pos := cur[c]
			cur[c]++
			indices[pos] = i
			data[pos] = a.data[k]
		}
	}
	return Csr{a.ncols, a.nrows, indptr, indices, data}
}

func csrFromRectLcg(m, n, nnz int, seed uint32) Csr {
	ri := make([]int, nnz)
	ci := make([]int, nnz)
	vi := make([]float64, nnz)
	s := seed
	for k := 0; k < nnz; k++ {
		s = lcgStep(s); ri[k] = int(s>>8) % m
		s = lcgStep(s); ci[k] = int(s>>8) % n
		s = lcgStep(s); vi[k] = float64(s>>8)*1.1920928955078125e-7 - 1.0
	}
	p := make([]int, m+1)
	for _, r := range ri { p[r+1]++ }
	for i := 0; i < m; i++ { p[i+1] += p[i] }
	cur := make([]int, m)
	copy(cur, p)
	ind := make([]int, nnz)
	dat := make([]float64, nnz)
	for k := 0; k < nnz; k++ {
		pos := cur[ri[k]]
		cur[ri[k]]++
		ind[pos] = ci[k]
		dat[pos] = vi[k]
	}
	t2 := csrTranspose(csrTranspose(Csr{m, n, p, ind, dat}))
	np := make([]int, m+1)
	ni := make([]int, 0, nnz)
	nd := make([]float64, 0, nnz)
	for i := 0; i < m; i++ {
		np[i] = len(ni)
		rstart := len(ni)
		for k := t2.indptr[i]; k < t2.indptr[i+1]; k++ {
			c := t2.indices[k]
			v := t2.data[k]
			if len(ni) > rstart && ni[len(ni)-1] == c {
				nd[len(nd)-1] += v
			} else {
				ni = append(ni, c)
				nd = append(nd, v)
			}
		}
	}
	np[m] = len(ni)
	return Csr{m, n, np, ni, nd}
}

func spmv(a Csr, x, y []float64) {
	for i := 0; i < a.nrows; i++ {
		s := 0.0
		for k := a.indptr[i]; k < a.indptr[i+1]; k++ {
			s += a.data[k] * x[a.indices[k]]
		}
		y[i] = s
	}
}

func amdFlip(x int) int { return -2 - x }

func amdOrder(a Csr) []int {
	n := a.nrows
	nnzOff := 0
	for i := 0; i < n; i++ {
		for k := a.indptr[i]; k < a.indptr[i+1]; k++ {
			if a.indices[k] != i { nnzOff++ }
		}
	}
	iwmax := nnzOff + nnzOff/5 + 2*n + 64
	pe := make([]int, n+1)
	nv := make([]int, n+1)
	vlen := make([]int, n+1)
	elen := make([]int, n+1)
	w := make([]int, n+1)
	deg := make([]int, n+1)
	head := make([]int, n+1)
	nxt := make([]int, n+1)
	last := make([]int, n+1)
	hhead := make([]int, n+1)
	hval := make([]int, n+1)
	hmark := make([]int, n+1)
	iw := make([]int, iwmax)
	for i := 0; i <= n; i++ { head[i] = -1; hhead[i] = -1; nxt[i] = -1; last[i] = -1; nv[i] = 1; w[i] = 1 }
	pfree, nel := 0, 0
	for i := 0; i < n; i++ {
		pe[i] = pfree
		for k := a.indptr[i]; k < a.indptr[i+1]; k++ {
			if a.indices[k] != i { iw[pfree] = a.indices[k]; pfree++ }
		}
		dg := pfree - pe[i]
		vlen[i] = dg; deg[i] = dg
		if dg == 0 {
			pe[i] = -1; elen[i] = amdFlip(nel); nel++; w[i] = 0
		} else {
			h := head[dg]; nxt[i] = h; last[i] = -1
			if h >= 0 { last[h] = i }
			head[dg] = i
		}
	}
	mindeg, wflg, lemax, stamp := 0, 2, 0, 0
	for nel < n {
		for mindeg < n && head[mindeg] < 0 { mindeg++ }
		if mindeg >= n { break }
		k := head[mindeg]
		{
			p, q := last[k], nxt[k]
			if q >= 0 { last[q] = p }
			if p >= 0 { nxt[p] = q } else { head[mindeg] = q }
			nxt[k] = -1; last[k] = -1
		}
		if pfree+n > iwmax {
			for i := 0; i < n; i++ {
				if pe[i] >= 0 && vlen[i] > 0 { f := iw[pe[i]]; iw[pe[i]] = amdFlip(i); pe[i] = f }
			}
			src, dst := 0, 0
			for src < pfree {
				val := iw[src]
				if val <= -2 {
					i := amdFlip(val); f := pe[i]; ln := vlen[i]
					iw[src] = 0; iw[dst] = f
					for t := 1; t < ln; t++ { iw[dst+t] = iw[src+t] }
					pe[i] = dst; src += ln; dst += ln
				} else { src++ }
			}
			pfree = dst
		}
		kp, kel, kln, nvk := pe[k], elen[k], vlen[k], nv[k]
		w[k] = 0; elen[k] = amdFlip(nel); vlen[k] = 0; nel += nvk
		pk1, pk2, dk := pfree, pfree, 0
		for p := kp; p < kp+kel; p++ {
			e := iw[p]
			if pe[e] >= 0 && vlen[e] > 0 {
				for q := pe[e]; q < pe[e]+vlen[e]; q++ {
					j := iw[q]
					if j != k && nv[j] > 0 && elen[j] >= 0 {
						d, pr, nx := deg[j], last[j], nxt[j]
						if nx >= 0 { last[nx] = pr }
						if pr >= 0 { nxt[pr] = nx } else { head[d] = nx }
						nxt[j] = -1; last[j] = -1
						dk += nv[j]; nv[j] = -nv[j]; iw[pk2] = j; pk2++
					}
				}
			}
			pe[e] = amdFlip(k); w[e] = 0; vlen[e] = 0
		}
		for p := kp + kel; p < kp+kln; p++ {
			j := iw[p]
			if j != k && nv[j] > 0 && elen[j] >= 0 {
				d, pr, nx := deg[j], last[j], nxt[j]
				if nx >= 0 { last[nx] = pr }
				if pr >= 0 { nxt[pr] = nx } else { head[d] = nx }
				nxt[j] = -1; last[j] = -1
				dk += nv[j]; nv[j] = -nv[j]; iw[pk2] = j; pk2++
			}
		}
		if wflg < 2 || wflg+lemax >= 1000000000 {
			for i := 0; i < n; i++ { if w[i] != 0 { w[i] = 1 } }
			wflg = 2
		}
		mark := wflg
		for pk := pk1; pk < pk2; pk++ {
			i := iw[pk]; nvi := -nv[i]
			for p := pe[i]; p < pe[i]+elen[i]; p++ {
				e := iw[p]
				if w[e] != 0 {
					base := deg[e] + mark
					if w[e] >= mark { base = w[e] }
					w[e] = base - nvi
				}
			}
		}
		for pk := pk1; pk < pk2; pk++ {
			i := iw[pk]; pi, eli, lni := pe[i], elen[i], vlen[i]
			wpos, dAcc, hAcc := pi, 0, 0
			for p := pi; p < pi+eli; p++ {
				e := iw[p]; we := w[e]
				if we == 0 { continue }
				if we == mark { pe[e] = amdFlip(k); w[e] = 0; vlen[e] = 0 } else {
					de := deg[e]
					if we > mark { de = we - mark }
					iw[wpos] = e; wpos++; dAcc += de; hAcc += e
				}
			}
			kSlot := wpos
			for p := pi + eli; p < pi+lni; p++ {
				j := iw[p]
				if j == i || j == k || nv[j] <= 0 || elen[j] < 0 { continue }
				iw[wpos] = j; wpos++; dAcc += nv[j]; hAcc += j
			}
			if wpos > kSlot { iw[wpos] = iw[kSlot]; iw[kSlot] = k } else { iw[kSlot] = k }
			elen[i] = kSlot - pi + 1
			vlen[i] = wpos - pi + 1
			if dAcc < deg[i] { deg[i] = dAcc }
			h := (hAcc + k) % n
			hval[i] = h; nxt[i] = hhead[h]; hhead[h] = i
		}
		for pk := pk1; pk < pk2; pk++ {
			i := iw[pk]; h := hval[i]
			if hhead[h] < 0 { continue }
			i1 := hhead[h]; hhead[h] = -1
			for i1 >= 0 {
				cur := nxt[i1]
				if cur < 0 { break }
				stamp++
				if stamp >= 1000000000 {
					for z := 0; z < n; z++ { hmark[z] = 0 }
					stamp = 1
				}
				p1, ln1, el1 := pe[i1], vlen[i1], elen[i1]
				for p := p1; p < p1+ln1; p++ { hmark[iw[p]] = stamp }
				prev := i1
				for cur >= 0 {
					nx := nxt[cur]
					matched := vlen[cur] == ln1 && elen[cur] == el1
					if matched {
						for p := pe[cur]; p < pe[cur]+ln1; p++ {
							if hmark[iw[p]] != stamp { matched = false; break }
						}
					}
					if matched {
						nv[i1] += nv[cur]; pe[cur] = amdFlip(i1); nv[cur] = 0; vlen[cur] = 0; elen[cur] = -1
						nxt[prev] = nx
					} else { prev = cur }
					cur = nx
				}
				i1 = nxt[i1]
			}
		}
		wpos, rem := pk1, n-nel
		for pk := pk1; pk < pk2; pk++ {
			i := iw[pk]
			if nv[i] == 0 { continue }
			nvi := -nv[i]; nv[i] = nvi
			d0 := deg[i] + dk - nvi
			if d0 > rem-nvi { d0 = rem - nvi }
			if d0 < 0 { d0 = 0 }
			deg[i] = d0
			h := head[d0]; nxt[i] = h; last[i] = -1
			if h >= 0 { last[h] = i }
			head[d0] = i
			if d0 < mindeg { mindeg = d0 }
			iw[wpos] = i; wpos++
		}
		pfree = wpos; lenK := pfree - pk1
		nlemax := lemax; if dk > nlemax { nlemax = dk }
		wflg = mark + lemax + 1; lemax = nlemax
		if lenK == 0 { pe[k] = -1; vlen[k] = 0; w[k] = 0 } else { pe[k] = pk1; vlen[k] = lenK; w[k] = 1; deg[k] = dk }
	}
	perm := make([]int, n)
	cursor := make([]int, n)
	for i := 0; i < n; i++ {
		if nv[i] > 0 { pos := amdFlip(elen[i]); perm[pos] = i; cursor[i] = pos + 1 }
	}
	for i := 0; i < n; i++ {
		if nv[i] == 0 {
			r := i
			for nv[r] == 0 { r = amdFlip(pe[r]) }
			perm[cursor[r]] = i; cursor[r]++
		}
	}
	return perm
}

func permuteSym(a Csr, perm []int) Csr {
	n := a.nrows
	inv := make([]int, n)
	for i, p := range perm { inv[p] = i }
	np := make([]int, n+1)
	ni := make([]int, 0, len(a.indices))
	nd := make([]float64, 0, len(a.data))
	for r := 0; r < n; r++ {
		np[r] = len(ni)
		oldR := perm[r]
		for k := a.indptr[oldR]; k < a.indptr[oldR+1]; k++ {
			ni = append(ni, inv[a.indices[k]])
			nd = append(nd, a.data[k])
		}
	}
	np[n] = len(ni)
	return csrTranspose(csrTranspose(Csr{n, n, np, ni, nd}))
}

func ufFind(anc []int, x int) int {
	r := x
	for anc[r] != r { r = anc[r] }
	for anc[x] != r { p := anc[x]; anc[x] = r; x = p }
	return r
}

func runChol64() {
	t0 := time.Now()
	a := csrPoisson2d(64, 64)
	n := a.nrows
	perm := amdOrder(a)
	c := permuteSym(a, perm)
	par := make([]int, n)
	anc := make([]int, n)
	for i := 0; i < n; i++ { par[i] = -1; anc[i] = -1 }
	for k := 0; k < n; k++ {
		for p := c.indptr[k]; p < c.indptr[k+1]; p++ {
			i := c.indices[p]
			if i >= k { break }
			u := i
			for u >= 0 && u < k {
				nx := anc[u]; anc[u] = k
				if nx < 0 { par[u] = k; break }
				u = nx
			}
		}
	}
	head := make([]int, n); nxt := make([]int, n)
	for i := 0; i < n; i++ { head[i] = -1; nxt[i] = -1 }
	for i := n - 1; i >= 0; i-- { if par[i] >= 0 { nxt[i] = head[par[i]]; head[par[i]] = i } }
	post := make([]int, 0, n); stk := make([]int, 0, n)
	for r := 0; r < n; r++ {
		if par[r] >= 0 { continue }
		stk = append(stk, r)
		for len(stk) > 0 {
			u := stk[len(stk)-1]; ch := head[u]
			if ch >= 0 { head[u] = nxt[ch]; stk = append(stk, ch) } else { post = append(post, u); stk = stk[:len(stk)-1] }
		}
	}
	first := make([]int, n); maxf := make([]int, n); prev := make([]int, n); delta := make([]int, n)
	for i := 0; i < n; i++ { first[i] = -1; maxf[i] = -1; prev[i] = -1; anc[i] = i }
	for k, pk := range post {
		for r := pk; r >= 0 && first[r] < 0; r = par[r] { first[r] = k }
	}
	for _, j := range post {
		fj := first[j]
		for p := c.indptr[j]; p < c.indptr[j+1]; p++ {
			i := c.indices[p]
			if i <= j || fj <= maxf[i] { continue }
			maxf[i] = fj
			jp := prev[i]; prev[i] = j; delta[j]++
			if jp >= 0 { delta[ufFind(anc, jp)]-- }
		}
		if par[j] >= 0 { anc[j] = par[j] }
	}
	for i := 0; i < n; i++ {
		if par[i] >= 0 { delta[par[i]]-- }
		if prev[i] < 0 { delta[i]++ }
	}
	lp := make([]int, n+1); nnzL := 0
	for j := 0; j < n; j++ {
		lp[j] = nnzL; nnzL += delta[j]
		if par[j] >= 0 { delta[par[j]] += delta[j] }
	}
	lp[n] = nnzL
	li := make([]int, nnzL); lx := make([]float64, nnzL)
	cur := make([]int, n); copy(cur, lp)
	s := make([]int, n); mark := make([]int, n); x := make([]float64, n)
	for i := 0; i < n; i++ { mark[i] = -1 }
	for k := 0; k < n; k++ {
		top := n; mark[k] = k; d := 0.0
		for p := c.indptr[k]; p < c.indptr[k+1]; p++ {
			j := c.indices[p]
			if j > k { break }
			if j == k { d = c.data[p]; continue }
			x[j] = c.data[p]
			plen := 0
			for u := j; u >= 0 && mark[u] != k; u = par[u] { mark[u] = k; s[plen] = u; plen++ }
			for plen > 0 { plen--; top--; s[top] = s[plen] }
		}
		for idx := top; idx < n; idx++ {
			i := s[idx]; lki := x[i] / lx[lp[i]]; x[i] = 0.0
			for p := lp[i] + 1; p < cur[i]; p++ { x[li[p]] -= lx[p] * lki }
			d -= lki * lki
			pos := cur[i]; cur[i]++; li[pos] = k; lx[pos] = lki
		}
		pos := cur[k]; cur[k]++; li[pos] = k; lx[pos] = math.Sqrt(d)
	}
	y := make([]float64, n); sol := make([]float64, n)
	var h int32
	for r := 0; r < 20; r++ {
		salt := r * 17
		for i := 0; i < n; i++ { pi := perm[i]; y[i] = 1.0 + 0.01*float64((37*pi+salt)%193) }
		for j := 0; j < n; j++ {
			yj := y[j] / lx[lp[j]]; y[j] = yj
			if yj != 0.0 { for p := lp[j] + 1; p < lp[j+1]; p++ { y[li[p]] -= lx[p] * yj } }
		}
		for j := n - 1; j >= 0; j-- {
			acc := y[j]
			for p := lp[j] + 1; p < lp[j+1]; p++ { acc -= lx[p] * y[li[p]] }
			y[j] = acc / lx[lp[j]]
		}
		for i := 0; i < n; i++ { sol[perm[i]] = y[i] }
		for _, v := range sol { h = fold6(h, v) }
	}
	fmt.Printf("CHECK %d %.6f\n", h, float64(time.Since(t0).Nanoseconds())/1e6)
}

func vdot(a, b []float64) float64 {
	var s0, s1, s2, s3, s4, s5, s6, s7 float64
	n := len(a)
	i := 0
	for ; i+8 <= n; i += 8 {
		s0 += a[i] * b[i]
		s1 += a[i+1] * b[i+1]
		s2 += a[i+2] * b[i+2]
		s3 += a[i+3] * b[i+3]
		s4 += a[i+4] * b[i+4]
		s5 += a[i+5] * b[i+5]
		s6 += a[i+6] * b[i+6]
		s7 += a[i+7] * b[i+7]
	}
	tail := 0.0
	for ; i < n; i++ { tail += a[i] * b[i] }
	return ((s0 + s1) + (s2 + s3)) + ((s4 + s5) + (s6 + s7)) + tail
}

func vaxpy(alpha float64, x, y []float64) {
	for i, xi := range x { y[i] += alpha * xi }
}

func vnorm(a []float64) float64 { return math.Sqrt(vdot(a, a)) }

func mgsDgks(q [][]float64, w []float64, cnt int) {
	if cnt <= 0 { return }
	nrm0 := vnorm(w); thr := 1.0e-16 * nrm0
	for i := 0; i < cnt; i++ {
		h := vdot(q[i], w)
		if math.Abs(h) > thr { vaxpy(-h, q[i], w) }
	}
	nrm1 := vnorm(w)
	if nrm1 < 0.7071067811865476*nrm0 {
		thr2 := 1.0e-16 * nrm1
		for i := 0; i < cnt; i++ {
			h := vdot(q[i], w)
			if math.Abs(h) > thr2 { vaxpy(-h, q[i], w) }
		}
	}
}

func randUnitOrtho(q [][]float64, cnt int, out []float64, seed *uint32) {
	n := len(out)
	for tries := uint32(0); tries < 8; tries++ {
		*seed = lcgStep(*seed + (8 - tries))
		s := *seed
		for i := 0; i < n; i++ { s = lcgStep(s); out[i] = float64(s>>8)*1.1920928955078125e-7 - 1.0 }
		for pass := 0; pass < 2; pass++ {
			for i := 0; i < cnt; i++ { vaxpy(-vdot(q[i], out), q[i], out) }
		}
		nrm := vnorm(out)
		if nrm > 1.0e-7 { for i := 0; i < n; i++ { out[i] /= nrm }; return }
	}
	for eb := 0; eb < n; eb++ {
		for i := range out { out[i] = 0.0 }
		out[eb] = 1.0
		for pass := 0; pass < 2; pass++ {
			for i := 0; i < cnt; i++ { vaxpy(-vdot(q[i], out), q[i], out) }
		}
		nrm := vnorm(out)
		if nrm > 1.0e-7 { for i := 0; i < n; i++ { out[i] /= nrm }; return }
	}
}

func smallSymEig(tmat []float64, m int, vals, ycols []float64) {
	a := make([]float64, m*m); copy(a, tmat)
	d := make([]float64, m); e := make([]float64, m); v := make([]float64, m); p := make([]float64, m)
	for i := range ycols { ycols[i] = 0.0 }
	for j := 0; j < m; j++ { ycols[j*m+j] = 1.0 }
	for k := 0; k < m-2; k++ {
		ss := 0.0
		for i := k + 1; i < m; i++ { ss += a[k*m+i] * a[k*m+i] }
		nrm := math.Sqrt(ss)
		if nrm == 0.0 { e[k] = 0.0; continue }
		x0 := a[k*m+k+1]
		alpha := -nrm; if x0 < 0.0 { alpha = nrm }
		for i := 0; i <= k; i++ { v[i] = 0.0 }
		for i := k + 1; i < m; i++ { v[i] = a[k*m+i] }
		v[k+1] = x0 - alpha
		vss := vdot(v[k+1:], v[k+1:])
		if vss == 0.0 { e[k] = alpha; continue }
		beta := 2.0 / vss
		for i := k + 1; i < m; i++ { p[i] = beta * vdot(a[i*m+k+1:i*m+m], v[k+1:]) }
		kappa := 0.5 * beta * vdot(v[k+1:], p[k+1:])
		for i := k + 1; i < m; i++ { p[i] -= kappa * v[i] }
		for i := k + 1; i < m; i++ {
			vi, pi := v[i], p[i]
			for j := k + 1; j < m; j++ { a[i*m+j] -= vi*p[j] + pi*v[j] }
		}
		e[k] = alpha
		for i := 0; i < m; i++ {
			sc := 0.0
			for j := k + 1; j < m; j++ { sc += ycols[j*m+i] * v[j] }
			sc *= beta
			for j := k + 1; j < m; j++ { ycols[j*m+i] -= sc * v[j] }
		}
	}
	for i := 0; i < m; i++ { d[i] = a[i*m+i] }
	if m >= 2 { e[m-2] = a[(m-2)*m+(m-1)] }
	for l := 0; l < m; l++ {
		for iter := 0; iter < 80; iter++ {
			sp := l
			for sp < m-1 {
				dd := math.Abs(d[sp]) + math.Abs(d[sp+1])
				if math.Abs(e[sp]) <= 2.220446049250313e-16*dd { break }
				sp++
			}
			if sp == l { break }
			g := (d[l+1] - d[l]) / (2.0 * e[l])
			r := math.Hypot(g, 1.0)
			g = d[sp] - d[l] + e[l]/(g+math.Copysign(r, g))
			s, c, pv := 1.0, 1.0, 0.0
			broke := false
			for i := sp - 1; i >= l; i-- {
				f, b := s*e[i], c*e[i]
				r = math.Hypot(f, g); e[i+1] = r
				if r == 0.0 { d[i+1] -= pv; e[sp] = 0.0; broke = true; break }
				s = f / r; c = g / r; g = d[i+1] - pv
				r = (d[i]-g)*s + 2.0*c*b; pv = s * r; d[i+1] = g + pv; g = c*r - b
				for row := 0; row < m; row++ {
					a0, a1 := ycols[i*m+row], ycols[(i+1)*m+row]
					ycols[(i+1)*m+row] = s*a0 + c*a1; ycols[i*m+row] = c*a0 - s*a1
				}
			}
			if broke { continue }
			d[l] -= pv; e[l] = g; e[sp] = 0.0
		}
	}
	copy(vals, d)
}

func runEig10k() {
	t0 := time.Now()
	a := csrPoisson2d(100, 100)
	n, k, m, tol := a.nrows, 6, 34, 1.0e-11
	seed := uint32(42)
	q := make([][]float64, m); qn := make([][]float64, m)
	for i := 0; i < m; i++ { q[i] = make([]float64, n); qn[i] = make([]float64, n) }
	qm := make([]float64, n); w := make([]float64, n)
	tmat := make([]float64, m*m); vals := make([]float64, m); ycols := make([]float64, m*m)
	randUnitOrtho(q, 0, q[0], &seed); seed = lcgStep(seed)
	start := 0
	for cyc := 0; cyc < 500; cyc++ {
		beta := 0.0
		for j := start; j < m; j++ {
			spmv(a, q[j], w)
			wn0 := vnorm(w); alpha := vdot(q[j], w)
			vaxpy(-alpha, q[j], w)
			for i := 0; i < j; i++ { if c := tmat[j*m+i]; c != 0.0 { vaxpy(-c, q[i], w) } }
			mgsDgks(q, w, j+1)
			b0 := vnorm(w); tmat[j*m+j] = alpha
			defl := b0 == 0.0 || b0 <= 1.0e-14*wn0
			if defl { beta = 0.0 } else { beta = b0 }
			dst := qm; if j < m-1 { dst = q[j+1] }
			if defl { randUnitOrtho(q, j+1, dst, &seed) } else {
				inv := 1.0 / beta; for i := 0; i < n; i++ { dst[i] = w[i] * inv }
			}
			if j < m-1 { tmat[j*m+j+1] = beta; tmat[(j+1)*m+j] = beta }
			seed = lcgStep(seed)
		}
		smallSymEig(tmat, m, vals, ycols)
		for i := 0; i < m-1; i++ {
			best := i
			for j := i + 1; j < m; j++ { if vals[j] > vals[best] { best = j } }
			if best != i {
				vals[i], vals[best] = vals[best], vals[i]
				for r := 0; r < m; r++ { ycols[i*m+r], ycols[best*m+r] = ycols[best*m+r], ycols[i*m+r] }
			}
		}
		scale := 0.0
		for _, v := range vals { if math.Abs(v) > scale { scale = math.Abs(v) } }
		nconv := 0
		for i := 0; i < k; i++ {
			rv := math.Abs(beta * ycols[i*m+(m-1)])
			sc := math.Abs(vals[i]); if 1.0e-12*scale > sc { sc = 1.0e-12 * scale }
			if rv <= tol*sc { nconv++ }
		}
		if nconv >= k {
			var h int32
			for i := 0; i < k; i++ { h = fold6(h, vals[i]) }
			fmt.Printf("CHECK %d %.6f\n", h, float64(time.Since(t0).Nanoseconds())/1e6)
			return
		}
		p0 := k + 2; if nconv > 2 { p0 = k + nconv }
		p := (m + k) / 2; if p0 < p { p = p0 }
		if p > m-2 { p = m - 2 }
		if p < k { p = k }
		for i := range tmat { tmat[i] = 0.0 }
		reorth := (cyc & 3) == 3
		for i := 0; i < p; i++ {
			for t := range qn[i] { qn[i][t] = 0.0 }
			for j := 0; j < m; j++ { if yj := ycols[i*m+j]; yj != 0.0 { vaxpy(yj, q[j], qn[i]) } }
			nr := vnorm(qn[i])
			if reorth || math.Abs(nr-1.0) > 1.0e-12 { mgsDgks(qn, qn[i], i); nr = vnorm(qn[i]) }
			if math.Abs(nr-1.0) > 1.0e-13 { for t := 0; t < n; t++ { qn[i][t] /= nr } }
			si := beta * ycols[i*m+(m-1)]
			tmat[i*m+i] = vals[i]; tmat[i*m+p] = si; tmat[p*m+i] = si
		}
		copy(qn[p], qm); mgsDgks(qn, qn[p], p); nr := vnorm(qn[p])
		if nr > 1.0e-12 { for t := 0; t < n; t++ { qn[p][t] /= nr } } else { randUnitOrtho(qn, p, qn[p], &seed) }
		q, qn = qn, q; start = p; seed = lcgStep(seed)
	}
}

func smallSvd(bcols []float64, m int, s, pcols, qcols []float64) {
	w := make([]float64, m*m); copy(w, bcols)
	for i := range qcols { qcols[i] = 0.0 }
	for i := 0; i < m; i++ { qcols[i*m+i] = 1.0 }
	for sw := 0; sw < 60; sw++ {
		rot := false
		for p := 0; p < m-1; p++ {
			wp := w[p*m : (p+1)*m]; app := vdot(wp, wp)
			for q := p + 1; q < m; q++ {
				wq := w[q*m : (q+1)*m]; aqq := vdot(wq, wq); apq := vdot(wp, wq)
				if apq == 0.0 || math.Abs(apq) <= 1.0e-15*math.Sqrt(app)*math.Sqrt(aqq) { continue }
				rot = true
				tau := (aqq - app) / (2.0 * apq); r := math.Hypot(1.0, tau)
				var tv float64
				if tau >= 0.0 { tv = 1.0 / (tau + r) } else { tv = -1.0 / (r - tau) }
				c := 1.0 / math.Hypot(1.0, tv); sn := c * tv
				vp := qcols[p*m : (p+1)*m]; vq := qcols[q*m : (q+1)*m]
				for i := 0; i < m; i++ {
					a0, a1 := wp[i], wq[i]; wp[i] = c*a0 - sn*a1; wq[i] = sn*a0 + c*a1
					v0, v1 := vp[i], vq[i]; vp[i] = c*v0 - sn*v1; vq[i] = sn*v0 + c*v1
				}
				app = vdot(wp, wp)
			}
		}
		if !rot { break }
	}
	for j := 0; j < m; j++ { s[j] = vnorm(w[j*m : (j+1)*m]) }
	for i := 0; i < m-1; i++ {
		best := i
		for j := i + 1; j < m; j++ { if s[j] > s[best] { best = j } }
		if best != i {
			s[i], s[best] = s[best], s[i]
			for r := 0; r < m; r++ {
				w[i*m+r], w[best*m+r] = w[best*m+r], w[i*m+r]
				qcols[i*m+r], qcols[best*m+r] = qcols[best*m+r], qcols[i*m+r]
			}
		}
	}
	stol := 1.0e-15 * s[0]
	for j := 0; j < m; j++ {
		if s[j] > stol {
			inv := 1.0 / s[j]; for i := 0; i < m; i++ { pcols[j*m+i] = w[j*m+i] * inv }
		} else {
			for i := 0; i < m; i++ { pcols[j*m+i] = 0.0 }; pcols[j*m+j] = 1.0
		}
	}
}

func runSvds2k() {
	t0 := time.Now()
	m, n, k, ncv, tol := 2000, 1000, 6, 34, 1.0e-11
	a := csrFromRectLcg(m, n, 40000, 12345)
	atr := csrTranspose(a)
	seed := uint32(42)
	u := make([][]float64, ncv); v := make([][]float64, ncv)
	un := make([][]float64, ncv); vn := make([][]float64, ncv)
	for i := 0; i < ncv; i++ {
		u[i] = make([]float64, m); un[i] = make([]float64, m)
		v[i] = make([]float64, n); vn[i] = make([]float64, n)
	}
	fvec := make([]float64, n); av := make([]float64, m); atu := make([]float64, n)
	bcols := make([]float64, ncv*ncv); s := make([]float64, ncv)
	pcols := make([]float64, ncv*ncv); qcols := make([]float64, ncv*ncv)
	randUnitOrtho(v, 0, v[0], &seed); seed = lcgStep(seed)
	start := 0
	for cyc := 0; cyc < 500; cyc++ {
		beta := 0.0
		for j := start; j < ncv; j++ {
			spmv(a, v[j], av); an0 := vnorm(av)
			for i := 0; i < j; i++ { if c := bcols[j*ncv+i]; c != 0.0 { vaxpy(-c, u[i], av) } }
			mgsDgks(u, av, j); a0 := vnorm(av)
			du := a0 == 0.0 || a0 <= 1.0e-14*an0
			alpha := a0; if du { alpha = 0.0 }
			if du { randUnitOrtho(u, j, u[j], &seed) } else {
				inv := 1.0 / alpha; for i := 0; i < m; i++ { u[j][i] = av[i] * inv }
			}
			bcols[j*ncv+j] = alpha
			spmv(atr, u[j], atu); bn0 := vnorm(atu)
			vaxpy(-alpha, v[j], atu); mgsDgks(v, atu, j+1); b0 := vnorm(atu)
			dv := b0 == 0.0 || b0 <= 1.0e-14*bn0
			if dv { beta = 0.0 } else { beta = b0 }
			seed = lcgStep(seed)
			vdst := fvec; if j < ncv-1 { vdst = v[j+1] }
			if dv { randUnitOrtho(v, j+1, vdst, &seed) } else {
				inv := 1.0 / beta; for i := 0; i < n; i++ { vdst[i] = atu[i] * inv }
			}
			if j < ncv-1 { bcols[(j+1)*ncv+j] = beta }
			seed = lcgStep(seed)
		}
		smallSvd(bcols, ncv, s, pcols, qcols)
		nconv := 0
		for i := 0; i < k; i++ {
			rv := math.Abs(beta * pcols[i*ncv+(ncv-1)])
			sc := s[i]; if 1.0e-12*s[0] > sc { sc = 1.0e-12 * s[0] }
			if rv <= tol*sc { nconv++ }
		}
		if nconv >= k {
			var h int32
			for i := 0; i < k; i++ { h = fold6(h, s[i]) }
			fmt.Printf("CHECK %d %.6f\n", h, float64(time.Since(t0).Nanoseconds())/1e6)
			return
		}
		minStep := (ncv - k) / 3; if minStep < 2 { minStep = 2 }
		pCap := ncv - minStep; if pCap < k { pCap = k }
		p0 := (ncv + k) / 2; p1 := k + nconv + 2
		p := p0; if p1 > p { p = p1 }
		if p > pCap { p = pCap }
		if p < k { p = k }
		for i := range bcols { bcols[i] = 0.0 }
		reorth := (cyc & 3) == 3
		for i := 0; i < p; i++ {
			for t := range un[i] { un[i][t] = 0.0 }
			for t := range vn[i] { vn[i][t] = 0.0 }
			for j := 0; j < ncv; j++ {
				if pj := pcols[i*ncv+j]; pj != 0.0 { vaxpy(pj, u[j], un[i]) }
				if qj := qcols[i*ncv+j]; qj != 0.0 { vaxpy(qj, v[j], vn[i]) }
			}
			unrm := vnorm(un[i])
			if reorth || math.Abs(unrm-1.0) > 1.0e-12 { mgsDgks(un, un[i], i); unrm = vnorm(un[i]) }
			if math.Abs(unrm-1.0) > 1.0e-13 { for t := 0; t < m; t++ { un[i][t] /= unrm } }
			vnrm := vnorm(vn[i])
			if reorth || math.Abs(vnrm-1.0) > 1.0e-12 { mgsDgks(vn, vn[i], i); vnrm = vnorm(vn[i]) }
			if math.Abs(vnrm-1.0) > 1.0e-13 { for t := 0; t < n; t++ { vn[i][t] /= vnrm } }
			bcols[i*ncv+i] = s[i]; bcols[p*ncv+i] = beta * pcols[i*ncv+(ncv-1)]
		}
		copy(vn[p], fvec); mgsDgks(vn, vn[p], p); vnrm := vnorm(vn[p])
		if vnrm > 1.0e-12 { for t := 0; t < n; t++ { vn[p][t] /= vnrm } } else { randUnitOrtho(vn, p, vn[p], &seed) }
		u, un = un, u; v, vn = vn, v; start = p; seed = lcgStep(seed)
	}
}

func main() {
	if len(os.Args) != 2 { os.Exit(2) }
	switch os.Args[1] {
	case "chol64": runChol64()
	case "eig10k": runEig10k()
	case "svds2k": runSvds2k()
	default: os.Exit(2)
	}
}
