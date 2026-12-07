// Go benchmark baseline for exact network flows & matching.
// Uses the same contiguous CSR/array core algorithms as exp.netflow_* (verifying Dinic min-cut,
// Min-Cost complementary slackness, JV duals, and HK Konig cover; omitting input validation and
// Blossom Tutte-Berge certification).
package main

import (
	"fmt"
	"os"
	"time"
)

type lcg struct{ s int32 }

func (r *lcg) next() int32 {
	r.s = int32((uint64(uint32(r.s))*1664525 + 1013904223) & 0x7fffffff)
	return r.s
}

func (r *lcg) rng(lo, hi int32) int32 {
	return lo + ((r.next() >> 15) % (hi - lo + 1))
}

func solveDinic(n int, u, v []int32, cap []int64, src, sink int) int64 {
	m := len(u)
	arcs := 2 * m
	deg := make([]int32, n)
	for i := 0; i < m; i++ {
		deg[u[i]]++
		deg[v[i]]++
	}
	head := make([]int32, n+1)
	cur := make([]int32, n)
	var off int32
	for i := 0; i < n; i++ {
		head[i] = off
		cur[i] = off
		off += deg[i]
	}
	head[n] = off
	to := make([]int32, arcs)
	rev := make([]int32, arcs)
	fwd := make([]int32, m)
	rem := make([]int64, arcs)
	for i := 0; i < m; i++ {
		a, b := u[i], v[i]
		pa := cur[a]
		cur[a]++
		pb := cur[b]
		cur[b]++
		to[pa] = b
		to[pb] = a
		rev[pa] = pb
		rev[pb] = pa
		fwd[i] = pa
		rem[pa] = cap[i]
	}
	level := make([]int32, n)
	q := make([]int32, n)
	stkV := make([]int32, n)
	stkA := make([]int32, n)
	var flow int64
	for {
		for i := range level {
			level[i] = -1
		}
		level[src] = 0
		q[0] = int32(src)
		qh, qt := 0, 1
		for qh < qt {
			x := q[qh]
			qh++
			nl := level[x] + 1
			for a, end := head[x], head[x+1]; a < end; a++ {
				if rem[a] > 0 {
					w := to[a]
					if level[w] < 0 {
						level[w] = nl
						q[qt] = w
						qt++
					}
				}
			}
		}
		if level[sink] < 0 {
			break
		}
		copy(cur, head[:n])
		stkV[0] = int32(src)
		depth := 0
		for {
			x := stkV[depth]
			if int(x) == sink {
				pushed := int64(1) << 60
				for k := 0; k < depth; k++ {
					if c := rem[stkA[k]]; c < pushed {
						pushed = c
					}
				}
				ret := -1
				for k := 0; k < depth; k++ {
					a := stkA[k]
					rem[a] -= pushed
					rem[rev[a]] += pushed
					if ret < 0 && rem[a] == 0 {
						ret = k
					}
				}
				flow += pushed
				depth = ret
				cur[stkV[ret]]++
				continue
			}
			end := head[x+1]
			nl := level[x] + 1
			a := cur[x]
			for a < end && !(rem[a] > 0 && level[to[a]] == nl) {
				a++
			}
			if a < end {
				cur[x] = a
				stkA[depth] = a
				depth++
				stkV[depth] = to[a]
			} else {
				cur[x] = end
				level[x] = -1
				if depth == 0 {
					break
				}
				depth--
				cur[stkV[depth]]++
			}
		}
	}
	net := make([]int64, n)
	var cutCap int64
	for i := 0; i < m; i++ {
		f := rem[rev[fwd[i]]]
		net[u[i]] -= f
		net[v[i]] += f
		if level[u[i]] >= 0 && level[v[i]] < 0 {
			cutCap += cap[i]
		}
	}
	if cutCap != flow || net[src] != -flow || net[sink] != flow {
		panic("dinic cert failed")
	}
	return flow
}

func heapLt(da int64, a int32, db int64, b int32) bool {
	return da < db || (da == db && a < b)
}

func solveMincost(n int, u, v []int32, cap, ec []int64, src, sink int) int64 {
	const INF int64 = 288230376151711744
	m := len(u)
	arcs := 2 * m
	deg := make([]int32, n)
	hasNeg := false
	for i := 0; i < m; i++ {
		deg[u[i]]++
		deg[v[i]]++
		if cap[i] > 0 && ec[i] < 0 {
			hasNeg = true
		}
	}
	head := make([]int32, n+1)
	cur := make([]int32, n)
	var off int32
	for i := 0; i < n; i++ {
		head[i] = off
		cur[i] = off
		off += deg[i]
	}
	head[n] = off
	to := make([]int32, arcs)
	rev := make([]int32, arcs)
	fwd := make([]int32, m)
	rem := make([]int64, arcs)
	ac := make([]int64, arcs)
	for i := 0; i < m; i++ {
		a, b := u[i], v[i]
		pa := cur[a]
		cur[a]++
		pb := cur[b]
		cur[b]++
		to[pa] = b
		to[pb] = a
		rev[pa] = pb
		rev[pb] = pa
		fwd[i] = pa
		rem[pa] = cap[i]
		ac[pa] = ec[i]
		ac[pb] = -ec[i]
	}
	pi := make([]int64, n)
	dist := make([]int64, n)
	prevArc := make([]int32, n)
	hv := make([]int32, n)
	hd := make([]int64, n)
	hp := make([]int32, n)
	spfaLen := make([]int32, n)

	if hasNeg {
		qh, qcnt := 0, n
		for i := 0; i < n; i++ {
			hv[i] = int32(i)
			hp[i] = 1
		}
		for qcnt > 0 {
			x := hv[qh]
			qh++
			if qh == n {
				qh = 0
			}
			qcnt--
			hp[x] = 0
			px := pi[x]
			lx := spfaLen[x]
			for a, end := head[x], head[x+1]; a < end; a++ {
				if rem[a] > 0 {
					w := to[a]
					cand := px + ac[a]
					if cand < pi[w] {
						pi[w] = cand
						spfaLen[w] = lx + 1
						if int(spfaLen[w]) >= n {
							panic("neg cycle")
						}
						if hp[w] == 0 {
							slot := qh + qcnt
							if slot >= n {
								slot -= n
							}
							hv[slot] = w
							qcnt++
							hp[w] = 1
						}
					}
				}
			}
		}
	}

	var flow int64
	for {
		for i := 0; i < n; i++ {
			dist[i] = INF
			prevArc[i] = -1
			hp[i] = -1
		}
		dist[src] = 0
		hv[0] = int32(src)
		hd[0] = 0
		hp[src] = 0
		hsz := 1
		for hsz > 0 {
			x := hv[0]
			if int(x) == sink {
				break
			}
			key := hd[0] + pi[x]
			hsz--
			hp[x] = -2
			if hsz > 0 {
				lv, ld := hv[hsz], hd[hsz]
				k := 0
				for {
					l := (k << 1) + 1
					if l >= hsz {
						break
					}
					r := l + 1
					ci := l
					if r < hsz && heapLt(hd[r], hv[r], hd[l], hv[l]) {
						ci = r
					}
					if heapLt(hd[ci], hv[ci], ld, lv) {
						hv[k], hd[k], hp[hv[ci]] = hv[ci], hd[ci], int32(k)
						k = ci
					} else {
						break
					}
				}
				hv[k], hd[k], hp[lv] = lv, ld, int32(k)
			}
			for a, end := head[x], head[x+1]; a < end; a++ {
				if rem[a] > 0 {
					w := to[a]
					pos := hp[w]
					if pos >= -1 {
						cand := key + ac[a] - pi[w]
						if cand < dist[w] {
							dist[w] = cand
							prevArc[w] = a
							var k int
							if pos < 0 {
								k = hsz
								hsz++
							} else {
								k = int(pos)
							}
							for k > 0 {
								par := (k - 1) >> 1
								if heapLt(cand, w, hd[par], hv[par]) {
									hv[k], hd[k], hp[hv[par]] = hv[par], hd[par], int32(k)
									k = par
								} else {
									break
								}
							}
							hv[k], hd[k], hp[w] = w, cand, int32(k)
						}
					}
				}
			}
		}
		if dist[sink] >= INF {
			break
		}
		dt := dist[sink]
		for i := 0; i < n; i++ {
			if dist[i] < dt {
				pi[i] += dist[i] - dt
			}
		}
		delta := INF
		for x := sink; x != src; {
			a := prevArc[x]
			if rem[a] < delta {
				delta = rem[a]
			}
			x = int(to[rev[a]])
		}
		for x := sink; x != src; {
			a := prevArc[x]
			rem[a] -= delta
			rem[rev[a]] += delta
			x = int(to[rev[a]])
		}
		flow += delta
	}

	var totCost int64
	net := make([]int64, n)
	for i := 0; i < m; i++ {
		f := rem[rev[fwd[i]]]
		totCost += f * ec[i]
		net[u[i]] -= f
		net[v[i]] += f
		rc := ec[i] + pi[u[i]] - pi[v[i]]
		if (f < cap[i] && rc < 0) || (f > 0 && rc > 0) {
			panic("mc cert fail")
		}
	}
	if net[src] != -flow || net[sink] != flow {
		panic("mc conservation fail")
	}
	return flow*1000000000 + totCost
}

func solveJV(n int, costs []int64) int64 {
	const INF int64 = 288230376151711744
	u := make([]int64, n)
	v := make([]int64, n)
	spc := make([]int64, n)
	c4r := make([]int32, n)
	r4c := make([]int32, n)
	rem := make([]int32, n)
	path := make([]int32, n)
	vr := make([]int32, n)
	vc := make([]int32, n)
	for i := 0; i < n; i++ {
		c4r[i] = -1
		r4c[i] = -1
	}
	for curRow := 0; curRow < n; curRow++ {
		for j := 0; j < n; j++ {
			spc[j] = INF
			rem[j] = int32(n - 1 - j)
		}
		i := curRow
		nrem, nvr, nvc, sink := n, 0, 0, -1
		var minVal int64
		for sink < 0 {
			vr[nvr] = int32(i)
			nvr++
			ui := u[i]
			row := costs[i*n : (i+1)*n]
			bidx := -1
			lowest := INF
			for idx := 0; idx < nrem; idx++ {
				j := rem[idx]
				r := minVal + row[j] - ui - v[j]
				if r < spc[j] {
					spc[j] = r
					path[j] = int32(i)
				}
				cur := spc[j]
				if bidx < 0 || cur < lowest || (cur == lowest && r4c[j] < 0 && r4c[rem[bidx]] >= 0) {
					bidx = idx
					lowest = cur
				}
			}
			minVal = lowest
			j := int(rem[bidx])
			nrem--
			rem[bidx] = rem[nrem]
			vc[nvc] = int32(j)
			nvc++
			if r4c[j] < 0 {
				sink = j
			} else {
				i = int(r4c[j])
			}
		}
		u[curRow] += minVal
		for k := 1; k < nvr; k++ {
			r := vr[k]
			u[r] += minVal - spc[c4r[r]]
		}
		for k := 0; k < nvc; k++ {
			j := vc[k]
			v[j] -= minVal - spc[j]
		}
		j := sink
		for {
			r := int(path[j])
			prevJ := int(c4r[r])
			r4c[j] = int32(r)
			c4r[r] = int32(j)
			if r == curRow {
				break
			}
			j = prevJ
		}
	}
	var tot, dsum int64
	for i := 0; i < n; i++ {
		tot += costs[i*n+int(c4r[i])]
		dsum += u[i] + v[i]
		ui := u[i]
		row := costs[i*n : (i+1)*n]
		for j := 0; j < n; j++ {
			if ui+v[j] > row[j] {
				panic("jv dual fail")
			}
		}
	}
	if tot != dsum {
		panic("jv cert fail")
	}
	return tot
}

func solveHK(nl, nr int, u, v []int32) int64 {
	m := len(u)
	deg := make([]int32, nl)
	for i := 0; i < m; i++ {
		deg[u[i]]++
	}
	head := make([]int32, nl+1)
	cur := make([]int32, nl)
	var off int32
	for i := 0; i < nl; i++ {
		head[i] = off
		cur[i] = off
		off += deg[i]
	}
	head[nl] = off
	to := make([]int32, m)
	for i := 0; i < m; i++ {
		to[cur[u[i]]] = v[i]
		cur[u[i]]++
	}
	lm := make([]int32, nl)
	rm := make([]int32, nr)
	for i := range lm {
		lm[i] = -1
	}
	for i := range rm {
		rm[i] = -1
	}
	for i := 0; i < m; i++ {
		if lm[u[i]] < 0 && rm[v[i]] < 0 {
			lm[u[i]] = v[i]
			rm[v[i]] = u[i]
		}
	}
	dist := make([]int32, nl)
	q := make([]int32, nl)
	stkU := make([]int32, nl)
	stkV := make([]int32, nl)
	for {
		qh, qt := 0, 0
		fd := int32(-1)
		for i := 0; i < nl; i++ {
			if lm[i] < 0 {
				dist[i] = 0
				q[qt] = int32(i)
				qt++
			} else {
				dist[i] = -1
			}
		}
		for qh < qt {
			x := q[qh]
			qh++
			dx := dist[x]
			if fd >= 0 && dx >= fd {
				continue
			}
			nd := dx + 1
			for a, end := head[x], head[x+1]; a < end; a++ {
				w := to[a]
				mw := rm[w]
				if mw < 0 {
					if fd < 0 {
						fd = nd
					}
				} else if dist[mw] < 0 {
					dist[mw] = nd
					q[qt] = mw
					qt++
				}
			}
		}
		if fd < 0 {
			break
		}
		copy(cur, head[:nl])
		for root := 0; root < nl; root++ {
			if lm[root] >= 0 {
				continue
			}
			stkU[0] = int32(root)
			depth := 0
			for {
				x := stkU[depth]
				dx := dist[x]
				a, end := cur[x], head[x+1]
				if a == end {
					dist[x] = -1
					if depth == 0 {
						break
					}
					depth--
					continue
				}
				cur[x] = a + 1
				w := to[a]
				mw := rm[w]
				if mw < 0 && dx+1 == fd {
					stkV[depth] = w
					for k := 0; k <= depth; k++ {
						lm[stkU[k]] = stkV[k]
						rm[stkV[k]] = stkU[k]
					}
					break
				} else if mw >= 0 && dist[mw] == dx+1 {
					stkV[depth] = w
					depth++
					stkU[depth] = mw
				}
			}
		}
	}
	var sz, vc int64
	for i := 0; i < nl; i++ {
		if lm[i] >= 0 {
			sz++
		}
		if dist[i] < 0 {
			vc++
		}
	}
	for j := 0; j < nr; j++ {
		if rm[j] >= 0 && dist[rm[j]] >= 0 {
			vc++
		}
	}
	for i := 0; i < m; i++ {
		if !(dist[u[i]] < 0 || (rm[v[i]] >= 0 && dist[rm[v[i]]] >= 0)) {
			panic("hk cover fail")
		}
	}
	if sz != vc {
		panic("hk konig fail")
	}
	return sz
}

func solveBlossom(n int, u, v []int32) int64 {
	m := len(u)
	deg := make([]int32, n)
	for i := 0; i < m; i++ {
		deg[u[i]]++
		deg[v[i]]++
	}
	head := make([]int32, n+1)
	cur := make([]int32, n)
	var off int32
	for i := 0; i < n; i++ {
		head[i] = off
		cur[i] = off
		off += deg[i]
	}
	head[n] = off
	to := make([]int32, 2*m)
	for i := 0; i < m; i++ {
		to[cur[u[i]]] = v[i]
		cur[u[i]]++
		to[cur[v[i]]] = u[i]
		cur[v[i]]++
	}
	mate := make([]int32, n)
	p := make([]int32, n)
	base := make([]int32, n)
	state := make([]int32, n)
	for i := 0; i < n; i++ {
		mate[i] = -1
		p[i] = -1
		base[i] = int32(i)
		state[i] = -1
	}
	for i := 0; i < m; i++ {
		if mate[u[i]] < 0 && mate[v[i]] < 0 {
			mate[u[i]] = v[i]
			mate[v[i]] = u[i]
		}
	}
	q := make([]int32, n)
	touched := make([]int32, n)
	lcaMark := make([]int32, n)
	blosMark := make([]int32, n)
	nt := 0
	var lcaSt, blosSt int32
	for root := 0; root < n; root++ {
		if mate[root] >= 0 {
			continue
		}
		for i := 0; i < nt; i++ {
			x := touched[i]
			p[x] = -1
			base[x] = x
			state[x] = -1
		}
		nt = 0
		state[root] = 0
		q[0] = int32(root)
		touched[nt] = int32(root)
		nt++
		qh, qt := 0, 1
		found := false
		for qh < qt && !found {
			x := q[qh]
			qh++
			for a, end := head[x], head[x+1]; a < end; a++ {
				w := to[a]
				if base[x] == base[w] || mate[x] == w {
					continue
				}
				if state[w] == 0 {
					lcaSt++
					ca := x
					for {
						ca = base[ca]
						lcaMark[ca] = lcaSt
						if mate[ca] < 0 {
							break
						}
						ca = p[mate[ca]]
					}
					cb := w
					for {
						cb = base[cb]
						if lcaMark[cb] == lcaSt {
							break
						}
						cb = p[mate[cb]]
					}
					b := cb
					blosSt++
					cv, ch := x, w
					for base[cv] != b {
						blosMark[base[cv]] = blosSt
						blosMark[base[mate[cv]]] = blosSt
						p[cv] = ch
						ch = mate[cv]
						cv = p[mate[cv]]
					}
					cv, ch = w, x
					for base[cv] != b {
						blosMark[base[cv]] = blosSt
						blosMark[base[mate[cv]]] = blosSt
						p[cv] = ch
						ch = mate[cv]
						cv = p[mate[cv]]
					}
					for i := 0; i < nt; i++ {
						t := touched[i]
						if blosMark[base[t]] == blosSt {
							base[t] = b
							if state[t] != 0 {
								state[t] = 0
								q[qt] = t
								qt++
							}
						}
					}
				} else if state[w] < 0 {
					p[w] = x
					if mate[w] < 0 {
						touched[nt] = w
						nt++
						v0 := w
						for v0 >= 0 {
							pv := p[v0]
							ppv := mate[pv]
							mate[v0] = pv
							mate[pv] = v0
							v0 = ppv
						}
						found = true
						break
					}
					mw := mate[w]
					state[w] = 1
					touched[nt] = w
					nt++
					state[mw] = 0
					touched[nt] = mw
					nt++
					q[qt] = mw
					qt++
				}
			}
		}
	}
	var sz int64
	for i := 0; i < n; i++ {
		if int(mate[i]) > i {
			sz++
		}
	}
	return sz
}

func genDinic() ([]int32, []int32, []int64) {
	r := lcg{1010101}
	u := make([]int32, 80000)
	v := make([]int32, 80000)
	c := make([]int64, 80000)
	for i := 0; i < 100; i++ {
		c1, c2 := int64(r.rng(50, 150)), int64(r.rng(50, 150))
		u[2*i], v[2*i], c[2*i] = 0, int32(1+i), c1
		u[2*i+1], v[2*i+1], c[2*i+1] = int32(9899+i), 9999, c2
	}
	for i := 200; i < 80000; i++ {
		a := r.rng(0, 9899)
		la := a / 100
		k := r.rng(0, 9)
		maxDl := int32(99) - la
		if maxDl > 4 {
			maxDl = 4
		}
		var dl int32
		if k == 0 && la > 0 {
			dl = -1
		} else {
			dl = r.rng(1, maxDl)
		}
		lb := la + dl
		b0 := lb*100 + r.rng(0, 99)
		b := b0
		if a == b0 {
			b = (a + 1) % 10000
		}
		cp := int64(r.rng(1, 100))
		u[i], v[i], c[i] = a, b, cp
	}
	return u, v, c
}

func genMincost() ([]int32, []int32, []int64, []int64) {
	r := lcg{2020202}
	phi := make([]int64, 1000)
	for i := 0; i < 1000; i++ {
		phi[i] = int64(r.rng(-50, 50))
	}
	u := make([]int32, 8000)
	v := make([]int32, 8000)
	c := make([]int64, 8000)
	w := make([]int64, 8000)
	for i := 0; i < 20; i++ {
		c1, r1 := int64(r.rng(5, 20)), int64(r.rng(0, 40))
		c2, r2 := int64(r.rng(5, 20)), int64(r.rng(0, 40))
		b1, a2 := 1+i, 979+i
		u[2*i], v[2*i], c[2*i], w[2*i] = 0, int32(b1), c1, r1-phi[0]+phi[b1]
		u[2*i+1], v[2*i+1], c[2*i+1], w[2*i+1] = int32(a2), 999, c2, r2-phi[a2]+phi[999]
	}
	for i := 40; i < 8000; i++ {
		a := r.rng(0, 979)
		la := a / 20
		maxDl := int32(49) - la
		if maxDl > 3 {
			maxDl = 3
		}
		k := r.rng(0, 9)
		var dl int32
		if k == 0 {
			dl = 0
		} else {
			dl = r.rng(1, maxDl)
		}
		lb := la + dl
		b0 := lb*20 + r.rng(0, 19)
		b := b0
		if a == b0 {
			b = (a + 1) % 1000
		}
		cp, rc := int64(r.rng(1, 15)), int64(r.rng(0, 40))
		u[i], v[i], c[i], w[i] = a, b, cp, rc-phi[a]+phi[b]
	}
	return u, v, c, w
}

func genLSA() []int64 {
	r := lcg{3030303}
	a := make([]int64, 160000)
	for i := range a {
		a[i] = int64(r.rng(-5000, 5000))
	}
	return a
}

func genBip() ([]int32, []int32) {
	r := lcg{4040404}
	u := make([]int32, 64000)
	v := make([]int32, 64000)
	for i := 0; i < 64000; i++ {
		u[i], v[i] = r.rng(0, 7999), r.rng(0, 7999)
	}
	return u, v
}

func genBlos() ([]int32, []int32) {
	r := lcg{5050505}
	u := make([]int32, 900)
	v := make([]int32, 900)
	for i := 0; i < 200; i++ {
		g, o := i/5, i%5
		u[i], v[i] = int32(g*5+o), int32(g*5+(o+1)%5)
	}
	for i := 200; i < 260; i++ {
		k := i - 200
		g, o := k/3, k%3
		u[i], v[i] = int32(200+g*3+o), int32(200+g*3+(o+1)%3)
	}
	for i := 260; i < 900; i++ {
		a, b0 := r.rng(0, 299), r.rng(0, 299)
		b := b0
		if a == b0 {
			b = (a + 1) % 300
		}
		u[i], v[i] = a, b
	}
	return u, v
}

func main() {
	if len(os.Args) < 2 {
		os.Exit(2)
	}
	switch os.Args[1] {
	case "dinic":
		u, v, c := genDinic()
		_ = solveDinic(10000, u, v, c, 0, 9999)
		t0 := time.Now()
		var chk int64
		for r := 0; r < 5; r++ {
			chk = solveDinic(10000, u, v, c, 0, 9999)
		}
		fmt.Printf("CHECK %d %d\n", chk, time.Since(t0).Nanoseconds()/5)
	case "mincost":
		u, v, c, ec := genMincost()
		_ = solveMincost(1000, u, v, c, ec, 0, 999)
		t0 := time.Now()
		var chk int64
		for r := 0; r < 5; r++ {
			chk = solveMincost(1000, u, v, c, ec, 0, 999)
		}
		fmt.Printf("CHECK %d %d\n", chk, time.Since(t0).Nanoseconds()/5)
	case "jv":
		a := genLSA()
		_ = solveJV(400, a)
		t0 := time.Now()
		var chk int64
		for r := 0; r < 5; r++ {
			chk = solveJV(400, a)
		}
		fmt.Printf("CHECK %d %d\n", chk, time.Since(t0).Nanoseconds()/5)
	case "hk":
		u, v := genBip()
		_ = solveHK(8000, 8000, u, v)
		t0 := time.Now()
		var chk int64
		for r := 0; r < 5; r++ {
			chk = solveHK(8000, 8000, u, v)
		}
		fmt.Printf("CHECK %d %d\n", chk, time.Since(t0).Nanoseconds()/5)
	case "blossom":
		u, v := genBlos()
		_ = solveBlossom(300, u, v)
		t0 := time.Now()
		var chk int64
		for r := 0; r < 20; r++ {
			chk = solveBlossom(300, u, v)
		}
		fmt.Printf("CHECK %d %d\n", chk, time.Since(t0).Nanoseconds()/20)
	case "match":
		a := genLSA()
		bu, bv := genBip()
		nu, nv := genBlos()
		_ = solveJV(400, a)
		_ = solveHK(8000, 8000, bu, bv)
		_ = solveBlossom(300, nu, nv)
		t0 := time.Now()
		var c1, c2, c3 int64
		for r := 0; r < 3; r++ {
			c1 = solveJV(400, a)
			c2 = solveHK(8000, 8000, bu, bv)
			c3 = solveBlossom(300, nu, nv)
		}
		fmt.Printf("CHECK %d:%d:%d %d\n", c1, c2, c3, time.Since(t0).Nanoseconds()/3)
	default:
		os.Exit(2)
	}
}
