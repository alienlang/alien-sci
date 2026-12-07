// Head-to-head Go baseline implementing the same STR R-Tree, k-NN, and planar overlay pipeline:
//   1. Bulk-loaded flat SoA STR R-Tree (fanout 16) + 2,000 box overlap queries
//   2. Best-first priority-queue exact 10-NN on the 50,000-box STR R-Tree
//   3. 2D polygon boolean overlay (union + intersection + difference) on 200 64-vertex gear pairs
// Note: uses fast binary64 orientation without input/output validation (Alien arm runs full validated API).
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"sort"
	"time"
)

func norm0(x float64) float64 {
	if x == 0.0 {
		return 0.0
	}
	return x
}

func isqrtCeil(n int) int {
	if n <= 1 {
		return n
	}
	s := int(math.Sqrt(float64(n)))
	for s*s < n {
		s++
	}
	for s > 1 && (s-1)*(s-1) >= n {
		s--
	}
	return s
}

func idLess(keys []float64, a, b int32) bool {
	ka, kb := keys[a], keys[b]
	return ka < kb || (ka == kb && a < b)
}

func isortPerm(keys []float64, p []int32, lo, hi int) {
	for i := lo + 1; i < hi; i++ {
		iv := p[i]
		kv := keys[iv]
		j := i
		for j > lo {
			pi := p[j-1]
			pk := keys[pi]
			if kv < pk || (kv == pk && iv < pi) {
				p[j] = pi
				j--
			} else {
				break
			}
		}
		p[j] = iv
	}
}

func hsortSift(keys []float64, p []int32, lo, root, sz int) {
	for {
		left := root*2 + 1
		if left >= sz {
			break
		}
		right := left + 1
		best := left
		if right < sz && idLess(keys, p[lo+left], p[lo+right]) {
			best = right
		}
		if idLess(keys, p[lo+root], p[lo+best]) {
			p[lo+root], p[lo+best] = p[lo+best], p[lo+root]
			root = best
		} else {
			break
		}
	}
}

func hsortPerm(keys []float64, p []int32, lo, hi int) {
	sz := hi - lo
	if sz <= 1 {
		return
	}
	for i := sz/2 - 1; i >= 0; i-- {
		hsortSift(keys, p, lo, i, sz)
	}
	for end := sz; end > 1; end-- {
		p[lo], p[lo+end-1] = p[lo+end-1], p[lo]
		hsortSift(keys, p, lo, 0, end-1)
	}
}

func qselectPerm(keys []float64, p []int32, lo, hi, target, budget int) {
	for hi-lo > 24 && budget > 0 {
		mid0 := lo + ((hi - lo) >> 1)
		i0, i1, i2 := p[lo], p[mid0], p[hi-1]
		var pi int32
		if idLess(keys, i0, i1) {
			if idLess(keys, i1, i2) {
				pi = i1
			} else if idLess(keys, i0, i2) {
				pi = i2
			} else {
				pi = i0
			}
		} else {
			if idLess(keys, i0, i2) {
				pi = i0
			} else if idLess(keys, i1, i2) {
				pi = i2
			} else {
				pi = i1
			}
		}
		pk := keys[pi]
		i, j := lo, hi-1
		for {
			for keys[p[i]] < pk || (keys[p[i]] == pk && p[i] < pi) {
				i++
			}
			for pk < keys[p[j]] || (pk == keys[p[j]] && pi < p[j]) {
				j--
			}
			if i >= j {
				break
			}
			p[i], p[j] = p[j], p[i]
			i++
			j--
		}
		mid := j + 1
		if target < mid {
			hi = mid
		} else {
			lo = mid
		}
		budget--
	}
	if hi-lo <= 24 {
		isortPerm(keys, p, lo, hi)
	} else {
		hsortPerm(keys, p, lo, hi)
	}
}

func multiselectPerm(keys []float64, p []int32, lo, hi, chunk int) {
	cnt := hi - lo
	if cnt <= chunk {
		return
	}
	numChunks := (cnt + chunk - 1) / chunk
	mid := lo + (numChunks>>1)*chunk
	qselectPerm(keys, p, lo, hi, mid, 48)
	multiselectPerm(keys, p, lo, mid, chunk)
	multiselectPerm(keys, p, mid, hi, chunk)
}

func countStrNodes(cur, fanout int) int {
	acc := 0
	for {
		next := (cur + fanout - 1) / fanout
		acc += next
		if next <= 1 {
			return acc
		}
		cur = next
	}
}

type RTree struct {
	n, nn, root int
	ibox        []float64
	ids         []int32
	nbox        []float64
	nmeta       []int32
}

func buildRTree(boxes []float64, n int) RTree {
	const M = 16
	nn := countStrNodes(n, M)
	kx := make([]float64, n)
	ky := make([]float64, n)
	ids := make([]int32, n)
	for i := 0; i < n; i++ {
		b := i * 4
		kx[i] = boxes[b] + 0.5*(boxes[b+2]-boxes[b])
		ky[i] = boxes[b+1] + 0.5*(boxes[b+3]-boxes[b+1])
		ids[i] = int32(i)
	}
	leafCnt := (n + M - 1) / M
	sliceSz := isqrtCeil(leafCnt) * M
	multiselectPerm(kx, ids, 0, n, sliceSz)
	for lo := 0; lo < n; lo += sliceSz {
		hi := lo + sliceSz
		if hi > n {
			hi = n
		}
		multiselectPerm(ky, ids, lo, hi, M)
	}
	ibox := make([]float64, n*4)
	for i := 0; i < n; i++ {
		b := int(ids[i]) * 4
		ibox[i] = norm0(boxes[b])
		ibox[i+n] = norm0(boxes[b+1])
		ibox[i+2*n] = norm0(boxes[b+2])
		ibox[i+3*n] = norm0(boxes[b+3])
	}
	nbox := make([]float64, nn*4)
	nmeta := make([]int32, nn*3)
	cnt := leafCnt
	cbox := make([]float64, cnt*4)
	cmeta := make([]int32, cnt*3)
	for idx, st := 0, 0; st < n; idx, st = idx+1, st+M {
		en := st + M
		if en > n {
			en = n
		}
		x0, y0, x1, y1 := ibox[st], ibox[st+n], ibox[st+2*n], ibox[st+3*n]
		for i := st + 1; i < en; i++ {
			if ibox[i] < x0 {
				x0 = ibox[i]
			}
			if ibox[i+n] < y0 {
				y0 = ibox[i+n]
			}
			if ibox[i+2*n] > x1 {
				x1 = ibox[i+2*n]
			}
			if ibox[i+3*n] > y1 {
				y1 = ibox[i+3*n]
			}
		}
		cbox[idx], cbox[idx+cnt], cbox[idx+2*cnt], cbox[idx+3*cnt] = x0, y0, x1, y1
		cmeta[idx], cmeta[idx+cnt], cmeta[idx+2*cnt] = int32(st), int32(en), 0
	}
	base, lvl, root := 0, int32(1), 0
	for {
		if cnt <= 1 {
			for i := 0; i < cnt; i++ {
				nbox[base+i] = cbox[i]
				nbox[base+i+nn] = cbox[i+cnt]
				nbox[base+i+2*nn] = cbox[i+2*cnt]
				nbox[base+i+3*nn] = cbox[i+3*cnt]
				nmeta[base+i] = cmeta[i]
				nmeta[base+i+nn] = cmeta[i+cnt]
				nmeta[base+i+2*nn] = cmeta[i+2*cnt]
			}
			root = base
			break
		}
		nextCnt := (cnt + M - 1) / M
		if cnt > M {
			lkx := make([]float64, cnt)
			lky := make([]float64, cnt)
			pm := make([]int32, cnt)
			for i := 0; i < cnt; i++ {
				lkx[i] = cbox[i] + 0.5*(cbox[i+2*cnt]-cbox[i])
				lky[i] = cbox[i+cnt] + 0.5*(cbox[i+3*cnt]-cbox[i+cnt])
				pm[i] = int32(i)
			}
			ssz := isqrtCeil(nextCnt) * M
			multiselectPerm(lkx, pm, 0, cnt, ssz)
			for slo := 0; slo < cnt; slo += ssz {
				shi := slo + ssz
				if shi > cnt {
					shi = cnt
				}
				multiselectPerm(lky, pm, slo, shi, M)
			}
			obox := make([]float64, cnt*4)
			ometa := make([]int32, cnt*3)
			for i := 0; i < cnt; i++ {
				u := int(pm[i])
				obox[i], obox[i+cnt], obox[i+2*cnt], obox[i+3*cnt] = cbox[u], cbox[u+cnt], cbox[u+2*cnt], cbox[u+3*cnt]
				ometa[i], ometa[i+cnt], ometa[i+2*cnt] = cmeta[u], cmeta[u+cnt], cmeta[u+2*cnt]
			}
			cbox, cmeta = obox, ometa
		}
		for i := 0; i < cnt; i++ {
			nbox[base+i] = cbox[i]
			nbox[base+i+nn] = cbox[i+cnt]
			nbox[base+i+2*nn] = cbox[i+2*cnt]
			nbox[base+i+3*nn] = cbox[i+3*cnt]
			nmeta[base+i] = cmeta[i]
			nmeta[base+i+nn] = cmeta[i+cnt]
			nmeta[base+i+2*nn] = cmeta[i+2*cnt]
		}
		pbox := make([]float64, nextCnt*4)
		pmeta := make([]int32, nextCnt*3)
		for idx, st := 0, 0; st < cnt; idx, st = idx+1, st+M {
			en := st + M
			if en > cnt {
				en = cnt
			}
			x0, y0, x1, y1 := cbox[st], cbox[st+cnt], cbox[st+2*cnt], cbox[st+3*cnt]
			for i := st + 1; i < en; i++ {
				if cbox[i] < x0 {
					x0 = cbox[i]
				}
				if cbox[i+cnt] < y0 {
					y0 = cbox[i+cnt]
				}
				if cbox[i+2*cnt] > x1 {
					x1 = cbox[i+2*cnt]
				}
				if cbox[i+3*cnt] > y1 {
					y1 = cbox[i+3*cnt]
				}
			}
			pbox[idx], pbox[idx+nextCnt], pbox[idx+2*nextCnt], pbox[idx+3*nextCnt] = x0, y0, x1, y1
			pmeta[idx], pmeta[idx+nextCnt], pmeta[idx+2*nextCnt] = int32(base+st), int32(base+en), lvl
		}
		base += cnt
		cnt = nextCnt
		cbox, cmeta = pbox, pmeta
		lvl++
	}
	return RTree{n: n, nn: nn, root: root, ibox: ibox, ids: ids, nbox: nbox, nmeta: nmeta}
}

func (tr *RTree) queryBox(qx0, qy0, qx1, qy1 float64, out []int32) []int32 {
	out = out[:0]
	n, nn, root := tr.n, tr.nn, tr.root
	if n == 0 || tr.nbox[root] > qx1 || tr.nbox[root+2*nn] < qx0 ||
		tr.nbox[root+nn] > qy1 || tr.nbox[root+3*nn] < qy0 {
		return out
	}
	var stk [256]int
	top := 1
	stk[0] = root
	for top > 0 {
		top--
		u := stk[top]
		st, en, lv := int(tr.nmeta[u]), int(tr.nmeta[u+nn]), tr.nmeta[u+2*nn]
		if lv == 0 {
			for i := st; i < en; i++ {
				if tr.ibox[i] <= qx1 && tr.ibox[i+2*n] >= qx0 && tr.ibox[i+n] <= qy1 && tr.ibox[i+3*n] >= qy0 {
					out = append(out, tr.ids[i])
				}
			}
		} else {
			for i := st; i < en; i++ {
				if tr.nbox[i] <= qx1 && tr.nbox[i+2*nn] >= qx0 && tr.nbox[i+nn] <= qy1 && tr.nbox[i+3*nn] >= qy0 {
					stk[top] = i
					top++
				}
			}
		}
	}
	sort.Slice(out, func(i, j int) bool { return out[i] < out[j] })
	return out
}

type heapItem struct {
	d   float64
	tag int32
}

func boxDist(qx, qy, x0, y0, x1, y1 float64) float64 {
	dx := 0.0
	if qx < x0 {
		dx = x0 - qx
	} else if qx > x1 {
		dx = qx - x1
	}
	dy := 0.0
	if qy < y0 {
		dy = y0 - qy
	} else if qy > y1 {
		dy = qy - y1
	}
	return math.Sqrt(dx*dx + dy*dy)
}

func hless(a, b heapItem) bool { return a.d < b.d || (a.d == b.d && a.tag < b.tag) }

func hpush(h []heapItem, d float64, tag int32) []heapItem {
	it := heapItem{d, tag}
	i := len(h)
	h = append(h, it)
	for i > 0 {
		p := (i - 1) >> 1
		if hless(it, h[p]) {
			h[i] = h[p]
			i = p
		} else {
			break
		}
	}
	h[i] = it
	return h
}

func hpop(h []heapItem) (heapItem, []heapItem) {
	top := h[0]
	last := h[len(h)-1]
	h = h[:len(h)-1]
	n := len(h)
	if n > 0 {
		i := 0
		for {
			l := i*2 + 1
			if l >= n {
				break
			}
			r := l + 1
			b := l
			if r < n && hless(h[r], h[l]) {
				b = r
			}
			if hless(h[b], last) {
				h[i] = h[b]
				i = b
			} else {
				break
			}
		}
		h[i] = last
	}
	return top, h
}

func (tr *RTree) knn(qx, qy float64, k int, outIDs []int32, outDists []float64, h []heapItem) (int, []heapItem) {
	h = h[:0]
	n, nn, root := tr.n, tr.nn, tr.root
	need := k
	if n < need {
		need = n
	}
	if need == 0 {
		return 0, h
	}
	rd := boxDist(qx, qy, tr.nbox[root], tr.nbox[root+nn], tr.nbox[root+2*nn], tr.nbox[root+3*nn])
	h = hpush(h, rd, int32(-1-root))
	found := 0
	for found < need && len(h) > 0 {
		var cur heapItem
		cur, h = hpop(h)
		if cur.tag >= 0 {
			outIDs[found] = cur.tag
			outDists[found] = cur.d
			found++
		} else {
			u := int(-1 - cur.tag)
			st, en, lv := int(tr.nmeta[u]), int(tr.nmeta[u+nn]), tr.nmeta[u+2*nn]
			if lv == 0 {
				for i := st; i < en; i++ {
					d := boxDist(qx, qy, tr.ibox[i], tr.ibox[i+n], tr.ibox[i+2*n], tr.ibox[i+3*n])
					h = hpush(h, d, tr.ids[i])
				}
			} else {
				for i := st; i < en; i++ {
					d := boxDist(qx, qy, tr.nbox[i], tr.nbox[i+nn], tr.nbox[i+2*nn], tr.nbox[i+3*nn])
					h = hpush(h, d, int32(-1-i))
				}
			}
		}
	}
	return found, h
}

func orient2d(ax, ay, bx, by, cx, cy float64) int {
	if (ax == cx && ay == cy) || (bx == cx && by == cy) {
		return 0
	}
	d := (ax-cx)*(by-cy) - (ay-cy)*(bx-cx)
	if d > 0.0 {
		return 1
	} else if d < 0.0 {
		return -1
	}
	return 0
}

func ptStrictlyOnSeg(ax, ay, bx, by, px, py float64) bool {
	if (px == ax && py == ay) || (px == bx && py == by) {
		return false
	}
	return math.Min(ax, bx) <= px && px <= math.Max(ax, bx) &&
		math.Min(ay, by) <= py && py <= math.Max(ay, by) &&
		orient2d(ax, ay, bx, by, px, py) == 0
}

func ufFind(uf []int32, x int) int {
	for int(uf[x]) != x {
		p := int(uf[x])
		uf[x] = uf[p]
		x = p
	}
	return x
}

func vLess(vx, vy []float64, a, b int) bool {
	return vx[a] < vx[b] || (vx[a] == vx[b] && vy[a] < vy[b])
}

func vecHalf(dx, dy float64) int {
	if dy > 0.0 || (dy == 0.0 && dx > 0.0) {
		return 0
	}
	return 1
}

func angleCcwLess(vx, vy []float64, v, a, b int) bool {
	ha := vecHalf(vx[a]-vx[v], vy[a]-vy[v])
	hb := vecHalf(vx[b]-vx[v], vy[b]-vy[v])
	if ha != hb {
		return ha < hb
	}
	return orient2d(vx[v], vy[v], vx[a], vy[a], vx[b], vy[b]) > 0
}

func ringSignedArea(rx, ry []float64) float64 {
	n := len(rx)
	if n < 3 {
		return 0.0
	}
	x0, y0, acc := rx[0], ry[0], 0.0
	for i := 0; i < n; i++ {
		j := i + 1
		if j == n {
			j = 0
		}
		acc += (rx[i]-x0)*(ry[j]-y0) - (rx[j]-x0)*(ry[i]-y0)
	}
	return 0.5 * acc
}

type edge2 struct{ u, v int }
type seg5 struct{ cu, cv, dA, dB, oe int }

func polyBoolPair(ca []float64, na int, cb []float64, nb int, op int) (int64, float64) {
	E := na + nb
	ax := make([]float64, E)
	ay := make([]float64, E)
	bx := make([]float64, E)
	by := make([]float64, E)
	xmins := make([]float64, E)
	ymins := make([]float64, E)
	epoly := make([]int32, E)
	ordx := make([]int32, E)
	ordy := make([]int32, E)
	for i := 0; i < na; i++ {
		j := i + 1
		if j == na {
			j = 0
		}
		ax[i], ay[i], bx[i], by[i] = ca[2*i], ca[2*i+1], ca[2*j], ca[2*j+1]
		xmins[i], ymins[i] = math.Min(ax[i], bx[i]), math.Min(ay[i], by[i])
		epoly[i], ordx[i], ordy[i] = 0, int32(i), int32(i)
	}
	for i := 0; i < nb; i++ {
		j := i + 1
		if j == nb {
			j = 0
		}
		e := na + i
		ax[e], ay[e], bx[e], by[e] = cb[2*i], cb[2*i+1], cb[2*j], cb[2*j+1]
		xmins[e], ymins[e] = math.Min(ax[e], bx[e]), math.Min(ay[e], by[e])
		epoly[e], ordx[e], ordy[e] = 1, int32(e), int32(e)
	}
	isortPerm(xmins, ordx, 0, E)
	isortPerm(ymins, ordy, 0, E)
	pmaxx := make([]float64, E)
	pmaxy := make([]float64, E)
	for i := 0; i < E; i++ {
		e := int(ordx[i])
		mx := math.Max(ax[e], bx[e])
		if i == 0 || mx > pmaxx[i-1] {
			pmaxx[i] = mx
		} else {
			pmaxx[i] = pmaxx[i-1]
		}
		ey := int(ordy[i])
		my := math.Max(ay[ey], by[ey])
		if i == 0 || my > pmaxy[i-1] {
			pmaxy[i] = my
		} else {
			pmaxy[i] = pmaxy[i-1]
		}
	}

	pairs := make([]edge2, 0, 256)
	ncross := 0
	for si := 0; si < E; si++ {
		e := int(ordx[si])
		exmax, eymin, eymax := math.Max(ax[e], bx[e]), math.Min(ay[e], by[e]), math.Max(ay[e], by[e])
		for sj := si + 1; sj < E; sj++ {
			f := int(ordx[sj])
			if xmins[f] > exmax {
				break
			}
			if epoly[e] == epoly[f] {
				continue
			}
			if ymins[f] > eymax || math.Max(ay[f], by[f]) < eymin {
				continue
			}
			o1 := orient2d(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])
			o2 := orient2d(ax[e], ay[e], bx[e], by[e], bx[f], by[f])
			o3 := orient2d(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])
			o4 := orient2d(ax[f], ay[f], bx[f], by[f], bx[e], by[e])
			if o1*o2 < 0 && o3*o4 < 0 {
				pairs = append(pairs, edge2{e, f})
				ncross++
			} else if (o1 == 0 && ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) ||
				(o2 == 0 && ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) ||
				(o3 == 0 && ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) ||
				(o4 == 0 && ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], bx[e], by[e])) {
				pairs = append(pairs, edge2{e, -1 - f})
			}
		}
	}

	V := 2*E + ncross
	vx := make([]float64, V)
	vy := make([]float64, V)
	for i := 0; i < E; i++ {
		vx[2*i], vy[2*i], vx[2*i+1], vy[2*i+1] = ax[i], ay[i], bx[i], by[i]
	}
	splits := make([]edge2, 0, 2*E+2*ncross+32)
	for i := 0; i < E; i++ {
		splits = append(splits, edge2{i, 2 * i}, edge2{i, 2*i + 1})
	}
	vid := 2 * E
	for _, pr := range pairs {
		e, fraw := pr.u, pr.v
		if fraw >= 0 {
			f := fraw
			dx1, dy1 := bx[e]-ax[e], by[e]-ay[e]
			dx2, dy2 := bx[f]-ax[f], by[f]-ay[f]
			det := dx1*dy2 - dy1*dx2
			te := ((ax[f]-ax[e])*dy2 - (ay[f]-ay[e])*dx2) / det
			if te < 0.0 {
				te = 0.0
			} else if te > 1.0 {
				te = 1.0
			}
			ix := ax[e] + te*dx1
			if ax[e] == bx[e] {
				ix = ax[e]
			} else if ax[f] == bx[f] {
				ix = ax[f]
			}
			iy := ay[e] + te*dy1
			if ay[e] == by[e] {
				iy = ay[e]
			} else if ay[f] == by[f] {
				iy = ay[f]
			}
			vx[vid], vy[vid] = norm0(ix), norm0(iy)
			splits = append(splits, edge2{e, vid}, edge2{f, vid})
			vid++
		} else {
			f := -1 - fraw
			if ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]) {
				splits = append(splits, edge2{e, 2 * f})
			}
			if ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], bx[f], by[f]) {
				splits = append(splits, edge2{e, 2*f + 1})
			}
			if ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]) {
				splits = append(splits, edge2{f, 2 * e})
			}
			if ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], bx[e], by[e]) {
				splits = append(splits, edge2{f, 2*e + 1})
			}
		}
	}

	vord := make([]int32, V)
	uf := make([]int32, V)
	for i := 0; i < V; i++ {
		vord[i], uf[i] = int32(i), int32(i)
	}
	if V <= 24 {
		isortPerm(vx, vord, 0, V)
	} else {
		hsortPerm(vx, vord, 0, V)
	}
	for i := 0; i < V; i++ {
		va := int(vord[i])
		x, y := vx[va], vy[va]
		tx := 1.0e-12 * math.Max(1.0, math.Abs(x))
		ty := 1.0e-12 * math.Max(1.0, math.Abs(y))
		for j := i + 1; j < V; j++ {
			vb := int(vord[j])
			if vx[vb]-x > tx {
				break
			}
			if math.Abs(vy[vb]-y) <= ty {
				ra, rb := ufFind(uf, va), ufFind(uf, vb)
				if ra != rb {
					if ra < rb {
						uf[rb] = int32(ra)
					} else {
						uf[ra] = int32(rb)
					}
				}
			}
		}
	}
	for i := 0; i < V; i++ {
		uf[i] = int32(ufFind(uf, i))
	}

	offs := make([]int, E+1)
	for _, sp := range splits {
		offs[sp.u+1]++
	}
	for i := 0; i < E; i++ {
		offs[i+1] += offs[i]
	}
	curs := make([]int, E+1)
	copy(curs, offs)
	buckets := make([]int, len(splits))
	for _, sp := range splits {
		buckets[curs[sp.u]] = int(uf[sp.v])
		curs[sp.u]++
	}

	raw := make([]seg5, 0, len(splits))
	for e := 0; e < E; e++ {
		lo, hi := offs[e], offs[e+1]
		fwd := ax[e] < bx[e] || (ax[e] == bx[e] && ay[e] < by[e])
		for i := lo + 1; i < hi; i++ {
			val := buckets[i]
			j := i
			for j > lo {
				prev := buckets[j-1]
				less := vLess(vx, vy, val, prev)
				if !fwd {
					less = vLess(vx, vy, prev, val)
				}
				if less {
					buckets[j] = prev
					j--
				} else {
					break
				}
			}
			buckets[j] = val
		}
		for i := lo; i+1 < hi; i++ {
			u, v := buckets[i], buckets[i+1]
			if u == v {
				continue
			}
			lt := vLess(vx, vy, u, v)
			cu, cv, dir := v, u, -1
			if lt {
				cu, cv, dir = u, v, 1
			}
			dA, dB := 0, 0
			if epoly[e] == 0 {
				dA = dir
			} else {
				dB = dir
			}
			raw = append(raw, seg5{cu, cv, dA, dB, e})
		}
	}
	sort.Slice(raw, func(i, j int) bool {
		if raw[i].cu != raw[j].cu {
			return raw[i].cu < raw[j].cu
		}
		return raw[i].cv < raw[j].cv
	})

	msegs := make([]seg5, 0, len(raw))
	for i := 0; i < len(raw); {
		s := raw[i]
		j := i + 1
		for j < len(raw) && raw[j].cu == s.cu && raw[j].cv == s.cv {
			s.dA += raw[j].dA
			s.dB += raw[j].dB
			j++
		}
		if s.dA != 0 || s.dB != 0 {
			msegs = append(msegs, s)
		}
		i = j
	}

	oute := make([]edge2, 0, len(msegs))
	for _, s := range msegs {
		ux, uy, wx, wy := vx[s.cu], vy[s.cu], vx[s.cv], vy[s.cv]
		mx, my := ux+0.5*(wx-ux), uy+0.5*(wy-uy)
		var wAL, wBL, wAR, wBR int
		if ux == wx {
			lo, hi := 0, E
			tgt := my + 1.0e-12
			for lo < hi {
				md := (lo + hi) >> 1
				if ymins[ordy[md]] <= tgt {
					lo = md + 1
				} else {
					hi = md
				}
			}
			for k := lo - 1; k >= 0; k-- {
				if pmaxy[k] <= my-1.0e-12 {
					break
				}
				f := int(ordy[k])
				if f == s.oe {
					continue
				}
				up := ay[f] < by[f]
				ly, uy0 := by[f], ay[f]
				lx, ux0 := bx[f], ax[f]
				if up {
					ly, uy0, lx, ux0 = ay[f], by[f], ax[f], bx[f]
				}
				if ly == uy0 || my < ly || my >= uy0 {
					continue
				}
				if orient2d(lx, ly, ux0, uy0, mx, my) < 0 {
					dw := 1
					if up {
						dw = -1
					}
					if epoly[f] == 0 {
						wAL += dw
					} else {
						wBL += dw
					}
				}
			}
			wAR, wBR = wAL-s.dA, wBL-s.dB
		} else {
			lo, hi := 0, E
			tgt := mx + 1.0e-12
			for lo < hi {
				md := (lo + hi) >> 1
				if xmins[ordx[md]] <= tgt {
					lo = md + 1
				} else {
					hi = md
				}
			}
			for k := lo - 1; k >= 0; k-- {
				if pmaxx[k] <= mx-1.0e-12 {
					break
				}
				f := int(ordx[k])
				if f == s.oe {
					continue
				}
				l2r := ax[f] < bx[f]
				lx, rx, ly, ry := bx[f], ax[f], by[f], ay[f]
				if l2r {
					lx, rx, ly, ry = ax[f], bx[f], ay[f], by[f]
				}
				if lx == rx || mx < lx || mx >= rx {
					continue
				}
				if math.Min(ly, ry) > my {
					continue
				}
				if math.Max(ly, ry) < my || orient2d(lx, ly, rx, ry, mx, my) > 0 {
					dw := -1
					if l2r {
						dw = 1
					}
					if epoly[f] == 0 {
						wAR += dw
					} else {
						wBR += dw
					}
				}
			}
			wAL, wBL = wAR+s.dA, wBR+s.dB
		}
		inAL, inBL, inAR, inBR := wAL != 0, wBL != 0, wAR != 0, wBR != 0
		var outL, outR bool
		if op == 0 {
			outL, outR = inAL || inBL, inAR || inBR
		} else if op == 1 {
			outL, outR = inAL && inBL, inAR && inBR
		} else {
			outL, outR = inAL && !inBL, inAR && !inBR
		}
		if outL && !outR {
			oute = append(oute, edge2{s.cu, s.cv})
		} else if !outL && outR {
			oute = append(oute, edge2{s.cv, s.cu})
		}
	}

	ocnt := len(oute)
	if ocnt == 0 {
		return 0, 0.0
	}
	head := make([]int, V+1)
	for _, e := range oute {
		head[e.u+1]++
	}
	for v := 0; v < V; v++ {
		head[v+1] += head[v]
	}
	acur := make([]int, V+1)
	copy(acur, head)
	adj := make([]int, ocnt)
	for idx, e := range oute {
		adj[acur[e.u]] = idx
		acur[e.u]++
	}
	for v := 0; v < V; v++ {
		lo, hi := head[v], head[v+1]
		if hi-lo > 1 {
			for k := lo + 1; k < hi; k++ {
				ev := adj[k]
				j := k
				for j > lo && angleCcwLess(vx, vy, v, oute[ev].v, oute[adj[j-1]].v) {
					adj[j] = adj[j-1]
					j--
				}
				adj[j] = ev
			}
		}
	}

	used := make([]uint8, ocnt)
	stk := make([]int, ocnt+2)
	sprev := make([]int, ocnt+2)
	instk := make([]int, V)
	for i := 0; i < V; i++ {
		instk[i] = -1
	}
	rx := make([]float64, 0, ocnt+2)
	ry := make([]float64, 0, ocnt+2)
	rings := int64(0)
	area := 0.0

	for e0 := 0; e0 < ocnt; e0++ {
		if used[e0] != 0 {
			continue
		}
		u0 := oute[e0].u
		top, curE := 1, e0
		stk[0], sprev[0], instk[u0] = u0, 0, 0
		for curE >= 0 {
			u, v := oute[curE].u, oute[curE].v
			used[curE] = 1
			pos := instk[v]
			if pos >= 0 {
				cnt := top - pos
				if cnt >= 3 {
					rx, ry = rx[:0], ry[:0]
					for k := 0; k < cnt; k++ {
						rx = append(rx, vx[stk[pos+k]])
						ry = append(ry, vy[stk[pos+k]])
					}
					a := ringSignedArea(rx, ry)
					if a != 0.0 {
						rings++
						area += a
					}
				}
				if pos == 0 {
					for k := 0; k < top; k++ {
						instk[stk[k]] = -1
					}
					break
				}
				for k := pos + 1; k < top; k++ {
					instk[stk[k]] = -1
				}
				top = pos + 1
				u = sprev[pos]
			} else {
				stk[top], sprev[top], instk[v] = v, u, top
				top++
			}
			lo, hi := head[v], head[v+1]
			deg := hi - lo
			curE = -1
			if deg == 1 {
				if used[adj[lo]] == 0 {
					curE = adj[lo]
				}
			} else if deg > 1 {
				bpos := lo
				for bpos < hi && !angleCcwLess(vx, vy, v, u, oute[adj[bpos]].v) {
					bpos++
				}
				idx := bpos - lo - 1
				if bpos == lo {
					idx = deg - 1
				}
				for r := 0; r < deg; r++ {
					cand := adj[lo+idx]
					if used[cand] == 0 {
						curE = cand
						break
					}
					if idx == 0 {
						idx = deg - 1
					} else {
						idx--
					}
				}
			}
			if curE < 0 {
				for k := 0; k < top; k++ {
					instk[stk[k]] = -1
				}
			}
		}
	}
	return rings, area
}

func main() {
	if len(os.Args) < 2 {
		os.Exit(2)
	}
	raw, err := os.ReadFile(os.Args[1])
	if err != nil || len(raw) != 263200*8 {
		os.Exit(1)
	}
	data := make([]float64, 263200)
	for i := 0; i < 263200; i++ {
		data[i] = math.Float64frombits(binary.LittleEndian.Uint64(raw[i*8 : i*8+8]))
	}
	boxes := data[0:200000]
	qboxes := data[200000:208000]
	qpts := data[208000:212000]
	gears := data[212000:263200]

	t0 := time.Now()
	tr := buildRTree(boxes, 50000)
	qbuf := make([]int32, 0, 128)
	bhits, bhash := int64(0), int64(0)
	for q := 0; q < 2000; q++ {
		b := q * 4
		qbuf = tr.queryBox(qboxes[b], qboxes[b+1], qboxes[b+2], qboxes[b+3], qbuf)
		bhits += int64(len(qbuf))
		for _, id := range qbuf {
			bhash = (bhash*131 + int64((q+1)*17) + int64(id)) & 2147483647
		}
	}
	d1 := time.Since(t0).Nanoseconds()

	t1 := time.Now()
	heap := make([]heapItem, 0, 256)
	var kids [10]int32
	var kdists [10]float64
	khash := int64(0)
	kdsum := 0.0
	for q := 0; q < 2000; q++ {
		var m int
		m, heap = tr.knn(qpts[2*q], qpts[2*q+1], 10, kids[:], kdists[:], heap)
		for i := 0; i < m; i++ {
			khash = (khash*131 + 1 + int64(kids[i])) & 2147483647
			kdsum += kdists[i]
		}
	}
	d2 := time.Since(t1).Nanoseconds()

	t2 := time.Now()
	brings := int64(0)
	basum := 0.0
	for i := 0; i < 200; i++ {
		off := i * 256
		ca := gears[off : off+128]
		cb := gears[off+128 : off+256]
		ru, au := polyBoolPair(ca, 64, cb, 64, 0)
		ri, ai := polyBoolPair(ca, 64, cb, 64, 1)
		rd, ad := polyBoolPair(ca, 64, cb, 64, 2)
		brings += ru + ri + rd
		basum += au + ai + ad
	}
	d3 := time.Since(t2).Nanoseconds()

	kq := int64(kdsum*10000.0 + 0.5)
	bq := int64(basum*10000.0 + 0.5)
	fmt.Printf("%d %d %d %d:%d %d:%d %d:%d\n", d1, d2, d3, bhits, bhash, khash, kq, brings, bq)
}
