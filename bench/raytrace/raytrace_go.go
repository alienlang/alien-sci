// bench/raytrace/raytrace_go.go -- Go baseline for bench/raytrace (exp.mesh + exp.bvh + exp.raytrace).
//
// Same algorithms (stackless skip-link traversal included) and floating-point evaluation order as raytrace_c.c and lib/exp/{bvh_build,bvh,raytrace}.aln.
// Build with the default GOAMD64=v1 (no fused multiply-add) so the RGBA output is bit-identical.
//
// Usage: raytrace_go build <mesh.stl> <rounds>
//
//	raytrace_go render <scene.stl> <out.rgba> <width> <height> <spp> <depth> <threads>
package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"runtime"
	"strconv"
	"sync"
	"sync/atomic"
	"time"
)

type Mesh struct {
	nt  int
	pos []float64
	mat []int
}

type Bvh struct {
	nb                       []float64
	nm                       []int32
	tv, tb                   []float64
	ids                      []int32
	sk                       []int32 // per-octant skip links (8 x nodes)
	nodes, nt, depth, leaves int
	pad, sah                 float64
}

func loadSTL(path string) (*Mesh, bool) {
	buf, err := os.ReadFile(path)
	if err != nil || len(buf) < 84 {
		return nil, false
	}
	nt := int(binary.LittleEndian.Uint32(buf[80:84]))
	if 84+50*nt != len(buf) {
		return nil, false
	}
	m := &Mesh{nt: nt, pos: make([]float64, 9*nt), mat: make([]int, nt)}
	for k := 0; k < nt; k++ {
		r := buf[84+50*k:]
		for j := 0; j < 9; j++ {
			m.pos[9*k+j] = float64(math.Float32frombits(binary.LittleEndian.Uint32(r[12+4*j:])))
		}
		m.mat[k] = int(binary.LittleEndian.Uint16(r[48:]))
	}
	return m, true
}

// ---------------------------------------------------------------------------------------------------------------
// BVH build
// ---------------------------------------------------------------------------------------------------------------

const (
	bins    = 16
	maxLeaf = 4
	maxDep  = 64
	ct      = 1.0
	ci      = 1.0
)

func min3(a, b, c float64) float64 {
	if a < b {
		if a < c {
			return a
		}
		return c
	}
	if b < c {
		return b
	}
	return c
}

func max3(a, b, c float64) float64 {
	if a > b {
		if a > c {
			return a
		}
		return c
	}
	if b > c {
		return b
	}
	return c
}

func boxArea(b []float64) float64 {
	dx, dy, dz := b[3]-b[0], b[4]-b[1], b[5]-b[2]
	if dx < 0 || dy < 0 || dz < 0 {
		return 0
	}
	return 2.0 * ((dx*dy + dy*dz) + dz*dx)
}

func resetBox(b []float64) {
	b[0], b[1], b[2] = math.Inf(1), math.Inf(1), math.Inf(1)
	b[3], b[4], b[5] = math.Inf(-1), math.Inf(-1), math.Inf(-1)
}

func growBox(b []float64, x0, y0, z0, x1, y1, z1 float64) {
	if x0 < b[0] {
		b[0] = x0
	}
	if y0 < b[1] {
		b[1] = y0
	}
	if z0 < b[2] {
		b[2] = z0
	}
	if x1 > b[3] {
		b[3] = x1
	}
	if y1 > b[4] {
		b[4] = y1
	}
	if z1 > b[5] {
		b[5] = z1
	}
}

func binOf(c, lo, k float64, nb int) int {
	x := (c - lo) * k
	if x < 0 {
		return 0
	}
	b := 31
	if x < 32.0 {
		b = int(x)
	}
	if b >= nb {
		return nb - 1
	}
	return b
}

type scratch struct {
	node, cent  [6]float64
	k           [3]float64
	invArea     float64
	axis, split int
	cost        float64
	lbox, rbox  [6]float64
	parea, pcnt [32]float64
	bins        [3][32][7]float64
}

func (s *scratch) binRecords(r []float64, st, e, nb int) {
	for a := 0; a < 3; a++ {
		for i := 0; i < nb; i++ {
			s.bins[a][i][0] = 0
			resetBox(s.bins[a][i][1:])
		}
	}
	for i := st; i < e; i++ {
		o := r[10*i : 10*i+10]
		for a := 0; a < 3; a++ {
			if !(s.k[a] > 0) {
				continue
			}
			bn := s.bins[a][binOf(o[a], s.cent[a], s.k[a], nb)][:]
			bn[0] = bn[0] + 1.0
			growBox(bn[1:], o[3], o[4], o[5], o[6], o[7], o[8])
		}
	}
}

func (s *scratch) sweepAxis(a, nb int) {
	resetBox(s.lbox[:])
	cnt := 0.0
	for i := 0; i < nb-1; i++ {
		bn := s.bins[a][i][:]
		if bn[0] > 0 {
			cnt = cnt + bn[0]
			growBox(s.lbox[:], bn[1], bn[2], bn[3], bn[4], bn[5], bn[6])
		}
		s.parea[i] = boxArea(s.lbox[:])
		s.pcnt[i] = cnt
	}
	resetBox(s.rbox[:])
	c2 := 0.0
	for i := nb - 1; i >= 1; i-- {
		bn := s.bins[a][i][:]
		if bn[0] > 0 {
			c2 = c2 + bn[0]
			growBox(s.rbox[:], bn[1], bn[2], bn[3], bn[4], bn[5], bn[6])
		}
		lcnt := s.pcnt[i-1]
		cost := ct + (ci*s.invArea)*(s.parea[i-1]*lcnt+boxArea(s.rbox[:])*c2)
		if lcnt > 0 && c2 > 0 && cost < s.cost {
			s.axis, s.split, s.cost = a, i, cost
		}
	}
}

func swapRec(r []float64, i, j int) {
	for t := 0; t < 10; t++ {
		r[10*i+t], r[10*j+t] = r[10*j+t], r[10*i+t]
	}
}

func (s *scratch) partition(r []float64, i, j, a, split, nb int) int {
	for i <= j {
		if binOf(r[10*i+a], s.cent[a], s.k[a], nb) < split {
			i++
		} else {
			swapRec(r, i, j)
			j--
		}
	}
	return i
}

func widest(c []float64) int {
	ex, ey, ez := c[3]-c[0], c[4]-c[1], c[5]-c[2]
	if !(ex < ey) && !(ex < ez) {
		return 0
	}
	if !(ey < ez) {
		return 1
	}
	return 2
}

func (s *scratch) chooseSplit(r []float64, st, e, d int) (int, int) {
	cnt := e - st
	nb := bins
	if cnt < bins {
		nb = cnt
		if cnt < 2 {
			nb = 2
		}
	}
	f := float64(nb) * 0.9999990463256836
	for a := 0; a < 3; a++ {
		ex := s.cent[3+a] - s.cent[a]
		kk := f / ex
		if ex > 0 && (kk-kk) == 0 {
			s.k[a] = kk
		} else {
			s.k[a] = 0
		}
	}
	s.axis, s.split, s.cost = -1, 0, 1e308
	area := boxArea(s.node[:])
	if area > 0 {
		s.invArea = 1.0 / area
	} else {
		s.invArea = 0
	}
	wide := widest(s.cent[:])
	median := (st + e) / 2
	small := cnt <= maxLeaf
	if cnt <= 1 {
		return st, -1
	}
	if d >= maxDep {
		if small {
			return st, -1
		}
		return median, wide
	}
	s.binRecords(r, st, e, nb)
	for a := 0; a < 3; a++ {
		if s.k[a] > 0 {
			s.sweepAxis(a, nb)
		}
	}
	if s.axis < 0 {
		if small {
			return st, -1
		}
		return median, wide
	}
	leafCost := ci * float64(cnt)
	if !(s.cost < leafCost) && small {
		return st, -1
	}
	mid := s.partition(r, st, e-1, s.axis, s.split, nb)
	if mid <= st || mid >= e {
		return median, s.axis
	}
	return mid, s.axis
}

func bvhBuild(m *Mesh) *Bvh {
	nt := m.nt
	mx := 0.0
	for _, v := range m.pos {
		a := v
		if v < 0 {
			a = 0.0 - v
		}
		if a > mx {
			mx = a
		}
	}
	pad := mx * 4.656612873077393e-10
	if !(pad > 9.332636185032189e-302) {
		pad = 9.332636185032189e-302
	}
	r := make([]float64, 10*nt)
	for k := 0; k < nt; k++ {
		p := m.pos[9*k : 9*k+9]
		x0, y0, z0 := min3(p[0], p[3], p[6])-pad, min3(p[1], p[4], p[7])-pad, min3(p[2], p[5], p[8])-pad
		x1, y1, z1 := max3(p[0], p[3], p[6])+pad, max3(p[1], p[4], p[7])+pad, max3(p[2], p[5], p[8])+pad
		o := r[10*k : 10*k+10]
		o[0], o[1], o[2] = 0.5*x0+0.5*x1, 0.5*y0+0.5*y1, 0.5*z0+0.5*z1
		o[3], o[4], o[5], o[6], o[7], o[8] = x0, y0, z0, x1, y1, z1
		o[9] = float64(k)
	}
	maxn := 2*nt - 1
	if nt < 1 {
		maxn = 1
	}
	b := &Bvh{nb: make([]float64, 6*maxn), nm: make([]int32, 2*maxn)}
	ws := make([]int, 0, 4*300)
	ws = append(ws, 0, 0, nt, 0)
	next, maxd := 1, 0
	s := &scratch{}
	for len(ws) > 0 {
		w := ws[len(ws)-4:]
		node, st, e, d := w[0], w[1], w[2], w[3]
		resetBox(s.node[:])
		resetBox(s.cent[:])
		for i := st; i < e; i++ {
			o := r[10*i : 10*i+10]
			growBox(s.node[:], o[3], o[4], o[5], o[6], o[7], o[8])
			growBox(s.cent[:], o[0], o[1], o[2], o[0], o[1], o[2])
		}
		copy(b.nb[6*node:6*node+6], s.node[:])
		mid, axis := s.chooseSplit(r, st, e, d)
		if d > maxd {
			maxd = d
		}
		if mid <= st {
			b.nm[2*node], b.nm[2*node+1] = int32(st), int32(e-st)
			ws = ws[:len(ws)-4]
		} else {
			if axis < 0 {
				axis = 0
			}
			b.nm[2*node], b.nm[2*node+1] = int32(next), int32(-1-axis)
			w[0], w[1], w[2], w[3] = next+1, mid, e, d+1
			ws = append(ws, next, st, mid, d+1)
			next += 2
		}
	}
	b.nodes, b.nt, b.depth, b.pad = next, nt, maxd, pad
	b.tv, b.tb, b.ids = make([]float64, 9*nt), make([]float64, 6*nt), make([]int32, nt)
	for k := 0; k < nt; k++ {
		id := int(r[10*k+9])
		b.ids[k] = int32(id)
		copy(b.tv[9*k:9*k+9], m.pos[9*id:9*id+9])
		copy(b.tb[6*k:6*k+6], r[10*k+3:10*k+9])
	}
	acc, leaves := 0.0, 0
	for i := 0; i < b.nodes; i++ {
		a := boxArea(b.nb[6*i : 6*i+6])
		c := b.nm[2*i+1]
		if c >= 0 {
			acc = acc + a*(ci*float64(c))
			leaves++
		} else {
			acc = acc + a*ct
		}
	}
	ra := boxArea(b.nb[0:6])
	if ra > 0 {
		b.sah = acc / ra
	}
	b.leaves = leaves
	n := b.nodes
	b.sk = make([]int32, 8*n)
	for i := range b.sk {
		b.sk[i] = -1
	}
	for o := 0; o < 8; o++ {
		s := b.sk[o*n : (o+1)*n]
		for i := 0; i < n; i++ {
			a, c := int(b.nm[2*i]), int(b.nm[2*i+1])
			if c >= 0 {
				continue
			}
			c1, c2 := a, a+1
			if (o>>uint(-1-c))&1 == 1 {
				c1, c2 = a+1, a
			}
			s[c1] = int32(c2)
			s[c2] = s[i]
		}
	}
	return b
}

// ---------------------------------------------------------------------------------------------------------------
// Traversal
// ---------------------------------------------------------------------------------------------------------------

type Ray struct {
	ox, oy, oz, dx, dy, dz, tmin, tmax float64
}

func mtHit(tv []float64, k int, r *Ray) (float64, bool) {
	p := tv[9*k : 9*k+9]
	v0x, v0y, v0z := p[0], p[1], p[2]
	e2x, e2y, e2z := p[6]-v0x, p[7]-v0y, p[8]-v0z
	dx, dy, dz := r.dx, r.dy, r.dz
	px, py, pz := dy*e2z-dz*e2y, dz*e2x-dx*e2z, dx*e2y-dy*e2x
	e1x, e1y, e1z := p[3]-v0x, p[4]-v0y, p[5]-v0z
	det := (e1x*px + e1y*py) + e1z*pz
	if det == 0 {
		return 0, false
	}
	inv := 1.0 / det
	sx, sy, sz := r.ox-v0x, r.oy-v0y, r.oz-v0z
	u := ((sx*px + sy*py) + sz*pz) * inv
	if !(u >= 0 && u <= 1) {
		return 0, false
	}
	qx, qy, qz := sy*e1z-sz*e1y, sz*e1x-sx*e1z, sx*e1y-sy*e1x
	v := ((dx*qx + dy*qy) + dz*qz) * inv
	w := u + v
	if !(v >= 0 && w <= 1) {
		return 0, false
	}
	return ((e2x*qx + e2y*qy) + e2z*qz) * inv, true
}

type rayAux struct {
	ix, iy, iz    float64
	nxo, nyo, nzo int
}

func slab(bx []float64, r *Ray, a *rayAux) (float64, float64, float64, float64, float64, float64) {
	return (bx[a.nxo] - r.ox) * a.ix, (bx[3-a.nxo] - r.ox) * a.ix,
		(bx[1+a.nyo] - r.oy) * a.iy, (bx[4-a.nyo] - r.oy) * a.iy,
		(bx[2+a.nzo] - r.oz) * a.iz, (bx[5-a.nzo] - r.oz) * a.iz
}

func rayOK(r *Ray) bool {
	for _, v := range [6]float64{r.ox, r.oy, r.oz, r.dx, r.dy, r.dz} {
		if !((v - v) == 0) {
			return false
		}
	}
	if r.dx == 0 && r.dy == 0 && r.dz == 0 {
		return false
	}
	return r.tmin < r.tmax || r.tmin == r.tmax
}

func mkAux(r *Ray) rayAux {
	a := rayAux{ix: 1.0 / r.dx, iy: 1.0 / r.dy, iz: 1.0 / r.dz}
	if a.ix < 0 {
		a.nxo = 3
	}
	if a.iy < 0 {
		a.nyo = 3
	}
	if a.iz < 0 {
		a.nzo = 3
	}
	return a
}

func octantLinks(b *Bvh, a *rayAux) []int32 {
	o := 0
	if a.nxo == 3 {
		o++
	}
	if a.nyo == 3 {
		o += 2
	}
	if a.nzo == 3 {
		o += 4
	}
	return b.sk[o*b.nodes : (o+1)*b.nodes]
}

func nearChild(c, na int, a *rayAux) int {
	var flip bool
	switch c {
	case -1:
		flip = a.nxo == 3
	case -2:
		flip = a.nyo == 3
	default:
		flip = a.nzo == 3
	}
	if flip {
		return na + 1
	}
	return na
}

// traceClosest is the stackless near-first traversal over the octant's skip links.
func traceClosest(b *Bvh, r *Ray) (int, float64) {
	if !rayOK(r) || b.nt == 0 {
		return -1, r.tmax
	}
	a := mkAux(r)
	sk := octantLinks(b, &a)
	node, bk := 0, -1
	best := r.tmax
	for node >= 0 {
		tnx, tfx, tny, tfy, tnz, tfz := slab(b.nb[6*node:], r, &a)
		lo, hi := r.tmin, best
		if tnx > tfy || tnx > tfz || tny > tfx || tny > tfz || tnz > tfx || tnz > tfy || tnx > hi || tny > hi ||
			tnz > hi || lo > tfx || lo > tfy || lo > tfz {
			node = int(sk[node])
			continue
		}
		na, c := int(b.nm[2*node]), int(b.nm[2*node+1])
		if c >= 0 {
			for ti := na; ti < na+c; ti++ {
				th, ok := mtHit(b.tv, ti, r)
				if !ok || !(th >= r.tmin && th <= best) {
					continue
				}
				if !(th < best || bk < 0 || b.ids[ti] < b.ids[bk]) {
					continue
				}
				t0, t1, t2, t3, t4, t5 := slab(b.tb[6*ti:], r, &a)
				if t0 > th || t2 > th || t4 > th || th > t1 || th > t3 || th > t5 {
					continue
				}
				best, bk = th, ti
			}
			node = int(sk[node])
		} else {
			node = nearChild(c, na, &a)
		}
	}
	return bk, best
}

func traceAny(b *Bvh, r *Ray) bool {
	if !rayOK(r) || b.nt == 0 {
		return false
	}
	a := mkAux(r)
	sk := octantLinks(b, &a)
	node := 0
	for node >= 0 {
		tnx, tfx, tny, tfy, tnz, tfz := slab(b.nb[6*node:], r, &a)
		lo, hi := r.tmin, r.tmax
		if tnx > tfy || tnx > tfz || tny > tfx || tny > tfz || tnz > tfx || tnz > tfy || tnx > hi || tny > hi ||
			tnz > hi || lo > tfx || lo > tfy || lo > tfz {
			node = int(sk[node])
			continue
		}
		na, c := int(b.nm[2*node]), int(b.nm[2*node+1])
		if c >= 0 {
			for ti := na; ti < na+c; ti++ {
				th, ok := mtHit(b.tv, ti, r)
				if !ok || !(th >= r.tmin && th <= r.tmax) {
					continue
				}
				t0, t1, t2, t3, t4, t5 := slab(b.tb[6*ti:], r, &a)
				if !(t0 > th || t2 > th || t4 > th || th > t1 || th > t3 || th > t5) {
					return true
				}
			}
			node = int(sk[node])
		} else {
			node = nearChild(c, na, &a)
		}
	}
	return false
}

// ---------------------------------------------------------------------------------------------------------------
// Path tracer
// ---------------------------------------------------------------------------------------------------------------

func hash32(x uint64) uint32 {
	a := uint32(x)
	b := (a ^ (a >> 16)) * 2146121005
	c := (b ^ (b >> 15)) * 2221713035
	return c ^ (c >> 16)
}

func rnd(ss uint32, d int) float64 {
	return float64(hash32(uint64(ss)+uint64(d)*1663821227)>>8) * 5.9604644775390625e-08
}

type Mat struct {
	kind                            int
	r, g, b, rough, ior, er, eg, eb float64
}

var mats = [7]Mat{
	{0, 0.73, 0.73, 0.73, 0, 1, 0, 0, 0}, {0, 0.65, 0.05, 0.05, 0, 1, 0, 0, 0},
	{0, 0.12, 0.45, 0.15, 0, 1, 0, 0, 0}, {3, 0, 0, 0, 0, 1, 15, 15, 15},
	{1, 0.8, 0.85, 0.88, 0.05, 1, 0, 0, 0}, {2, 1, 1, 1, 0, 1.5, 0, 0, 0},
	{0, 0.8, 0.55, 0.2, 0, 1, 0, 0, 0},
}

type Scene struct {
	b               *Bvh
	tmat            []int
	lights, cdf     []float64
	nl              int
	larea, eps      float64
	cam             [12]float64
	w, h, spp, maxd int
	seed            uint32
	out             []byte
}

func unit3(x, y, z float64) (float64, float64, float64) {
	l := math.Sqrt((x*x + y*y) + z*z)
	inv := 0.0
	if l > 0 {
		inv = 1.0 / l
	}
	return x * inv, y * inv, z * inv
}

func cross3(ax, ay, az, bx, by, bz float64) (float64, float64, float64) {
	return ay*bz - az*by, az*bx - ax*bz, ax*by - ay*bx
}

func camera(aspect float64) [12]float64 {
	fx, fy, fz := 0.0, 1.0, 3.9
	hh := 0.36
	hw := aspect * hh
	wx, wy, wz := unit3(fx-0.0, fy-1.0, fz-0.0)
	cx, cy, cz := cross3(0, 1, 0, wx, wy, wz)
	ux, uy, uz := unit3(cx, cy, cz)
	vx, vy, vz := cross3(wx, wy, wz, ux, uy, uz)
	hx, hy, hz := (2.0*hw)*ux, (2.0*hw)*uy, (2.0*hw)*uz
	qx, qy, qz := (2.0*hh)*vx, (2.0*hh)*vy, (2.0*hh)*vz
	return [12]float64{fx, fy, fz, (-0.5*hx - 0.5*qx) - wx, (-0.5*hy - 0.5*qy) - wy, (-0.5*hz - 0.5*qz) - wz,
		hx, hy, hz, qx, qy, qz}
}

type Path struct {
	ray                Ray
	tr, tg, tb         float64
	lr, lg, lb         float64
	px, py, pz         float64
	nx, ny, nz         float64
	spec, alive, front bool
}

func (p *Path) addRad(fr, fg, fb float64) {
	p.lr = p.lr + p.tr*fr
	p.lg = p.lg + p.tg*fg
	p.lb = p.lb + p.tb*fb
}

func (p *Path) setRay(ox, oy, oz, dx, dy, dz float64) {
	p.ray = Ray{ox, oy, oz, dx, dy, dz, 0, math.Inf(1)}
}

func (p *Path) setHit(tv []float64, k int, t float64) {
	q := tv[9*k : 9*k+9]
	dx, dy, dz := p.ray.dx, p.ray.dy, p.ray.dz
	p.px, p.py, p.pz = p.ray.ox+t*dx, p.ray.oy+t*dy, p.ray.oz+t*dz
	e1x, e1y, e1z := q[3]-q[0], q[4]-q[1], q[5]-q[2]
	e2x, e2y, e2z := q[6]-q[0], q[7]-q[1], q[8]-q[2]
	nx, ny, nz := e1y*e2z-e1z*e2y, e1z*e2x-e1x*e2z, e1x*e2y-e1y*e2x
	inv := 1.0 / math.Sqrt((nx*nx+ny*ny)+nz*nz)
	ux, uy, uz := nx*inv, ny*inv, nz*inv
	front := ((dx*ux + dy*uy) + dz*uz) < 0
	s := -1.0
	if front {
		s = 1.0
	}
	p.nx, p.ny, p.nz = ux*s, uy*s, uz*s
	p.front = front
}

func pickLight(cdf []float64, lo, hi int, target float64) int {
	for lo < hi-1 {
		mid := (lo + hi) / 2
		if cdf[mid-1] > target {
			hi = mid
		} else {
			lo = mid
		}
	}
	return lo
}

func (sc *Scene) directLight(p *Path, ss uint32, base, mi int) {
	j := pickLight(sc.cdf, 0, sc.nl, rnd(ss, base+2)*sc.larea)
	su, u2 := math.Sqrt(rnd(ss, base+3)), rnd(ss, base+4)
	ba, bb := su*(1.0-u2), su*u2
	l := sc.lights[14*j : 14*j+14]
	qx, qy, qz := (l[0]+ba*l[3])+bb*l[6], (l[1]+ba*l[4])+bb*l[7], (l[2]+ba*l[5])+bb*l[8]
	wx, wy, wz := qx-p.px, qy-p.py, qz-p.pz
	d2 := (wx*wx + wy*wy) + wz*wz
	dist := math.Sqrt(d2)
	inv := 1.0 / dist
	ux, uy, uz := wx*inv, wy*inv, wz*inv
	nx, ny, nz := p.nx, p.ny, p.nz
	cs := (nx*ux + ny*uy) + nz*uz
	cl := 0.0 - ((l[9]*ux + l[10]*uy) + l[11]*uz)
	eps := sc.eps
	if !(cs > 0 && cl > 0 && dist > 4.0*eps) {
		return
	}
	sh := Ray{p.px + nx*eps, p.py + ny*eps, p.pz + nz*eps, ux, uy, uz, 0, dist - 2.0*eps}
	if traceAny(sc.b, &sh) {
		return
	}
	g := (((cs * cl) / d2) * sc.larea) * 0.3183098861837907
	am, lm := &mats[mi], &mats[int(l[13])]
	p.addRad((am.r*lm.er)*g, (am.g*lm.eg)*g, (am.b*lm.eb)*g)
}

func diskAttempt(ss uint32, base int) int {
	for i := 0; i < 16; i++ {
		x, y := 2.0*rnd(ss, base+2*i)-1.0, 2.0*rnd(ss, base+2*i+1)-1.0
		if x*x+y*y < 1.0 {
			return i
		}
	}
	return -1
}

func ballAttempt(ss uint32, base int) int {
	for i := 0; i < 16; i++ {
		x, y, z := 2.0*rnd(ss, base+3*i)-1.0, 2.0*rnd(ss, base+3*i+1)-1.0, 2.0*rnd(ss, base+3*i+2)-1.0
		if (x*x+y*y)+z*z < 1.0 {
			return i
		}
	}
	return -1
}

func (sc *Scene) lambert(p *Path, ss uint32, base, mi int) {
	if sc.nl > 0 {
		sc.directLight(p, ss, base, mi)
	}
	k := diskAttempt(ss, base+5)
	x, y := 0.0, 0.0
	if k >= 0 {
		x = 2.0*rnd(ss, (base+5)+2*k) - 1.0
		y = 2.0*rnd(ss, (base+5)+(2*k+1)) - 1.0
	}
	zz := (1.0 - x*x) - y*y
	if !(zz > 0) {
		zz = 0
	}
	z := math.Sqrt(zz)
	nx, ny, nz := p.nx, p.ny, p.nz
	sg := 1.0
	if nz < 0 {
		sg = -1.0
	}
	a := -1.0 / (sg + nz)
	bq := (nx * ny) * a
	t1x, t1y, t1z := 1.0+((sg*nx)*nx)*a, sg*bq, (0.0-sg)*nx
	t2x, t2y, t2z := bq, sg+(ny*ny)*a, 0.0-ny
	dx, dy, dz := (x*t1x+y*t2x)+z*nx, (x*t1y+y*t2y)+z*ny, (x*t1z+y*t2z)+z*nz
	eps := sc.eps
	m := &mats[mi]
	p.setRay(p.px+nx*eps, p.py+ny*eps, p.pz+nz*eps, dx, dy, dz)
	p.tr, p.tg, p.tb = p.tr*m.r, p.tg*m.g, p.tb*m.b
	p.spec = false
}

func (sc *Scene) metal(p *Path, ss uint32, base, mi int) {
	dx, dy, dz := p.ray.dx, p.ray.dy, p.ray.dz
	nx, ny, nz := p.nx, p.ny, p.nz
	dn := 2.0 * ((dx*nx + dy*ny) + dz*nz)
	m := &mats[mi]
	rough := m.rough
	k := ballAttempt(ss, base+5)
	qx, qy, qz := 0.0, 0.0, 0.0
	if k >= 0 {
		qx = 2.0*rnd(ss, (base+5)+3*k) - 1.0
		qy = 2.0*rnd(ss, (base+5)+(3*k+1)) - 1.0
		qz = 2.0*rnd(ss, (base+5)+(3*k+2)) - 1.0
	}
	rx, ry, rz := (dx-dn*nx)+rough*qx, (dy-dn*ny)+rough*qy, (dz-dn*nz)+rough*qz
	l := math.Sqrt((rx*rx + ry*ry) + rz*rz)
	inv := 0.0
	if l > 0 {
		inv = 1.0 / l
	}
	ux, uy, uz := rx*inv, ry*inv, rz*inv
	if !(((ux*nx + uy*ny) + uz*nz) > 0) {
		p.alive = false
		return
	}
	eps := sc.eps
	p.setRay(p.px+nx*eps, p.py+ny*eps, p.pz+nz*eps, ux, uy, uz)
	p.tr, p.tg, p.tb = p.tr*m.r, p.tg*m.g, p.tb*m.b
}

func (sc *Scene) dielectric(p *Path, ss uint32, base, mi int) {
	dx, dy, dz := p.ray.dx, p.ray.dy, p.ray.dz
	nx, ny, nz := p.nx, p.ny, p.nz
	m := &mats[mi]
	ior := m.ior
	eta := ior
	if p.front {
		eta = 1.0 / ior
	}
	c := 0.0 - ((dx*nx + dy*ny) + dz*nz)
	if c > 1.0 {
		c = 1.0
	}
	sin2 := 1.0 - c*c
	r0a := (1.0 - ior) / (1.0 + ior)
	r0 := r0a * r0a
	mm := 1.0 - c
	m5 := (((mm * mm) * mm) * mm) * mm
	schlick := r0 + (1.0-r0)*m5
	reflect := (eta*eta)*sin2 > 1.0 || rnd(ss, base+2) < schlick
	eps := sc.eps
	sgn := 0.0 - eps
	if reflect {
		sgn = eps
	}
	ox, oy, oz := p.px+nx*sgn, p.py+ny*sgn, p.pz+nz*sgn
	tr, tg, tb := p.tr*m.r, p.tg*m.g, p.tb*m.b
	if reflect {
		d2 := 2.0 * (0.0 - c)
		p.setRay(ox, oy, oz, dx-d2*nx, dy-d2*ny, dz-d2*nz)
	} else {
		px, py, pz := eta*(dx+c*nx), eta*(dy+c*ny), eta*(dz+c*nz)
		k0 := 1.0 - ((px*px + py*py) + pz*pz)
		if k0 < 0 {
			k0 = 0.0 - k0
		}
		k := 0.0 - math.Sqrt(k0)
		p.setRay(ox, oy, oz, px+k*nx, py+k*ny, pz+k*nz)
	}
	p.tr, p.tg, p.tb = tr, tg, tb
}

func roulette(p *Path, ss uint32, base, depth int) {
	if depth < 3 {
		return
	}
	tr, tg, tb := p.tr, p.tg, p.tb
	m := tg
	if tr > tg {
		m = tr
	}
	if !(m > tb) {
		m = tb
	}
	pr := m
	if m > 0.95 {
		pr = 0.95
	} else if m < 0.05 {
		pr = 0.05
	}
	if !(rnd(ss, base+63) < pr) {
		p.alive = false
		return
	}
	p.tr, p.tg, p.tb = tr/pr, tg/pr, tb/pr
}

func (sc *Scene) pathTrace(p *Path, ss uint32) {
	for depth := 0; depth < sc.maxd; depth++ {
		k, t := traceClosest(sc.b, &p.ray)
		if k < 0 {
			return
		}
		p.setHit(sc.b.tv, k, t)
		mi := sc.tmat[k]
		m := &mats[mi]
		base := depth * 64
		if m.kind == 3 {
			if p.spec && p.front {
				p.addRad(m.er, m.eg, m.eb)
			}
			return
		}
		switch m.kind {
		case 0:
			sc.lambert(p, ss, base, mi)
		case 1:
			sc.metal(p, ss, base, mi)
		default:
			sc.dielectric(p, ss, base, mi)
		}
		if p.alive {
			roulette(p, ss, base, depth)
		}
		if !p.alive {
			return
		}
	}
}

func tonemapByte(c float64) byte {
	x := c * 1.0
	if !(x > 0) {
		return 0
	}
	if x > 1e100 {
		return 255
	}
	y := (x * (2.51*x + 0.03)) / (x*(2.43*x+0.59) + 0.14)
	yc := y
	if y > 1.0 {
		yc = 1.0
	} else if !(y > 0) {
		yc = 0
	}
	return byte(int(math.Sqrt(yc)*255.0 + 0.5))
}

func (sc *Scene) renderRow(y int) {
	inv := 1.0 / float64(sc.spp)
	cam := &sc.cam
	for x := 0; x < sc.w; x++ {
		var sr, sg, sb float64
		for s := 0; s < sc.spp; s++ {
			ss := hash32(uint64(y*sc.w+x)*2654435761 + uint64(s)*2246822519 + uint64(sc.seed))
			fu := (float64(x) + rnd(ss, 0)) / float64(sc.w)
			fv := (float64(sc.h-y) - rnd(ss, 1)) / float64(sc.h)
			ox, oy, oz := cam[0], cam[1], cam[2]
			dx := (cam[3] + fu*cam[6]) + fv*cam[9]
			dy := (cam[4] + fu*cam[7]) + fv*cam[10]
			dz := (cam[5] + fu*cam[8]) + fv*cam[11]
			inr := 1.0 / math.Sqrt((dx*dx+dy*dy)+dz*dz)
			p := Path{tr: 1, tg: 1, tb: 1, spec: true, alive: true}
			p.setRay(ox, oy, oz, dx*inr, dy*inr, dz*inr)
			sc.pathTrace(&p, ss)
			sr = sr + clampSample(p.lr)
			sg = sg + clampSample(p.lg)
			sb = sb + clampSample(p.lb)
		}
		o := sc.out[4*(y*sc.w+x):]
		o[0], o[1], o[2], o[3] = tonemapByte(sr*inv), tonemapByte(sg*inv), tonemapByte(sb*inv), 255
	}
}

func clampSample(v float64) float64 {
	if !(v > 0.0) {
		return 0.0
	}
	if v > 10.0 {
		return 10.0
	}
	return v
}

func setupScene(m *Mesh, b *Bvh) *Scene {
	sc := &Scene{b: b, tmat: make([]int, b.nt)}
	for k := 0; k < b.nt; k++ {
		sc.tmat[k] = m.mat[b.ids[k]]
	}
	da := make([]float64, m.nt)
	acc := 0.0
	for k := 0; k < m.nt; k++ {
		p := m.pos[9*k : 9*k+9]
		e1x, e1y, e1z := p[3]-p[0], p[4]-p[1], p[5]-p[2]
		e2x, e2y, e2z := p[6]-p[0], p[7]-p[1], p[8]-p[2]
		nx, ny, nz := e1y*e2z-e1z*e2y, e1z*e2x-e1x*e2z, e1x*e2y-e1y*e2x
		da[k] = math.Sqrt((nx*nx + ny*ny) + nz*nz)
		if mats[m.mat[k]].kind == 3 && da[k] > 0 {
			inv := 1.0 / da[k]
			sc.lights = append(sc.lights, p[0], p[1], p[2], e1x, e1y, e1z, e2x, e2y, e2z,
				(e1y*e2z-e1z*e2y)*inv, (e1z*e2x-e1x*e2z)*inv, (e1x*e2y-e1y*e2x)*inv, 0.5*da[k], float64(m.mat[k]))
			acc = acc + 0.5*da[k]
			sc.cdf = append(sc.cdf, acc)
			sc.nl++
		}
	}
	sc.larea = acc
	bb := [6]float64{m.pos[0], m.pos[1], m.pos[2], m.pos[0], m.pos[1], m.pos[2]}
	for i := 0; i < 3*m.nt; i++ {
		v := m.pos[3*i : 3*i+3]
		for a := 0; a < 3; a++ {
			if v[a] < bb[a] {
				bb[a] = v[a]
			}
			if v[a] > bb[3+a] {
				bb[3+a] = v[a]
			}
		}
	}
	ext := ((bb[3] - bb[0]) + (bb[4] - bb[1])) + (bb[5] - bb[2])
	sc.eps = 1e-4
	if ext > 0 {
		sc.eps = ext * 1e-4
	}
	return sc
}

func fnv1a(p []byte) uint64 {
	h := uint64(14695981039346656037)
	for _, c := range p {
		h = (h ^ uint64(c)) * 1099511628211
	}
	return h
}

func ms(d time.Duration) float64 { return float64(d.Nanoseconds()) / 1e6 }

func main() {
	a := os.Args
	if len(a) >= 4 && a[1] == "build" {
		m, ok := loadSTL(a[2])
		if !ok {
			os.Exit(2)
		}
		rounds, _ := strconv.Atoi(a[3])
		if rounds < 1 {
			rounds = 1
		}
		best := math.Inf(1)
		var b *Bvh
		for r := 0; r < rounds; r++ {
			t0 := time.Now()
			b = bvhBuild(m)
			if dt := ms(time.Since(t0)); dt < best {
				best = dt
			}
		}
		fmt.Printf("RESULT arm=go build_ms=%.3f nodes=%d leaves=%d depth=%d sah=%.6f sah_bits=%016x\n", best, b.nodes, b.leaves,
			b.depth, b.sah, math.Float64bits(b.sah))
		return
	}
	if len(a) >= 9 && a[1] == "render" {
		m, ok := loadSTL(a[2])
		if !ok {
			os.Exit(2)
		}
		w, _ := strconv.Atoi(a[4])
		h, _ := strconv.Atoi(a[5])
		spp, _ := strconv.Atoi(a[6])
		depth, _ := strconv.Atoi(a[7])
		threads, _ := strconv.Atoi(a[8])
		if threads < 1 {
			threads = 1
		}
		runtime.GOMAXPROCS(threads)
		t0 := time.Now()
		b := bvhBuild(m)
		buildMs := ms(time.Since(t0))
		sc := setupScene(m, b)
		sc.w, sc.h, sc.spp, sc.maxd, sc.seed = w, h, spp, depth, 7
		sc.cam = camera(float64(w) / float64(h))
		sc.out = make([]byte, 4*w*h)
		t2 := time.Now()
		if threads <= 1 {
			for y := 0; y < h; y++ {
				sc.renderRow(y)
			}
		} else {
			var next int64 = -1
			var wg sync.WaitGroup
			for i := 0; i < threads; i++ {
				wg.Add(1)
				go func() {
					defer wg.Done()
					for {
						y := int(atomic.AddInt64(&next, 1))
						if y >= h {
							return
						}
						sc.renderRow(y)
					}
				}()
			}
			wg.Wait()
		}
		renderMs := ms(time.Since(t2))
		_ = os.WriteFile(a[3], sc.out, 0o644)
		fmt.Printf("RESULT arm=go threads=%d build_ms=%.3f render_ms=%.3f fnv=%016x\n", threads, buildMs, renderMs, fnv1a(sc.out))
		return
	}
	fmt.Fprintln(os.Stderr, "usage: raytrace_go build <mesh.stl> <rounds> | render <scene.stl> <out.rgba> <w> <h> <spp> <depth> <threads>")
	os.Exit(2)
}
