package main

import (
	"fmt"
	"math"
	"math/bits"
	"os"
	"sort"
	"strconv"
	"sync"
	"time"
)

const (
	pi       = 3.141592653589793
	invSqrt2 = 0.7071067811865476
)

func q6(x float64) int64 {
	if x < 0 {
		return int64(x*1.0e6 - 0.5)
	}
	return int64(x*1.0e6 + 0.5)
}

func prngStep(s uint32) uint32 { return s + 2654435769 }

func mix32(a uint32) uint32 {
	a = (a ^ (a >> 16)) * 2246822519
	a = (a ^ (a >> 13)) * 3266489917
	return a ^ (a >> 16)
}

type gate struct {
	kind   int
	q0, q1 int
	a0     float64
}

func buildSvCircuit() []gate {
	n := 18
	gs := make([]gate, 0, 256)
	for q := 0; q < n; q++ {
		gs = append(gs, gate{1, q, 0, 0.13 * float64(q+1)})
	}
	for q := 0; q < n-1; q++ {
		gs = append(gs, gate{3, q, q + 1, 0})
	}
	gs = append(gs, gate{2, 0, 0, 0.37})
	for j := n - 1; j >= 0; j-- {
		gs = append(gs, gate{0, j, 0, 0})
		ang := 0.5 * pi
		for k := j - 1; k >= 0; k-- {
			gs = append(gs, gate{4, k, j, ang})
			ang *= 0.5
		}
	}
	for j := 0; j < n/2; j++ {
		gs = append(gs, gate{5, j, n - 1 - j, 0})
	}
	for q := 0; q < n; q++ {
		gs = append(gs, gate{2, q, 0, 0.07 * float64(q+1)})
	}
	for q := 0; q < n; q++ {
		gs = append(gs, gate{3, q, (q + 1) % n, 0})
	}
	return gs
}

func svExecRange(re, im []float64, localN, blkID int, gs []gate) {
	dim := len(re)
	for _, g := range gs {
		switch g.kind {
		case 0: // H
			s := 1 << g.q0
			step := s << 1
			for base := 0; base < dim; base += step {
				for i0 := base; i0 < base+s; i0++ {
					i1 := i0 + s
					ar, br, ai, bi := re[i0], re[i1], im[i0], im[i1]
					re[i0], re[i1] = (ar+br)*invSqrt2, (ar-br)*invSqrt2
					im[i0], im[i1] = (ai+bi)*invSqrt2, (ai-bi)*invSqrt2
				}
			}
		case 1: // Ry
			c, sn := math.Cos(0.5*g.a0), math.Sin(0.5*g.a0)
			s := 1 << g.q0
			step := s << 1
			for base := 0; base < dim; base += step {
				for i0 := base; i0 < base+s; i0++ {
					i1 := i0 + s
					ar, br, ai, bi := re[i0], re[i1], im[i0], im[i1]
					re[i0], re[i1] = c*ar-sn*br, sn*ar+c*br
					im[i0], im[i1] = c*ai-sn*bi, sn*ai+c*bi
				}
			}
		case 2: // Rz
			c, sn := math.Cos(0.5*g.a0), math.Sin(0.5*g.a0)
			if g.q0 >= localN {
				ss := -sn
				if ((blkID >> (g.q0 - localN)) & 1) != 0 {
					ss = sn
				}
				for i := 0; i < dim; i++ {
					r0, x0 := re[i], im[i]
					re[i], im[i] = c*r0-ss*x0, ss*r0+c*x0
				}
			} else {
				s := 1 << g.q0
				step := s << 1
				for base := 0; base < dim; base += step {
					for i0 := base; i0 < base+s; i0++ {
						i1 := i0 + s
						r0, x0, r1, x1 := re[i0], im[i0], re[i1], im[i1]
						re[i0], im[i0] = c*r0+sn*x0, c*x0-sn*r0
						re[i1], im[i1] = c*r1-sn*x1, sn*r1+c*x1
					}
				}
			}
		case 3: // CNOT
			if g.q0 >= localN {
				if ((blkID >> (g.q0 - localN)) & 1) != 0 {
					s := 1 << g.q1
					step := s << 1
					for base := 0; base < dim; base += step {
						for i0 := base; i0 < base+s; i0++ {
							i1 := i0 + s
							re[i0], re[i1] = re[i1], re[i0]
							im[i0], im[i1] = im[i1], im[i0]
						}
					}
				}
			} else {
				hi, lo := g.q0, g.q1
				if g.q1 > g.q0 {
					hi, lo = g.q1, g.q0
				}
				shi, slo, st := 1<<hi, 1<<lo, 1<<g.q1
				offHi, offLo := 0, 0
				if g.q0 == hi {
					offHi = shi
				} else {
					offLo = slo
				}
				for bhi := offHi; bhi < dim; bhi += shi << 1 {
					for blo := bhi + offLo; blo < bhi+shi; blo += slo << 1 {
						for i := blo; i < blo+slo; i++ {
							j := i + st
							re[i], re[j] = re[j], re[i]
							im[i], im[j] = im[j], im[i]
						}
					}
				}
			}
		case 4: // CP
			c, sn := math.Cos(g.a0), math.Sin(g.a0)
			if g.q0 >= localN && g.q1 >= localN {
				if (((blkID >> (g.q0 - localN)) & 1) != 0) && (((blkID >> (g.q1 - localN)) & 1) != 0) {
					for i := 0; i < dim; i++ {
						r0, x0 := re[i], im[i]
						re[i], im[i] = c*r0-sn*x0, sn*r0+c*x0
					}
				}
			} else if g.q0 >= localN || g.q1 >= localN {
				hiq, loq := g.q0, g.q1
				if g.q1 >= localN {
					hiq, loq = g.q1, g.q0
				}
				if ((blkID >> (hiq - localN)) & 1) != 0 {
					s := 1 << loq
					step := s << 1
					for base := 0; base < dim; base += step {
						for i := base + s; i < base+step; i++ {
							r0, x0 := re[i], im[i]
							re[i], im[i] = c*r0-sn*x0, sn*r0+c*x0
						}
					}
				}
			} else {
				hi, lo := g.q0, g.q1
				if g.q1 > g.q0 {
					hi, lo = g.q1, g.q0
				}
				shi, slo := 1<<hi, 1<<lo
				for bhi := shi; bhi < dim; bhi += shi << 1 {
					for blo := bhi + slo; blo < bhi+shi; blo += slo << 1 {
						for i := blo; i < blo+slo; i++ {
							r0, x0 := re[i], im[i]
							re[i], im[i] = c*r0-sn*x0, sn*r0+c*x0
						}
					}
				}
			}
		case 5: // SWAP
			hi, lo := g.q0, g.q1
			if g.q1 > g.q0 {
				hi, lo = g.q1, g.q0
			}
			shi, slo := 1<<hi, 1<<lo
			delta := shi - slo
			for bhi := 0; bhi < dim; bhi += shi << 1 {
				for blo := bhi + slo; blo < bhi+shi; blo += slo << 1 {
					for i := blo; i < blo+slo; i++ {
						j := i + delta
						re[i], re[j] = re[j], re[i]
						im[i], im[j] = im[j], im[i]
					}
				}
			}
		}
	}
}

func gateBlockLocal(g gate, localN int) bool {
	if g.kind == 2 || g.kind == 4 {
		return true
	}
	if g.kind == 0 || g.kind == 1 {
		return g.q0 < localN
	}
	if g.kind == 3 {
		return g.q1 < localN
	}
	return g.q0 < localN && g.q1 < localN
}

func svRunPar8(re, im []float64, n int, gs []gate) {
	dim := 1 << n
	localN := n - 3
	blk := dim >> 3
	var bre, bim, tre, tim [8][]float64
	for b := 0; b < 8; b++ {
		bre[b] = make([]float64, blk)
		bim[b] = make([]float64, blk)
		tre[b] = make([]float64, blk)
		tim[b] = make([]float64, blk)
		copy(bre[b], re[b*blk:(b+1)*blk])
		copy(bim[b], im[b*blk:(b+1)*blk])
	}
	gi := 0
	for gi < len(gs) {
		runEnd := gi
		for runEnd < len(gs) && gateBlockLocal(gs[runEnd], localN) {
			runEnd++
		}
		var wg sync.WaitGroup
		if runEnd > gi {
			slice := gs[gi:runEnd]
			for b := 0; b < 8; b++ {
				wg.Add(1)
				go func(bid int) {
					defer wg.Done()
					svExecRange(bre[bid], bim[bid], localN, bid, slice)
				}(b)
			}
			wg.Wait()
			gi = runEnd
		} else {
			g := gs[gi]
			for b := 0; b < 8; b++ {
				wg.Add(1)
				go func(bid int) {
					defer wg.Done()
					ore, oim := tre[bid], tim[bid]
					switch g.kind {
					case 0, 1:
						hiBit := 1 << (g.q0 - localN)
						hi := (bid & hiBit) != 0
						b0, b1 := bid&^hiBit, bid|hiBit
						r0, x0, r1, x1 := bre[b0], bim[b0], bre[b1], bim[b1]
						if g.kind == 0 {
							if !hi {
								for i := 0; i < blk; i++ {
									ore[i], oim[i] = (r0[i]+r1[i])*invSqrt2, (x0[i]+x1[i])*invSqrt2
								}
							} else {
								for i := 0; i < blk; i++ {
									ore[i], oim[i] = (r0[i]-r1[i])*invSqrt2, (x0[i]-x1[i])*invSqrt2
								}
							}
						} else {
							c, sn := math.Cos(0.5*g.a0), math.Sin(0.5*g.a0)
							ca, cb := c, -sn
							if hi {
								ca, cb = sn, c
							}
							for i := 0; i < blk; i++ {
								ore[i], oim[i] = ca*r0[i]+cb*r1[i], ca*x0[i]+cb*x1[i]
							}
						}
					case 3:
						part := bid ^ (1 << (g.q1 - localN))
						if g.q0 >= localN {
							src := bid
							if ((bid >> (g.q0 - localN)) & 1) != 0 {
								src = part
							}
							copy(ore, bre[src])
							copy(oim, bim[src])
						} else {
							cm := 1 << g.q0
							sr, si, pr, pi := bre[bid], bim[bid], bre[part], bim[part]
							for i := 0; i < blk; i++ {
								if (i & cm) != 0 {
									ore[i], oim[i] = pr[i], pi[i]
								} else {
									ore[i], oim[i] = sr[i], si[i]
								}
							}
						}
					case 5:
						if g.q0 >= localN && g.q1 >= localN {
							b0, b1 := (bid>>(g.q0-localN))&1, (bid>>(g.q1-localN))&1
							src := bid
							if b0 != b1 {
								src = bid ^ (1 << (g.q0 - localN)) ^ (1 << (g.q1 - localN))
							}
							copy(ore, bre[src])
							copy(oim, bim[src])
						} else {
							hiq, loq := g.q0, g.q1
							if g.q1 >= localN {
								hiq, loq = g.q1, g.q0
							}
							part := bid ^ (1 << (hiq - localN))
							hiOn := ((bid >> (hiq - localN)) & 1) != 0
							lbit := 1 << loq
							sr, si, pr, pi := bre[bid], bim[bid], bre[part], bim[part]
							for i := 0; i < blk; i++ {
								lon := (i & lbit) != 0
								if !hiOn && lon {
									ore[i], oim[i] = pr[i-lbit], pi[i-lbit]
								} else if hiOn && !lon {
									ore[i], oim[i] = pr[i+lbit], pi[i+lbit]
								} else {
									ore[i], oim[i] = sr[i], si[i]
								}
							}
						}
					}
				}(b)
			}
			wg.Wait()
			bre, tre = tre, bre
			bim, tim = tim, bim
			gi++
		}
	}
	for b := 0; b < 8; b++ {
		copy(re[b*blk:(b+1)*blk], bre[b])
		copy(im[b*blk:(b+1)*blk], bim[b])
	}
}

func runSvBench(wl string, par bool, reps int) {
	n := 18
	dim := 1 << n
	gs := buildSvCircuit()
	re := make([]float64, dim)
	im := make([]float64, dim)
	re[0] = 1.0
	if par {
		svRunPar8(re, im, n, gs)
	} else {
		svExecRange(re, im, n, 0, gs)
	}
	ts := make([]int64, reps)
	var n2, sr, si, plo float64
	for rep := 0; rep < reps; rep++ {
		clear(re)
		clear(im)
		re[0] = 1.0
		t0 := time.Now()
		if par {
			svRunPar8(re, im, n, gs)
		} else {
			svExecRange(re, im, n, 0, gs)
		}
		ts[rep] = time.Since(t0).Nanoseconds()
		if rep == 0 {
			for i := 0; i < dim; i++ {
				p := re[i]*re[i] + im[i]*im[i]
				n2 += p
				sr += re[i] * float64((i%7)-3)
				si += im[i] * float64((i%11)-5)
				if i < 4096 {
					plo += p
				}
			}
		}
	}
	sort.Slice(ts, func(i, j int) bool { return ts[i] < ts[j] })
	fmt.Printf("RESULT %s %.6f %d:%d:%d:%d\n", wl, float64(ts[reps/2])/1.0e6, q6(n2), q6(sr), q6(si), q6(plo))
}

func prefixXor64(zw uint64) uint64 {
	p := zw << 1
	p ^= p << 1
	p ^= p << 2
	p ^= p << 4
	p ^= p << 8
	p ^= p << 16
	p ^= p << 32
	return p
}

type cliffOp struct{ kind, q0, q1 int }

func runStabOnce(ops []cliffOp, n int, seed uint32, outs []uint32) {
	hw := n / 64
	rw := hw * 2
	xc := make([]uint64, n*rw)
	zc := make([]uint64, n*rw)
	rv := make([]uint64, rw)
	cXY := make([]int, 0, n)
	cX := make([]int, 0, n)
	cZ := make([]int, 0, n)
	for q := 0; q < n; q++ {
		xc[q*rw+(q>>6)] = 1 << (q & 63)
		zc[q*rw+hw+(q>>6)] = 1 << (q & 63)
	}
	outIdx := 0
	rng := seed
	for _, op := range ops {
		switch op.kind {
		case 0:
			b := op.q0 * rw
			for w := 0; w < rw; w++ {
				xv, zv := xc[b+w], zc[b+w]
				rv[w] ^= xv & zv
				xc[b+w], zc[b+w] = zv, xv
			}
		case 1:
			b := op.q0 * rw
			for w := 0; w < rw; w++ {
				xv, zv := xc[b+w], zc[b+w]
				rv[w] ^= xv & zv
				zc[b+w] = zv ^ xv
			}
		case 2:
			ba, bb := op.q0*rw, op.q1*rw
			for w := 0; w < rw; w++ {
				a, b, c, d := xc[ba+w], zc[ba+w], xc[bb+w], zc[bb+w]
				rv[w] ^= a & d & ^(c ^ b)
				xc[bb+w], zc[ba+w] = c^a, b^d
			}
		default:
			ba := op.q0 * rw
			kw, pb := -1, 0
			for w := 0; w < hw; w++ {
				if xc[ba+hw+w] != 0 {
					kw = w
					pb = bits.TrailingZeros64(xc[ba+hw+w])
					break
				}
			}
			if kw < 0 {
				rpar, cpar, ycnt := 0, 0, 0
				for w := 0; w < hw; w++ {
					rpar ^= bits.OnesCount64(xc[ba+w]&rv[hw+w]) & 1
				}
				for j := 0; j < n; j++ {
					zpref := 0
					bj := j*rw + hw
					for w := 0; w < hw; w++ {
						sw := xc[ba+w]
						if sw == 0 {
							continue
						}
						xw, zw := sw&xc[bj+w], sw&zc[bj+w]
						ycnt += bits.OnesCount64(xw & zw)
						xp := bits.OnesCount64(xw) & 1
						zp := bits.OnesCount64(zw) & 1
						if zpref != 0 {
							cpar ^= xp
						}
						cpar ^= bits.OnesCount64(prefixXor64(zw)&xw) & 1
						zpref ^= zp
					}
				}
				outs[outIdx] = uint32((rpar ^ cpar ^ (ycnt >> 1)) & 1)
				outIdx++
			} else {
				pbit := uint64(1) << pb
				cXY, cX, cZ = cXY[:0], cX[:0], cZ[:0]
				for j := 0; j < n; j++ {
					bj := j * rw
					xp := (xc[bj+hw+kw] >> pb) & 1
					zp := (zc[bj+hw+kw] >> pb) & 1
					if xp != 0 && zp != 0 {
						cXY = append(cXY, bj)
					} else if xp != 0 {
						cX = append(cX, bj)
					} else if zp != 0 {
						cZ = append(cZ, bj)
					}
				}
				rp := (rv[hw+kw] >> pb) & 1
				var rpm uint64
				if rp != 0 {
					rpm = ^uint64(0)
				}
				for w := 0; w < rw; w++ {
					mw := xc[ba+w]
					if w == kw || w == hw+kw {
						mw &^= pbit
					}
					if mw == 0 {
						continue
					}
					var lv, hv uint64
					for _, bj := range cXY {
						ix := bj + w
						xi, zi := xc[ix], zc[ix]
						pos, neg := ^xi&zi, xi&^zi
						hv ^= (lv & pos) ^ (^lv & neg)
						lv ^= pos | neg
						xc[ix], zc[ix] = xi^mw, zi^mw
					}
					for _, bj := range cX {
						ix := bj + w
						xi, zi := xc[ix], zc[ix]
						pos, neg := xi&zi, ^xi&zi
						hv ^= (lv & pos) ^ (^lv & neg)
						lv ^= pos | neg
						xc[ix] = xi ^ mw
					}
					for _, bj := range cZ {
						ix := bj + w
						xi, zi := xc[ix], zc[ix]
						pos, neg := xi&^zi, xi&zi
						hv ^= (lv & pos) ^ (^lv & neg)
						lv ^= pos | neg
						zc[ix] = zi ^ mw
					}
					rv[w] ^= mw & (hv ^ rpm)
				}
				rng = prngStep(rng)
				outcome := mix32(rng) & 1
				rv[kw] &^= pbit
				if rp != 0 {
					rv[kw] |= pbit
				}
				rv[hw+kw] &^= pbit
				if outcome != 0 {
					rv[hw+kw] |= pbit
				}
				for j := 0; j < n; j++ {
					bj := j * rw
					sx, sz := xc[bj+hw+kw]&pbit, zc[bj+hw+kw]&pbit
					xc[bj+kw] = (xc[bj+kw] &^ pbit) | sx
					xc[bj+hw+kw] &^= pbit
					zc[bj+kw] = (zc[bj+kw] &^ pbit) | sz
					if j == op.q0 {
						zc[bj+hw+kw] |= pbit
					} else {
						zc[bj+hw+kw] &^= pbit
					}
				}
				outs[outIdx] = outcome
				outIdx++
			}
		}
	}
}

func runStabBench(reps int) {
	n, ng := 512, 5000
	ops := make([]cliffOp, ng+n)
	rng := uint32(20261206)
	for i := 0; i < ng; i++ {
		r1 := prngStep(rng)
		m1 := mix32(r1)
		r2 := prngStep(r1)
		m2 := mix32(r2)
		r3 := prngStep(r2)
		m3 := mix32(r3)
		k := int(m1 % 3)
		q0 := int(m2 % uint32(n))
		q10 := int(m3 % uint32(n-1))
		q1 := q10
		if q10 >= q0 {
			q1 = q10 + 1
		}
		ops[i] = cliffOp{k, q0, q1}
		rng = r3
	}
	for q := 0; q < n; q++ {
		ops[ng+q] = cliffOp{3, q, 0}
	}
	outs := make([]uint32, n)
	runStabOnce(ops, n, 1234567, outs)
	ts := make([]int64, reps)
	var h uint32 = 2166136261
	var ones uint32
	for rep := 0; rep < reps; rep++ {
		t0 := time.Now()
		runStabOnce(ops, n, 1234567, outs)
		ts[rep] = time.Since(t0).Nanoseconds()
		if rep == 0 {
			for _, b := range outs {
				h = (h ^ b) * 16777619
				ones += b
			}
		}
	}
	sort.Slice(ts, func(i, j int) bool { return ts[i] < ts[j] })
	fmt.Printf("RESULT stab_512 %.6f %d:%d\n", float64(ts[reps/2])/1.0e6, ones, h)
}

func dmApply1q(re, im []float64, d, q int, u00r, u00i, u01r, u01i, u10r, u10i, u11r, u11i float64) {
	s := 1 << q
	step := s << 1
	for base := 0; base < d; base += step {
		for j := 0; j < s; j++ {
			o0, o1 := (base+j)*d, (base+j+s)*d
			for c := 0; c < d; c++ {
				i0, i1 := o0+c, o1+c
				r0, x0, r1, x1 := re[i0], im[i0], re[i1], im[i1]
				re[i0] = (u00r*r0 - u00i*x0) + (u01r*r1 - u01i*x1)
				im[i0] = (u00r*x0 + u00i*r0) + (u01r*x1 + u01i*r1)
				re[i1] = (u10r*r0 - u10i*x0) + (u11r*r1 - u11i*x1)
				im[i1] = (u10r*x0 + u10i*r0) + (u11r*x1 + u11i*r1)
			}
		}
	}
	u00i, u01i, u10i, u11i = -u00i, -u01i, -u10i, -u11i
	for r := 0; r < d; r++ {
		rd := r * d
		for base := 0; base < d; base += step {
			for j := 0; j < s; j++ {
				i0, i1 := rd+base+j, rd+base+j+s
				r0, x0, r1, x1 := re[i0], im[i0], re[i1], im[i1]
				re[i0] = (u00r*r0 - u00i*x0) + (u01r*r1 - u01i*x1)
				im[i0] = (u00r*x0 + u00i*r0) + (u01r*x1 + u01i*r1)
				re[i1] = (u10r*r0 - u10i*x0) + (u11r*r1 - u11i*x1)
				im[i1] = (u10r*x0 + u10i*r0) + (u11r*x1 + u11i*r1)
			}
		}
	}
}

func dmApplyCnot(re, im []float64, d, ctrl, targ int) {
	cb, tb := 1<<ctrl, 1<<targ
	for i := 0; i < d; i++ {
		if (i&cb) != 0 && (i&tb) == 0 {
			o0, o1 := i*d, (i^tb)*d
			for c := 0; c < d; c++ {
				re[o0+c], re[o1+c] = re[o1+c], re[o0+c]
				im[o0+c], im[o1+c] = im[o1+c], im[o0+c]
			}
		}
	}
	for i := 0; i < d; i++ {
		if (i&cb) != 0 && (i&tb) == 0 {
			j := i ^ tb
			for r := 0; r < d; r++ {
				rd := r * d
				re[rd+i], re[rd+j] = re[rd+j], re[rd+i]
				im[rd+i], im[rd+j] = im[rd+j], im[rd+i]
			}
		}
	}
}

func dmApplyDepol(re, im []float64, d, q int, p float64) {
	s, step := 1<<q, 2<<q
	a, b, f := 1.0-0.5*p, 0.5*p, 1.0-p
	for rb := 0; rb < d; rb += step {
		for rj := 0; rj < s; rj++ {
			r0d, r1d := (rb+rj)*d, (rb+rj+s)*d
			for cb := 0; cb < d; cb += step {
				for cj := 0; cj < s; cj++ {
					c0, c1 := cb+cj, cb+cj+s
					i00, i01, i10, i11 := r0d+c0, r0d+c1, r1d+c0, r1d+c1
					r00, r11 := re[i00], re[i11]
					re[i00], re[i11] = a*r00+b*r11, b*r00+a*r11
					re[i01] *= f
					re[i10] *= f
					x00, x11 := im[i00], im[i11]
					im[i00], im[i11] = a*x00+b*x11, b*x00+a*x11
					im[i01] *= f
					im[i10] *= f
				}
			}
		}
	}
}

func dmApplyAmpDamp(re, im []float64, d, q int, g float64) {
	s, step := 1<<q, 2<<q
	om, sg := 1.0-g, math.Sqrt(1.0-g)
	for rb := 0; rb < d; rb += step {
		for rj := 0; rj < s; rj++ {
			r0d, r1d := (rb+rj)*d, (rb+rj+s)*d
			for cb := 0; cb < d; cb += step {
				for cj := 0; cj < s; cj++ {
					c0, c1 := cb+cj, cb+cj+s
					i00, i01, i10, i11 := r0d+c0, r0d+c1, r1d+c0, r1d+c1
					re[i00] += g * re[i11]
					re[i11] *= om
					re[i01] *= sg
					re[i10] *= sg
					im[i00] += g * im[i11]
					im[i11] *= om
					im[i01] *= sg
					im[i10] *= sg
				}
			}
		}
	}
}

func runDmOnce(re, im []float64) {
	clear(re)
	clear(im)
	re[0] = 1.0
	for l := 0; l < 30; l++ {
		for q := 0; q < 6; q++ {
			th := 0.11*float64(l+1) + 0.17*float64(q)
			c, sn := math.Cos(0.5*th), math.Sin(0.5*th)
			dmApply1q(re, im, 64, q, c, 0, -sn, 0, sn, 0, c, 0)
		}
		for q := 0; q < 6; q++ {
			th := 0.09*float64(l+1) - 0.13*float64(q)
			c, sn := math.Cos(0.5*th), math.Sin(0.5*th)
			dmApply1q(re, im, 64, q, c, -sn, 0, 0, 0, 0, c, sn)
		}
		for q := 0; q < 6; q++ {
			dmApplyCnot(re, im, 64, q, (q+1)%6)
		}
		for q := 0; q < 6; q++ {
			dmApplyDepol(re, im, 64, q, 0.015)
		}
		for q := 0; q < 6; q++ {
			dmApplyAmpDamp(re, im, 64, q, 0.010)
		}
	}
}

func runDmBench(reps int) {
	re := make([]float64, 4096)
	im := make([]float64, 4096)
	runDmOnce(re, im)
	ts := make([]int64, reps)
	var tr, pur, sr, si float64
	for rep := 0; rep < reps; rep++ {
		t0 := time.Now()
		runDmOnce(re, im)
		ts[rep] = time.Since(t0).Nanoseconds()
		if rep == 0 {
			for i := 0; i < 64; i++ {
				tr += re[i*64+i]
			}
			for r := 0; r < 64; r++ {
				for c := 0; c < 64; c++ {
					pur += re[r*64+c]*re[c*64+r] - im[r*64+c]*im[c*64+r]
				}
			}
			for i := 0; i < 4096; i++ {
				sr += re[i] * float64((i%7)-3)
				si += im[i] * float64((i%11)-5)
			}
		}
	}
	sort.Slice(ts, func(i, j int) bool { return ts[i] < ts[j] })
	fmt.Printf("RESULT dm_noisy6 %.6f %d:%d:%d:%d\n", float64(ts[reps/2])/1.0e6, q6(tr), q6(pur), q6(sr), q6(si))
}

func main() {
	if len(os.Args) < 3 {
		os.Exit(2)
	}
	reps, _ := strconv.Atoi(os.Args[2])
	if reps < 1 {
		reps = 1
	}
	switch os.Args[1] {
	case "sv_qft18":
		runSvBench("sv_qft18", false, reps)
	case "sv_qft18_8c":
		runSvBench("sv_qft18_8c", true, reps)
	case "stab_512":
		runStabBench(reps)
	case "dm_noisy6":
		runDmBench(reps)
	default:
		os.Exit(2)
	}
}
