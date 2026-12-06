// Standalone Go arm, with no third-party modules.
package main

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"time"
)

const (
	n              = 1000
	w              = n + 1
	words          = (n + 59) / 60
	mask           = (1 << 60) - 1
	initial uint32 = 2166136261
	neg            = -1000000
)

func mix(h uint32, v int) uint32 { return (h ^ uint32(v)) * 16777619 }

func choose(m, i, d int32) (int, int32) {
	if m >= i && m >= d {
		return 1, m
	}
	if i >= d {
		return 2, i
	}
	return 3, d
}

func smith(q, ref []byte, h uint32, tr []byte) uint32 {
	var m, ins, del [w]int32
	for j := 0; j < w; j++ {
		ins[j], del[j] = neg, neg
	}
	hi, hj, hs, high := 0, 0, 1, int32(0)
	for i, b := range q {
		um, ui, ud := int32(0), int32(neg), int32(neg)
		lm, li, ld := um, ui, ud
		for j, c := range ref {
			md, v := choose(um, ui, ud)
			k := j + 1
			um, ui, ud = m[k], ins[k], del[k]
			gain := int32(-3)
			if b == c {
				gain = 2
			}
			lm = v + gain
			ip, iv := choose(um-5, ui-1, ud-5)
			dp, dv := choose(m[k-1]-5, li-5, ld-1)
			li, ld = iv, dv
			if lm <= 0 {
				lm, md = 0, 0
			}
			m[k], ins[k], del[k] = lm, li, ld
			tr[(i+1)*w+k] = byte(md | ip<<2 | dp<<4)
			st, v := choose(lm, li, ld)
			if v > high {
				hi, hj, hs, high = i+1, k, st, v
			}
		}
	}
	h = mix(mix(mix(h, int(high)), hi), hj)
	cols, count, op := 0, 0, 0
	for {
		p := int(tr[hi*w+hj] >> (2 * (hs - 1)) & 3)
		if p == 0 {
			break
		}
		if hs != 3 {
			hi--
		}
		if hs != 2 {
			hj--
		}
		var c int
		switch {
		case hs == 2:
			c = 73
		case hs == 3:
			c = 68
		case q[hi] == ref[hj]:
			c = 61
		default:
			c = 88
		}
		if count > 0 && c != op {
			h, count = mix(mix(h, count), op), 0
		}
		count++
		cols++
		op, hs = c, p
	}
	if count > 0 {
		h = mix(mix(h, count), op)
	}
	return mix(mix(mix(h, hi), hj), cols)
}

func myers(q, ref []byte, h uint32) uint32 {
	var eq [256][words]uint64
	var pv, mv [words]uint64
	for i, c := range q {
		eq[c][i/60] |= uint64(1) << (i % 60)
	}
	for k := range pv {
		pv[k] = mask
	}
	dist := n
	for _, c := range ref {
		hin := 1
		for k, pat := range eq[c] {
			p, m := pv[k], mv[k]
			xv, eh := pat|m, pat
			if hin < 0 {
				eh |= 1
			}
			xh := (((eh & p) + p) ^ p) | eh
			hp, hm := m|^(xh|p), p&xh
			shift := 59
			if k == words-1 {
				shift = (n - 1) % 60
			}
			hout := int(hp>>shift&1) - int(hm>>shift&1)
			hp, hm = hp<<1, hm<<1
			if hin > 0 {
				hp |= 1
			}
			if hin < 0 {
				hm |= 1
			}
			pv[k], mv[k] = (hm|^(xv|hp))&mask, hp&xv
			hin = hout
		}
		dist += hin
	}
	return mix(mix(h, dist), n)
}

func base(c byte) int {
	switch c & 223 {
	case 'A':
		return 0
	case 'C':
		return 1
	case 'G':
		return 2
	case 'T':
		return 3
	}
	return -1
}

func sketch(s []byte, h uint32) uint32 {
	var keys, pos [10]int
	f, r, front, tail, run, prev := 0, 0, 0, 0, 0, -1
	for j, ch := range s {
		c := base(ch)
		if c < 0 {
			f, r, front, tail, run, prev = 0, 0, 0, 0, 0, -1
			continue
		}
		f, r = ((f<<2)|c)&0x3fffffff, (r>>2)|((3-c)<<28)
		run++
		if run < 15 {
			continue
		}
		p, k, flip := j-14, f, 0
		if r < f {
			k, flip = r, 1
		}
		if front < tail && pos[front%10]>>1 <= p-10 {
			front++
		}
		for front < tail && keys[(tail-1)%10] > k {
			tail--
		}
		keys[tail%10], pos[tail%10] = k, 2*p+flip
		tail++
		win := pos[front%10]
		if run >= 24 && win>>1 != prev {
			prev = win >> 1
			h = mix(mix(mix(h, prev), keys[front%10]), win&1)
		}
	}
	return h
}

func line(p []byte) ([]byte, []byte) {
	end := bytes.IndexByte(p, '\n')
	if end < 0 {
		panic("truncated FASTQ fixture")
	}
	return p[:end], p[end+1:]
}

func fastq(p []byte) uint32 {
	h := initial
	for i := 0; i < 10000; i++ {
		header, rest := line(p)
		seq, rest := line(rest)
		sep, rest := line(rest)
		qual, rest := line(rest)
		if len(header) < 2 || header[0] != '@' || header[1] <= 32 || string(sep) != "+" || len(seq) != n || len(qual) != n {
			panic("invalid FASTQ fixture")
		}
		for _, c := range header[1:] {
			if c < 32 || c > 126 {
				panic("invalid header")
			}
		}
		for j, qb := range qual {
			c := seq[j] & 223
			if qb < 33 || qb > 126 || c < 'A' || c > 'Z' {
				panic("invalid read or quality")
			}
		}
		h = sketch(seq, mix(mix(mix(mix(h, len(header)-1), n), int(qual[0])), int(qual[n-1])))
		p = rest
	}
	if len(p) != 0 {
		panic("trailing FASTQ data")
	}
	return h
}

func read(root, file string) []byte {
	data, err := os.ReadFile(filepath.Join(root, file))
	if err != nil {
		panic(err)
	}
	return data
}

func main() {
	pairs, reads := read(os.Args[1], "pairs.bin"), read(os.Args[1], "reads.fq")
	if len(pairs) != 4000000 {
		panic("invalid pair fixture")
	}
	trace := make([]byte, w*w)
	a, b := initial, initial
	s := time.Now()
	for i := 0; i < 400000; i += 2000 {
		a = smith(pairs[i:i+n], pairs[i+n:i+2000], a, trace)
	}
	t := time.Now()
	for i := 0; i < len(pairs); i += 2000 {
		b = myers(pairs[i:i+n], pairs[i+n:i+2000], b)
	}
	u := time.Now()
	c := fastq(reads)
	v := time.Now()
	fmt.Println(t.Sub(s).Nanoseconds(), u.Sub(t).Nanoseconds(), v.Sub(u).Nanoseconds(), a, b, c)
}
