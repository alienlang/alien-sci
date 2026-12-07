// bench/sat/cdcl.go -- MiniSat-class CDCL comparator for bench/sat (Go, built with `go build`).
//
// A line-for-line port of bench/sat/cdcl.c implementing the exact search of bench/sat/README.md, so conflict,
// decision and propagation counts match the C, Node.js, Python and Alien (lib/exp/sat_cdcl_kernel.aln) solvers.
//
// Usage: cdcl FILE.cnf [PROOF.drat]
package main

import (
	"bufio"
	"fmt"
	"os"
	"strings"
	"time"
)

const (
	reasonNone = -1
	hdr        = 3
	lbdBuckets = 64
)

// watch is a long-clause watch: arena offset and blocking literal.
type watch struct {
	cref, blocker int32
}

// solver holds every search structure; slices grow with append like the C vectors.
type solver struct {
	nvars                                              int
	val                                                []int8
	level, reason                                      []int32
	phase                                              []int8
	seen                                               []uint8
	trail, trailLim                                    []int32
	trailSize, qhead, dl                               int
	act                                                []int32
	varInc                                             int64
	heap, heapIdx                                      []int32
	bins                                               [][]int32
	watches                                            [][]watch
	ca                                                 []int32
	learnt, toclear, stack, lvlStamp                   []int32
	learntSize, toclearSize, stamp, pathC              int
	confA, confB                                       int32
	conflicts, decisions, propagations, restarts, reds int64
	learntLits, deleted                                int64
	proof                                              *bufio.Writer
}

func die(msg string) {
	fmt.Fprintln(os.Stderr, "cdcl: "+msg)
	os.Exit(2)
}

func (s *solver) heapUp(i int) {
	x := s.heap[i]
	ax := s.act[x]
	for i > 0 {
		p := (i - 1) >> 1
		y := s.heap[p]
		if !(ax > s.act[y]) {
			break
		}
		s.heap[i] = y
		s.heapIdx[y] = int32(i)
		i = p
	}
	s.heap[i] = x
	s.heapIdx[x] = int32(i)
}

func (s *solver) heapDown(i int) {
	x := s.heap[i]
	ax := s.act[x]
	n := len(s.heap)
	for {
		l := 2*i + 1
		if l >= n {
			break
		}
		r := l + 1
		c := l
		if r < n && s.act[s.heap[r]] > s.act[s.heap[l]] {
			c = r
		}
		if !(s.act[s.heap[c]] > ax) {
			break
		}
		s.heap[i] = s.heap[c]
		s.heapIdx[s.heap[i]] = int32(i)
		i = c
	}
	s.heap[i] = x
	s.heapIdx[x] = int32(i)
}

func (s *solver) heapInsert(v int32) {
	s.heapIdx[v] = int32(len(s.heap))
	s.heap = append(s.heap, v)
	s.heapUp(int(s.heapIdx[v]))
}

func (s *solver) heapPop() int32 {
	x := s.heap[0]
	last := len(s.heap) - 1
	s.heap[0] = s.heap[last]
	s.heapIdx[s.heap[0]] = 0
	s.heapIdx[x] = -1
	s.heap = s.heap[:last]
	if len(s.heap) > 1 {
		s.heapDown(0)
	}
	return x
}

func (s *solver) bump(v int32) {
	s.act[v] += int32(s.varInc)
	if s.heapIdx[v] >= 0 {
		s.heapUp(int(s.heapIdx[v]))
	}
}

func (s *solver) decay() {
	s.varInc += s.varInc / 19
	if s.varInc > 1<<26 {
		for i := 1; i <= s.nvars; i++ {
			s.act[i] >>= 14
		}
		s.varInc >>= 14
	}
}

func (s *solver) enqueue(lit int32, why int32) {
	v := lit >> 1
	s.val[lit] = 1
	s.val[lit^1] = -1
	s.level[v] = int32(s.dl)
	s.reason[v] = why
	s.trail[s.trailSize] = lit
	s.trailSize++
}

func (s *solver) cancelUntil(lvl int) {
	if s.dl <= lvl {
		return
	}
	stop := int(s.trailLim[lvl])
	for c := s.trailSize - 1; c >= stop; c-- {
		lit := s.trail[c]
		v := lit >> 1
		s.val[lit] = 0
		s.val[lit^1] = 0
		s.phase[v] = int8(lit & 1)
		if s.heapIdx[v] < 0 {
			s.heapInsert(v)
		}
	}
	s.trailSize = stop
	s.qhead = stop
	s.dl = lvl
}

func (s *solver) allocClause(lits []int32, info int32) int32 {
	c := int32(len(s.ca))
	s.ca = append(s.ca, int32(len(lits)), info, 0)
	s.ca = append(s.ca, lits...)
	return c
}

func (s *solver) writeProof(lits []int32, del bool) {
	if s.proof == nil {
		return
	}
	if del {
		s.proof.WriteString("d ")
	}
	for _, l := range lits {
		if l&1 == 1 {
			fmt.Fprintf(s.proof, "%d ", -(l >> 1))
		} else {
			fmt.Fprintf(s.proof, "%d ", l>>1)
		}
	}
	s.proof.WriteString("0\n")
}

func (s *solver) propagate() int32 {
	val := s.val
	for s.qhead < s.trailSize {
		p := s.trail[s.qhead]
		s.qhead++
		falseLit := p ^ 1
		s.propagations++
		for _, q := range s.bins[p] {
			vq := val[q]
			if vq == 1 {
				continue
			}
			if vq == -1 {
				s.confA = falseLit
				s.confB = q
				return -2
			}
			s.enqueue(q, -2-falseLit)
		}
		ws := s.watches[p]
		i, n := 0, len(ws)
		for i < n {
			blocker := ws[i].blocker
			if val[blocker] == 1 {
				i++
				continue
			}
			cr := ws[i].cref
			c := s.ca[cr+hdr:]
			other := c[0] ^ c[1] ^ falseLit
			if other != blocker && val[other] == 1 {
				ws[i].blocker = other
				i++
				continue
			}
			sz := s.ca[cr]
			k := int32(2)
			for k < sz && val[c[k]] == -1 {
				k++
			}
			if k < sz {
				lit := c[k]
				if c[0] == falseLit {
					c[0] = lit
				} else {
					c[1] = lit
				}
				c[k] = falseLit
				s.watches[lit^1] = append(s.watches[lit^1], watch{cr, other})
				n--
				ws[i] = ws[n]
				continue
			}
			ws[i].blocker = other
			i++
			if val[other] == -1 {
				s.watches[p] = ws[:n]
				return cr
			}
			s.enqueue(other, cr)
		}
		s.watches[p] = ws[:n]
	}
	return reasonNone
}

func (s *solver) visit(q int32) {
	v := q >> 1
	if s.seen[v] == 0 && s.level[v] > 0 {
		s.bump(v)
		s.seen[v] = 1
		if int(s.level[v]) >= s.dl {
			s.pathC++
		} else {
			s.learnt[s.learntSize] = q
			s.learntSize++
		}
	}
}

func (s *solver) visitReason(r int32, skip int32) {
	if r >= 0 {
		sz := s.ca[r]
		for k := int32(0); k < sz; k++ {
			l := s.ca[r+hdr+k]
			if l>>1 != skip {
				s.visit(l)
			}
		}
	} else {
		s.visit(-2 - r)
	}
}

func (s *solver) abstractLevel(v int32) uint32 { return 1 << (uint32(s.level[v]) & 31) }

func (s *solver) litRedundant(p int32, absLevels uint32) bool {
	top := s.toclearSize
	sp := 0
	s.stack[sp] = p
	sp++
	for sp > 0 {
		sp--
		q := s.stack[sp]
		r := s.reason[q>>1]
		n := int32(1)
		if r >= 0 {
			n = s.ca[r]
		}
		for k := int32(0); k < n; k++ {
			var l int32
			if r >= 0 {
				l = s.ca[r+hdr+k]
			} else {
				l = -2 - r
			}
			v := l >> 1
			if v == q>>1 {
				continue
			}
			if s.seen[v] == 0 && s.level[v] > 0 {
				if s.reason[v] != reasonNone && s.abstractLevel(v)&absLevels != 0 {
					s.seen[v] = 1
					s.stack[sp] = l
					sp++
					s.toclear[s.toclearSize] = l
					s.toclearSize++
				} else {
					for j := top; j < s.toclearSize; j++ {
						s.seen[s.toclear[j]>>1] = 0
					}
					s.toclearSize = top
					return false
				}
			}
		}
	}
	return true
}

func (s *solver) analyze(confl int32) (int, int) {
	idx := s.trailSize - 1
	var p int32
	s.pathC = 0
	s.learntSize = 1
	if confl >= 0 {
		sz := s.ca[confl]
		for k := int32(0); k < sz; k++ {
			s.visit(s.ca[confl+hdr+k])
		}
	} else {
		s.visit(s.confA)
		s.visit(s.confB)
	}
	for {
		for s.seen[s.trail[idx]>>1] == 0 {
			idx--
		}
		p = s.trail[idx]
		idx--
		s.seen[p>>1] = 0
		s.pathC--
		if s.pathC == 0 {
			break
		}
		s.visitReason(s.reason[p>>1], p>>1)
	}
	s.learnt[0] = p ^ 1
	var absLevels uint32
	for i := 1; i < s.learntSize; i++ {
		absLevels |= s.abstractLevel(s.learnt[i] >> 1)
	}
	s.toclearSize = 0
	for i := 0; i < s.learntSize; i++ {
		s.toclear[s.toclearSize] = s.learnt[i]
		s.toclearSize++
	}
	j := 1
	for i := 1; i < s.learntSize; i++ {
		v := s.learnt[i] >> 1
		if s.reason[v] == reasonNone || !s.litRedundant(s.learnt[i], absLevels) {
			s.learnt[j] = s.learnt[i]
			j++
		}
	}
	s.learntSize = j
	for i := 0; i < s.toclearSize; i++ {
		s.seen[s.toclear[i]>>1] = 0
	}
	bt := 0
	if s.learntSize > 1 {
		mi := 1
		for i := 2; i < s.learntSize; i++ {
			if s.level[s.learnt[i]>>1] > s.level[s.learnt[mi]>>1] {
				mi = i
			}
		}
		s.learnt[1], s.learnt[mi] = s.learnt[mi], s.learnt[1]
		bt = int(s.level[s.learnt[1]>>1])
	}
	s.stamp++
	lbd := 0
	for i := 0; i < s.learntSize; i++ {
		lv := s.level[s.learnt[i]>>1]
		if int(s.lvlStamp[lv]) != s.stamp {
			s.lvlStamp[lv] = int32(s.stamp)
			lbd++
		}
	}
	return bt, lbd
}

func (s *solver) locked(c int32) bool {
	l0, l1 := s.ca[c+hdr], s.ca[c+hdr+1]
	return (s.val[l0] == 1 && s.reason[l0>>1] == c) || (s.val[l1] == 1 && s.reason[l1>>1] == c)
}

func (s *solver) reducible(c int32) bool {
	return s.ca[c+1]&3 == 2 && s.ca[c+1]>>2 > 2 && !s.locked(c)
}

func (s *solver) reduceDB() {
	var cnt [lbdBuckets]int
	ncand := 0
	end := int32(len(s.ca))
	for c := int32(0); c < end; c += hdr + s.ca[c] {
		if !s.reducible(c) {
			continue
		}
		l := int(s.ca[c+1] >> 2)
		if l >= lbdBuckets {
			l = lbdBuckets - 1
		}
		cnt[l]++
		ncand++
	}
	target, acc, t := ncand/2, 0, lbdBuckets-1
	for t > 2 && acc+cnt[t] <= target {
		acc += cnt[t]
		t--
	}
	extra := target - acc
	for c := int32(0); c < end; c += hdr + s.ca[c] {
		if !s.reducible(c) {
			continue
		}
		l := int(s.ca[c+1] >> 2)
		if l >= lbdBuckets {
			l = lbdBuckets - 1
		}
		if l > t || (l == t && extra > 0) {
			if l == t {
				extra--
			}
			s.ca[c+1] |= 1
			s.deleted++
			s.writeProof(s.ca[c+hdr:c+hdr+s.ca[c]], true)
		}
	}
	dst := int32(0)
	for c := int32(0); c < end; c += hdr + s.ca[c] {
		if s.ca[c+1]&1 == 0 {
			s.ca[c+2] = dst
			dst += hdr + s.ca[c]
		}
	}
	for lit := 2; lit < 2*s.nvars+2; lit++ {
		wl := s.watches[lit]
		k := 0
		for _, w := range wl {
			if s.ca[w.cref+1]&1 != 0 {
				continue
			}
			w.cref = s.ca[w.cref+2]
			wl[k] = w
			k++
		}
		s.watches[lit] = wl[:k]
	}
	for i := 0; i < s.trailSize; i++ {
		v := s.trail[i] >> 1
		if s.reason[v] >= 0 {
			s.reason[v] = s.ca[s.reason[v]+2]
		}
	}
	for c := int32(0); c < end; {
		next := c + hdr + s.ca[c]
		if s.ca[c+1]&1 == 0 {
			d := s.ca[c+2]
			if d != c {
				copy(s.ca[d:d+hdr+s.ca[c]], s.ca[c:c+hdr+s.ca[c]])
			}
		}
		c = next
	}
	s.ca = s.ca[:dst]
	s.reds++
}

// luby is MiniSat's Luby sequence with base 2: 1 1 2 1 1 2 4 ... for x = 0, 1, 2, ...
func luby(x int) int64 {
	size, seq := 1, 0
	for size < x+1 {
		seq++
		size = 2*size + 1
	}
	for size-1 != x {
		size = (size - 1) >> 1
		seq--
		x = x % size
	}
	return int64(1) << seq
}

// search returns 10 (SAT), 20 (UNSAT), or 0 when this restart's conflict budget is spent.
func (s *solver) search(budget int64, nextReduce, reduceGap *int64) int {
	local := int64(0)
	for {
		confl := s.propagate()
		if confl != reasonNone {
			s.conflicts++
			local++
			if s.dl == 0 {
				return 20
			}
			bt, lbd := s.analyze(confl)
			s.cancelUntil(bt)
			s.learntLits += int64(s.learntSize)
			lits := s.learnt[:s.learntSize]
			s.writeProof(lits, false)
			switch s.learntSize {
			case 1:
				s.enqueue(lits[0], reasonNone)
			case 2:
				s.bins[lits[0]^1] = append(s.bins[lits[0]^1], lits[1])
				s.bins[lits[1]^1] = append(s.bins[lits[1]^1], lits[0])
				s.enqueue(lits[0], -2-lits[1])
			default:
				cr := s.allocClause(lits, int32(lbd<<2|2))
				s.watches[lits[0]^1] = append(s.watches[lits[0]^1], watch{cr, lits[1]})
				s.watches[lits[1]^1] = append(s.watches[lits[1]^1], watch{cr, lits[0]})
				s.enqueue(lits[0], cr)
			}
			s.decay()
		} else {
			if local >= budget {
				s.cancelUntil(0)
				return 0
			}
			if s.conflicts >= *nextReduce {
				s.reduceDB()
				*reduceGap += 300
				*nextReduce = s.conflicts + *reduceGap
			}
			next := int32(0)
			for next == 0 || s.val[2*next] != 0 {
				if len(s.heap) == 0 {
					return 10
				}
				next = s.heapPop()
			}
			s.decisions++
			s.trailLim[s.dl] = int32(s.trailSize)
			s.dl++
			s.enqueue(2*next+int32(s.phase[next]), reasonNone)
		}
	}
}

// install normalizes and attaches the parsed clauses; returns true when a clause is empty or units contradict.
func (s *solver) install(flat []int32) bool {
	nn := s.nvars + 1
	mark := make([]int32, nn)
	markLit := make([]int32, nn)
	occurs := make([]bool, nn)
	cl := make([]int32, 0, 16)
	unsat := false
	id := int32(0)
	for i := 0; i < len(flat); {
		id++
		cl = cl[:0]
		taut := false
		for ; flat[i] != 0; i++ {
			x := flat[i]
			v := x
			lit := 2 * x
			if x < 0 {
				v = -x
				lit = 2*v + 1
			}
			if mark[v] == id {
				if markLit[v] != lit {
					taut = true
				}
				continue
			}
			mark[v] = id
			markLit[v] = lit
			cl = append(cl, lit)
		}
		i++
		if taut {
			continue
		}
		for _, l := range cl {
			occurs[l>>1] = true
		}
		switch len(cl) {
		case 0:
			unsat = true
		case 1:
			if s.val[cl[0]] == -1 {
				unsat = true
			} else if s.val[cl[0]] == 0 {
				s.enqueue(cl[0], reasonNone)
			}
		case 2:
			s.bins[cl[0]^1] = append(s.bins[cl[0]^1], cl[1])
			s.bins[cl[1]^1] = append(s.bins[cl[1]^1], cl[0])
		default:
			cr := s.allocClause(cl, 0)
			s.watches[cl[0]^1] = append(s.watches[cl[0]^1], watch{cr, cl[1]})
			s.watches[cl[1]^1] = append(s.watches[cl[1]^1], watch{cr, cl[0]})
		}
	}
	for v := 1; v <= s.nvars; v++ {
		if occurs[v] {
			s.heapInsert(int32(v))
		}
	}
	return unsat
}

// parse reads a DIMACS CNF into its variable count and a flat literal stream with 0 terminators.
func parse(data []byte) (int, []int32) {
	pos, bol := 0, true
	skip := func() {
		for pos < len(data) {
			b := data[pos]
			if b == '\n' {
				bol = true
				pos++
			} else if b == ' ' || b == '\t' || b == '\r' {
				pos++
			} else if bol && b == 'c' {
				for pos < len(data) && data[pos] != '\n' {
					pos++
				}
			} else {
				return
			}
		}
	}
	readInt := func() int64 {
		skip()
		bol = false
		neg := false
		if pos < len(data) && data[pos] == '-' {
			neg = true
			pos++
		}
		if pos >= len(data) || data[pos] < '0' || data[pos] > '9' {
			die("bad DIMACS integer")
		}
		x := int64(0)
		for pos < len(data) && data[pos] >= '0' && data[pos] <= '9' {
			x = x*10 + int64(data[pos]-'0')
			if x > 100000000 {
				die("DIMACS integer too large")
			}
			pos++
		}
		if neg {
			return -x
		}
		return x
	}
	skip()
	if !strings.HasPrefix(string(data[pos:min(pos+5, len(data))]), "p cnf") {
		die("missing problem line")
	}
	pos += 5
	nv := readInt()
	nc := readInt()
	flat := make([]int32, 0, len(data)/3)
	for k := int64(0); k < nc; k++ {
		for {
			x := readInt()
			if x < -nv || x > nv {
				die("literal out of range")
			}
			flat = append(flat, int32(x))
			if x == 0 {
				break
			}
		}
	}
	return int(nv), flat
}

func main() {
	if len(os.Args) < 2 {
		die("usage: cdcl FILE.cnf [PROOF.drat]")
	}
	t0 := time.Now()
	data, err := os.ReadFile(os.Args[1])
	if err != nil {
		die("cannot open input")
	}
	nv, flat := parse(data)
	t1 := time.Now()
	s := &solver{nvars: nv, varInc: 4096}
	if len(os.Args) > 2 {
		f, err := os.Create(os.Args[2])
		if err != nil {
			die("cannot open proof")
		}
		defer f.Close()
		s.proof = bufio.NewWriterSize(f, 1<<16)
	}
	nl, nn := 2*nv+2, nv+1
	s.val = make([]int8, nl)
	s.bins = make([][]int32, nl)
	s.watches = make([][]watch, nl)
	s.level = make([]int32, nn)
	s.reason = make([]int32, nn)
	s.phase = make([]int8, nn)
	s.seen = make([]uint8, nn)
	s.trail = make([]int32, nn)
	s.trailLim = make([]int32, nn)
	s.act = make([]int32, nn)
	s.heap = make([]int32, 0, nn)
	s.heapIdx = make([]int32, nn)
	s.learnt = make([]int32, nn)
	s.toclear = make([]int32, 2*nn+2)
	s.stack = make([]int32, 2*nn+2)
	s.lvlStamp = make([]int32, nn)
	for i := range s.phase {
		s.phase[i] = 1
		s.heapIdx[i] = -1
	}
	status := 20
	if !s.install(flat) {
		nextReduce, reduceGap := int64(2000), int64(2000)
		for r := 0; ; r++ {
			status = s.search(100*luby(r), &nextReduce, &reduceGap)
			if status != 0 {
				break
			}
			s.restarts++
		}
	}
	t2 := time.Now()
	if s.proof != nil {
		if status == 20 {
			s.proof.WriteString("0\n")
		}
		s.proof.Flush()
	}
	out := bufio.NewWriterSize(os.Stdout, 1<<16)
	defer out.Flush()
	if status == 10 {
		fmt.Fprintln(out, "s SATISFIABLE")
	} else {
		fmt.Fprintln(out, "s UNSATISFIABLE")
	}
	fmt.Fprintf(out, "c stats conflicts %d decisions %d propagations %d restarts %d reductions %d learnt_lits %d deleted %d parse_ns %d solve_ns %d\n",
		s.conflicts, s.decisions, s.propagations, s.restarts, s.reds, s.learntLits, s.deleted,
		t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds())
	if status == 10 {
		out.WriteString("v")
		for v := 1; v <= nv; v++ {
			if s.val[2*v] == 1 {
				fmt.Fprintf(out, " %d", v)
			} else {
				fmt.Fprintf(out, " %d", -v)
			}
		}
		out.WriteString(" 0\n")
	}
	out.Flush()
	os.Exit(status)
}
