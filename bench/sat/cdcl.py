#!/usr/bin/env python3
"""bench/sat/cdcl.py -- MiniSat-class CDCL comparator for bench/sat (CPython).

A line-for-line port of bench/sat/cdcl.c implementing the exact search of bench/sat/README.md, so conflict,
decision and propagation counts match the C, Go, Node.js and Alien (lib/exp/sat_cdcl_kernel.aln) solvers. Plain lists
hold every array; each long watch list is a flat list of (cref, blocker) pairs.

Usage: python3 cdcl.py FILE.cnf [PROOF.drat]
"""
import sys
import time

REASON_NONE = -1
HDR = 3
LBD_BUCKETS = 64


def die(msg):
    sys.stderr.write("cdcl: " + msg + "\n")
    sys.exit(2)


def parse(data):
    """Returns (nvars, flat) with DIMACS literals and 0 terminators; `c` lines are comments."""
    lines = data.split(b"\n")
    toks = []
    header = None
    for line in lines:
        s = line.strip()
        if not s or s[:1] == b"c":
            continue
        if header is None:
            parts = s.split()
            if len(parts) < 4 or parts[0] != b"p" or parts[1] != b"cnf":
                die("missing problem line")
            header = (int(parts[2]), int(parts[3]))
            toks.extend(parts[4:])
            continue
        toks.extend(s.split())
    if header is None:
        die("missing problem line")
    nv, nc = header
    flat = [int(t) for t in toks]
    if sum(1 for x in flat if x == 0) != nc:
        die("clause count mismatch")
    for x in flat:
        if x < -nv or x > nv:
            die("literal out of range")
    return nv, flat


class Solver:
    def __init__(self, nvars, proof):
        self.nvars = nvars
        nl = 2 * nvars + 2
        nn = nvars + 1
        self.val = [0] * nl
        self.bins = [[] for _ in range(nl)]
        self.watches = [[] for _ in range(nl)]
        self.level = [0] * nn
        self.reason = [0] * nn
        self.phase = [1] * nn
        self.seen = [0] * nn
        self.trail = [0] * nn
        self.trail_lim = [0] * nn
        self.trail_size = 0
        self.qhead = 0
        self.dl = 0
        self.act = [0] * nn
        self.var_inc = 4096
        self.heap = [0] * nn
        self.heap_size = 0
        self.heap_idx = [-1] * nn
        self.ca = []
        self.learnt = [0] * nn
        self.learnt_size = 0
        self.toclear = [0] * (2 * nn + 2)
        self.toclear_size = 0
        self.stack = [0] * (2 * nn + 2)
        self.lvl_stamp = [0] * nn
        self.stamp = 0
        self.path_c = 0
        self.conf_a = 0
        self.conf_b = 0
        self.conflicts = self.decisions = self.propagations = 0
        self.restarts = self.reductions = self.learnt_lits = self.deleted = 0
        self.proof = proof

    def write_proof(self, lits, delete):
        if self.proof is None:
            return
        parts = ["d"] if delete else []
        for l in lits:
            parts.append(str(-(l >> 1) if l & 1 else (l >> 1)))
        parts.append("0\n")
        self.proof.append(" ".join(parts))

    def heap_up(self, i):
        heap, act, idx = self.heap, self.act, self.heap_idx
        x = heap[i]
        ax = act[x]
        while i > 0:
            p = (i - 1) >> 1
            y = heap[p]
            if not ax > act[y]:
                break
            heap[i] = y
            idx[y] = i
            i = p
        heap[i] = x
        idx[x] = i

    def heap_down(self, i):
        heap, act, idx, n = self.heap, self.act, self.heap_idx, self.heap_size
        x = heap[i]
        ax = act[x]
        while True:
            l = 2 * i + 1
            if l >= n:
                break
            r = l + 1
            c = r if (r < n and act[heap[r]] > act[heap[l]]) else l
            if not act[heap[c]] > ax:
                break
            heap[i] = heap[c]
            idx[heap[i]] = i
            i = c
        heap[i] = x
        idx[x] = i

    def heap_insert(self, v):
        self.heap_idx[v] = self.heap_size
        self.heap[self.heap_size] = v
        self.heap_size += 1
        self.heap_up(self.heap_idx[v])

    def heap_pop(self):
        heap = self.heap
        x = heap[0]
        self.heap_size -= 1
        heap[0] = heap[self.heap_size]
        self.heap_idx[heap[0]] = 0
        self.heap_idx[x] = -1
        if self.heap_size > 1:
            self.heap_down(0)
        return x

    def bump(self, v):
        self.act[v] += self.var_inc
        if self.heap_idx[v] >= 0:
            self.heap_up(self.heap_idx[v])

    def decay(self):
        self.var_inc += self.var_inc // 19
        if self.var_inc > (1 << 26):
            act = self.act
            for i in range(1, self.nvars + 1):
                act[i] >>= 14
            self.var_inc >>= 14

    def enqueue(self, lit, why):
        v = lit >> 1
        self.val[lit] = 1
        self.val[lit ^ 1] = -1
        self.level[v] = self.dl
        self.reason[v] = why
        self.trail[self.trail_size] = lit
        self.trail_size += 1

    def cancel_until(self, lvl):
        if self.dl <= lvl:
            return
        stop = self.trail_lim[lvl]
        trail, val, phase, idx = self.trail, self.val, self.phase, self.heap_idx
        for c in range(self.trail_size - 1, stop - 1, -1):
            lit = trail[c]
            v = lit >> 1
            val[lit] = 0
            val[lit ^ 1] = 0
            phase[v] = lit & 1
            if idx[v] < 0:
                self.heap_insert(v)
        self.trail_size = self.qhead = stop
        self.dl = lvl

    def alloc_clause(self, lits, info):
        c = len(self.ca)
        self.ca.append(len(lits))
        self.ca.append(info)
        self.ca.append(0)
        self.ca.extend(lits)
        return c

    def propagate(self):
        val, ca, trail, watches, bins = self.val, self.ca, self.trail, self.watches, self.bins
        while self.qhead < self.trail_size:
            p = trail[self.qhead]
            self.qhead += 1
            false_lit = p ^ 1
            self.propagations += 1
            for q in bins[p]:
                vq = val[q]
                if vq == 1:
                    continue
                if vq == -1:
                    self.conf_a = false_lit
                    self.conf_b = q
                    return -2
                self.enqueue(q, -2 - false_lit)
            ws = watches[p]
            i = 0
            n = len(ws)
            while i < n:
                blocker = ws[i + 1]
                if val[blocker] == 1:
                    i += 2
                    continue
                cr = ws[i]
                c0 = ca[cr + HDR]
                c1 = ca[cr + HDR + 1]
                other = c0 ^ c1 ^ false_lit
                if other != blocker and val[other] == 1:
                    ws[i + 1] = other
                    i += 2
                    continue
                end = cr + HDR + ca[cr]
                k = cr + HDR + 2
                while k < end and val[ca[k]] == -1:
                    k += 1
                if k < end:
                    lit = ca[k]
                    if c0 == false_lit:
                        ca[cr + HDR] = lit
                    else:
                        ca[cr + HDR + 1] = lit
                    ca[k] = false_lit
                    w = watches[lit ^ 1]
                    w.append(cr)
                    w.append(other)
                    n -= 2
                    ws[i] = ws[n]
                    ws[i + 1] = ws[n + 1]
                    continue
                ws[i + 1] = other
                i += 2
                if val[other] == -1:
                    del ws[n:]
                    return cr
                self.enqueue(other, cr)
            del ws[n:]
        return REASON_NONE

    def visit(self, q):
        v = q >> 1
        if self.seen[v] == 0 and self.level[v] > 0:
            self.bump(v)
            self.seen[v] = 1
            if self.level[v] >= self.dl:
                self.path_c += 1
            else:
                self.learnt[self.learnt_size] = q
                self.learnt_size += 1

    def visit_reason(self, r, skip):
        if r >= 0:
            ca = self.ca
            for k in range(r + HDR, r + HDR + ca[r]):
                l = ca[k]
                if (l >> 1) != skip:
                    self.visit(l)
        else:
            self.visit(-2 - r)

    def abstract_level(self, v):
        return 1 << (self.level[v] & 31)

    def lit_redundant(self, p, abs_levels):
        top = self.toclear_size
        stack = self.stack
        seen, level, reason, ca = self.seen, self.level, self.reason, self.ca
        sp = 0
        stack[sp] = p
        sp += 1
        while sp > 0:
            sp -= 1
            q = stack[sp]
            r = reason[q >> 1]
            lits = ca[r + HDR:r + HDR + ca[r]] if r >= 0 else (-2 - r,)
            for l in lits:
                v = l >> 1
                if v == (q >> 1):
                    continue
                if seen[v] == 0 and level[v] > 0:
                    if reason[v] != REASON_NONE and (self.abstract_level(v) & abs_levels) != 0:
                        seen[v] = 1
                        stack[sp] = l
                        sp += 1
                        self.toclear[self.toclear_size] = l
                        self.toclear_size += 1
                    else:
                        for j in range(top, self.toclear_size):
                            seen[self.toclear[j] >> 1] = 0
                        self.toclear_size = top
                        return False
        return True

    def analyze(self, confl):
        trail, seen, learnt, level, reason = self.trail, self.seen, self.learnt, self.level, self.reason
        idx = self.trail_size - 1
        self.path_c = 0
        self.learnt_size = 1
        if confl >= 0:
            ca = self.ca
            for k in range(confl + HDR, confl + HDR + ca[confl]):
                self.visit(ca[k])
        else:
            self.visit(self.conf_a)
            self.visit(self.conf_b)
        while True:
            while seen[trail[idx] >> 1] == 0:
                idx -= 1
            p = trail[idx]
            idx -= 1
            seen[p >> 1] = 0
            self.path_c -= 1
            if self.path_c == 0:
                break
            self.visit_reason(reason[p >> 1], p >> 1)
        learnt[0] = p ^ 1
        abs_levels = 0
        for i in range(1, self.learnt_size):
            abs_levels |= self.abstract_level(learnt[i] >> 1)
        self.toclear_size = self.learnt_size
        self.toclear[:self.learnt_size] = learnt[:self.learnt_size]
        j = 1
        for i in range(1, self.learnt_size):
            v = learnt[i] >> 1
            if reason[v] == REASON_NONE or not self.lit_redundant(learnt[i], abs_levels):
                learnt[j] = learnt[i]
                j += 1
        self.learnt_size = j
        for i in range(self.toclear_size):
            seen[self.toclear[i] >> 1] = 0
        bt = 0
        if self.learnt_size > 1:
            mi = 1
            for i in range(2, self.learnt_size):
                if level[learnt[i] >> 1] > level[learnt[mi] >> 1]:
                    mi = i
            learnt[1], learnt[mi] = learnt[mi], learnt[1]
            bt = level[learnt[1] >> 1]
        self.stamp += 1
        lbd = 0
        stamps = self.lvl_stamp
        for i in range(self.learnt_size):
            lv = level[learnt[i] >> 1]
            if stamps[lv] != self.stamp:
                stamps[lv] = self.stamp
                lbd += 1
        return bt, lbd

    def locked(self, c):
        ca, val, reason = self.ca, self.val, self.reason
        l0 = ca[c + HDR]
        l1 = ca[c + HDR + 1]
        return (val[l0] == 1 and reason[l0 >> 1] == c) or (val[l1] == 1 and reason[l1 >> 1] == c)

    def reducible(self, c):
        info = self.ca[c + 1]
        return (info & 3) == 2 and (info >> 2) > 2 and not self.locked(c)

    def reduce_db(self):
        ca = self.ca
        end = len(ca)
        cnt = [0] * LBD_BUCKETS
        ncand = 0
        c = 0
        while c < end:
            if self.reducible(c):
                cnt[min(ca[c + 1] >> 2, LBD_BUCKETS - 1)] += 1
                ncand += 1
            c += HDR + ca[c]
        target = ncand // 2
        acc = 0
        t = LBD_BUCKETS - 1
        while t > 2 and acc + cnt[t] <= target:
            acc += cnt[t]
            t -= 1
        extra = target - acc
        c = 0
        while c < end:
            if self.reducible(c):
                l = min(ca[c + 1] >> 2, LBD_BUCKETS - 1)
                if l > t or (l == t and extra > 0):
                    if l == t:
                        extra -= 1
                    ca[c + 1] |= 1
                    self.deleted += 1
                    self.write_proof(ca[c + HDR:c + HDR + ca[c]], True)
            c += HDR + ca[c]
        dst = 0
        c = 0
        while c < end:
            if not ca[c + 1] & 1:
                ca[c + 2] = dst
                dst += HDR + ca[c]
            c += HDR + ca[c]
        for lit in range(2, 2 * self.nvars + 2):
            ws = self.watches[lit]
            out = []
            for i in range(0, len(ws), 2):
                cr = ws[i]
                if ca[cr + 1] & 1:
                    continue
                out.append(ca[cr + 2])
                out.append(ws[i + 1])
            self.watches[lit] = out
        trail, reason = self.trail, self.reason
        for i in range(self.trail_size):
            v = trail[i] >> 1
            if reason[v] >= 0:
                reason[v] = ca[reason[v] + 2]
        c = 0
        while c < end:
            nxt = c + HDR + ca[c]
            if not ca[c + 1] & 1:
                d = ca[c + 2]
                if d != c:
                    ca[d:d + (nxt - c)] = ca[c:nxt]
            c = nxt
        del ca[dst:]
        self.reductions += 1

    def search(self, budget, sched):
        local = 0
        while True:
            confl = self.propagate()
            if confl != REASON_NONE:
                self.conflicts += 1
                local += 1
                if self.dl == 0:
                    return 20
                bt, lbd = self.analyze(confl)
                self.cancel_until(bt)
                n = self.learnt_size
                self.learnt_lits += n
                lits = self.learnt[:n]
                self.write_proof(lits, False)
                if n == 1:
                    self.enqueue(lits[0], REASON_NONE)
                elif n == 2:
                    self.bins[lits[0] ^ 1].append(lits[1])
                    self.bins[lits[1] ^ 1].append(lits[0])
                    self.enqueue(lits[0], -2 - lits[1])
                else:
                    cr = self.alloc_clause(lits, (lbd << 2) | 2)
                    w = self.watches[lits[0] ^ 1]
                    w.append(cr)
                    w.append(lits[1])
                    w = self.watches[lits[1] ^ 1]
                    w.append(cr)
                    w.append(lits[0])
                    self.enqueue(lits[0], cr)
                self.decay()
            else:
                if local >= budget:
                    self.cancel_until(0)
                    return 0
                if self.conflicts >= sched[0]:
                    self.reduce_db()
                    sched[1] += 300
                    sched[0] = self.conflicts + sched[1]
                nxt = 0
                while nxt == 0 or self.val[2 * nxt] != 0:
                    if self.heap_size == 0:
                        return 10
                    nxt = self.heap_pop()
                self.decisions += 1
                self.trail_lim[self.dl] = self.trail_size
                self.dl += 1
                self.enqueue(2 * nxt + self.phase[nxt], REASON_NONE)

    def install(self, flat):
        nn = self.nvars + 1
        mark = [0] * nn
        mark_lit = [0] * nn
        occurs = [False] * nn
        unsat = False
        cid = 0
        cl = []
        taut = False
        cid = 1
        for x in flat:
            if x != 0:
                v = -x if x < 0 else x
                lit = 2 * v + (1 if x < 0 else 0)
                if mark[v] == cid:
                    if mark_lit[v] != lit:
                        taut = True
                    continue
                mark[v] = cid
                mark_lit[v] = lit
                cl.append(lit)
                continue
            if not taut:
                for l in cl:
                    occurs[l >> 1] = True
                if not cl:
                    unsat = True
                elif len(cl) == 1:
                    if self.val[cl[0]] == -1:
                        unsat = True
                    elif self.val[cl[0]] == 0:
                        self.enqueue(cl[0], REASON_NONE)
                elif len(cl) == 2:
                    self.bins[cl[0] ^ 1].append(cl[1])
                    self.bins[cl[1] ^ 1].append(cl[0])
                else:
                    cr = self.alloc_clause(cl, 0)
                    w = self.watches[cl[0] ^ 1]
                    w.append(cr)
                    w.append(cl[1])
                    w = self.watches[cl[1] ^ 1]
                    w.append(cr)
                    w.append(cl[0])
            cl = []
            taut = False
            cid += 1
        for v in range(1, self.nvars + 1):
            if occurs[v]:
                self.heap_insert(v)
        return unsat


def luby(x):
    """MiniSat's Luby sequence with base 2: 1 1 2 1 1 2 4 ... for x = 0, 1, 2, ..."""
    size, seq = 1, 0
    while size < x + 1:
        seq += 1
        size = 2 * size + 1
    while size - 1 != x:
        size = (size - 1) >> 1
        seq -= 1
        x = x % size
    return 1 << seq


def main():
    if len(sys.argv) < 2:
        die("usage: cdcl.py FILE.cnf [PROOF.drat]")
    t0 = time.monotonic_ns()
    with open(sys.argv[1], "rb") as f:
        nvars, flat = parse(f.read())
    t1 = time.monotonic_ns()
    proof = [] if len(sys.argv) > 2 else None
    s = Solver(nvars, proof)
    status = 20
    if not s.install(flat):
        sched = [2000, 2000]
        r = 0
        while True:
            status = s.search(100 * luby(r), sched)
            if status != 0:
                break
            s.restarts += 1
            r += 1
    t2 = time.monotonic_ns()
    if proof is not None:
        if status == 20:
            proof.append("0\n")
        with open(sys.argv[2], "w") as f:
            f.write("".join(proof))
    out = ["s SATISFIABLE" if status == 10 else "s UNSATISFIABLE",
           "c stats conflicts %d decisions %d propagations %d restarts %d reductions %d learnt_lits %d deleted %d "
           "parse_ns %d solve_ns %d" % (s.conflicts, s.decisions, s.propagations, s.restarts, s.reductions,
                                        s.learnt_lits, s.deleted, t1 - t0, t2 - t1)]
    if status == 10:
        out.append("v " + " ".join(str(v if s.val[2 * v] == 1 else -v) for v in range(1, nvars + 1)) + " 0")
    sys.stdout.write("\n".join(out) + "\n")
    sys.stdout.flush()
    sys.exit(status)


if __name__ == "__main__":
    main()
