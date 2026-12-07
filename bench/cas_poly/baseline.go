// Matched exact benchmark using Go's native big.Int and big.Rat.
package main

import (
	"fmt"
	"math/big"
	"sort"
	"strconv"
	"strings"
	"time"
)

type Z = *big.Int
type Q = *big.Rat
type P = []Z

func z(i int64) Z     { return big.NewInt(i) }
func qa(i int64) Q    { return new(big.Rat).SetInt64(i) }
func qz(i Z) Q        { return new(big.Rat).SetInt(i) }
func zm(a, b Z) Z     { return new(big.Int).Mul(a, b) }
func zs(a, b Z) Z     { return new(big.Int).Sub(a, b) }
func zd(a, b Z) Z     { return new(big.Int).Quo(a, b) }
func za(a Z) Z        { return new(big.Int).Abs(a) }
func zn(a Z) Z        { return new(big.Int).Neg(a) }
func zg(a, b Z) Z     { return new(big.Int).GCD(nil, nil, a, b) }
func zp(a Z, i int) Z { return new(big.Int).Exp(a, z(int64(i)), nil) }
func qadd(a, b Q) Q   { return new(big.Rat).Add(a, b) }
func qs(a, b Q) Q     { return new(big.Rat).Sub(a, b) }
func qm(a, b Q) Q     { return new(big.Rat).Mul(a, b) }
func qd(a, b Q) Q     { return new(big.Rat).Quo(a, b) }
func qn(a Q) Q        { return new(big.Rat).Neg(a) }

const mod int64 = 2147483647

var modulus = z(mod)

func mix(h int64, n int64) int64 { return (h*1009 + n + mod) % mod }
func digest(h int64, n Z) int64 {
	return mix(h, new(big.Int).Mod(n, modulus).Int64())
}
func digestQ(h int64, r Q) int64 { return digest(digest(h, r.Num()), r.Denom()) }

func prim(p P) P {
	g := z(0)
	for _, c := range p {
		g = zg(g, c)
		if g.IsInt64() && g.Int64() == 1 {
			return p
		}
	}
	if g.Sign() == 0 {
		return p
	}
	r := make(P, len(p))
	for i, c := range p {
		r[i] = zd(c, g)
	}
	return r
}
func scale(p P, s Z, divide bool) P {
	r := make(P, len(p))
	for i, c := range p {
		if divide {
			r[i] = zd(c, s)
		} else {
			r[i] = zm(c, s)
		}
	}
	return r
}
func prem(a, b P, signed bool) P {
	left := len(a) - len(b) + 1
	for len(a) >= len(b) {
		u, v := b[0], a[0]
		if signed {
			g := zg(u, v)
			if u.Sign() < 0 {
				v = zn(v)
			}
			u, v = zd(za(u), g), zd(v, g)
		}
		r := make(P, 0, len(a)-1)
		for i := 1; i < len(a); i++ {
			x := zm(u, a[i])
			if i < len(b) {
				x = zs(x, zm(v, b[i]))
			}
			if len(r) > 0 || x.Sign() != 0 {
				r = append(r, x)
			}
		}
		a = r
		if signed {
			a = prim(a)
		}
		left--
	}
	if !signed && len(a) > 0 {
		a = scale(a, zp(b[0], left), false)
	}
	return a
}
func gcd(a, b P) P {
	a, b = prim(a), prim(b)
	if len(a) < len(b) {
		a, b = b, a
	}
	if len(b) == 0 {
		return a
	}
	if len(b) == 1 {
		return P{z(1)}
	}
	j := len(a) - len(b)
	h := prem(a, b, false)
	if j%2 == 0 {
		h = scale(h, z(-1), false)
	}
	lc := b[0]
	psi := zn(zp(lc, j))
	a, b = b, h
	for len(b) > 0 {
		if len(b) == 1 {
			return P{z(1)}
		}
		j = len(a) - len(b)
		h = prem(a, b, false)
		if len(h) == 0 {
			return prim(b)
		}
		beta := zm(zn(lc), zp(psi, j))
		lc = b[0]
		psi = zd(zp(zn(lc), j), zp(psi, j-1))
		a, b = b, scale(h, beta, true)
	}
	return prim(a)
}
func sylvester(a, b P) Z {
	n, m := len(b)-1, len(a)-1
	k := n + m
	rows := make([][]big.Int, k)
	cells := make([]big.Int, k*k)
	for i := range rows {
		rows[i] = cells[i*k : (i+1)*k]
		coeffs, shift := a, i
		if i >= n {
			coeffs, shift = b, i-n
		}
		for j, c := range coeffs {
			rows[i][j+shift].Set(c)
		}
	}
	var left, right big.Int
	prev, sign := z(1), false
	for i := 0; i+1 < k; i++ {
		if rows[i][i].Sign() == 0 {
			j := i + 1
			for j < k && rows[j][i].Sign() == 0 {
				j++
			}
			if j == k {
				return z(0)
			}
			rows[i], rows[j] = rows[j], rows[i]
			sign = !sign
		}
		for j := i + 1; j < k; j++ {
			for l := i + 1; l < k; l++ {
				left.Mul(&rows[i][i], &rows[j][l])
				right.Mul(&rows[j][i], &rows[i][l])
				left.Sub(&left, &right)
				rows[j][l].Quo(&left, prev)
			}
		}
		prev = &rows[i][i]
	}
	if k == 0 {
		return z(1)
	}
	if sign {
		return zn(&rows[k-1][k-1])
	}
	return &rows[k-1][k-1]
}
func deriv(a P) P {
	b := make(P, len(a)-1)
	for i := range b {
		b[i] = zm(a[i], z(int64(len(b)-i)))
	}
	return b
}
func lcm(a, b Z) Z { return zm(zd(a, zg(a, b)), b) }
func quotient(a, b P) P {
	xs := make([]Q, len(a))
	for i, c := range a {
		xs[i] = qz(c)
	}
	bs := make([]Q, len(b))
	for i, c := range b {
		bs[i] = qz(c)
	}
	qs0 := make([]Q, len(a)-len(b)+1)
	d := z(1)
	for i := range qs0 {
		c := qd(xs[i], bs[0])
		qs0[i] = c
		d = lcm(d, c.Denom())
		for j := 1; j < len(bs); j++ {
			xs[i+j] = qs(xs[i+j], qm(c, bs[j]))
		}
	}
	out := make(P, len(qs0))
	for i, c := range qs0 {
		out[i] = zm(c.Num(), zd(d, c.Denom()))
	}
	return prim(out)
}
func chain(p P) []P {
	a := quotient(p, gcd(p, deriv(p)))
	b := prim(deriv(a))
	out := []P{a, b}
	for {
		c := scale(prem(a, b, true), z(-1), false)
		if len(c) == 0 {
			return out
		}
		out = append(out, c)
		a, b = b, c
	}
}

type sample struct {
	v    int
	root bool
}

func evaluate(c []P, x Q) sample {
	n, d := x.Num(), x.Denom()
	prev := 0
	s := sample{}
	var acc, dp, an, cd, power big.Int
	for i, p := range c {
		acc.Set(p[0])
		dp.Set(d)
		for j, v := range p[1:] {
			an.Mul(&acc, n)
			cd.Mul(v, &dp)
			acc.Add(&an, &cd)
			if j+2 < len(p) {
				power.Mul(&dp, d)
				dp, power = power, dp
			}
		}
		a := acc.Sign()
		if i == 0 {
			s.root = a == 0
		}
		if a != 0 {
			if prev != 0 && a != prev {
				s.v++
			}
			prev = a
		}
	}
	return s
}
func count(a, b sample) int {
	n := a.v - b.v
	if b.root {
		n--
	}
	return n
}

type interval struct{ lo, hi Q }
type cell struct {
	iv     interval
	a, b   sample
	xl, xr bool
}

func midpoint(a, b Q) Q { return qd(qadd(a, b), qa(2)) }
func infinity(c []P, negative bool) sample {
	prev := 0
	out := sample{}
	for _, p := range c {
		s := p[0].Sign()
		if negative && (len(p)-1)%2 == 1 {
			s = -s
		}
		if prev != 0 && prev != s {
			out.v++
		}
		prev = s
	}
	return out
}
func isolate(f P) []interval {
	c := chain(f)
	p := c[0]
	bound := z(0)
	lead := za(p[0])
	for _, v := range p[1:] {
		q := zd(za(v), lead)
		if q.Cmp(bound) > 0 {
			bound = q
		}
	}
	bound = new(big.Int).Add(bound, z(2))
	lo, hi := qz(zn(bound)), qz(bound)
	todo := []cell{{interval{lo, hi}, infinity(c, true), infinity(c, false), true, true}}
	out := []interval{}
	for len(todo) > 0 {
		x := todo[len(todo)-1]
		todo = todo[:len(todo)-1]
		n := count(x.a, x.b)
		if x.xl && x.xr && (n == 1 || n == -1) {
			out = append(out, x.iv)
		} else if n > 0 {
			lo, hi := x.iv.lo, x.iv.hi
			m := midpoint(lo, hi)
			s := evaluate(c, m)
			one := n == 1
			if count(s, x.b) > 0 {
				todo = append(todo, cell{interval{m, hi}, s, x.b, one, x.xr})
			}
			if s.root {
				todo = append(todo, cell{interval{m, m}, s, s, true, true})
			}
			if count(x.a, s) > 0 {
				todo = append(todo, cell{interval{lo, m}, x.a, s, x.xl, one})
			}
		}
	}
	return out
}
func refine(f P, x interval) interval {
	c := chain(f)
	a, b := evaluate(c, x.lo), evaluate(c, x.hi)
	if a.root {
		return interval{x.lo, x.lo}
	}
	if b.root {
		return interval{x.hi, x.hi}
	}
	if a.v-b.v != 1 {
		panic("invalid isolator")
	}
	target := new(big.Rat).SetFrac(z(1), zp(z(2), 64))
	for qs(x.hi, x.lo).Cmp(target) > 0 {
		m := midpoint(x.lo, x.hi)
		s := evaluate(c, m)
		if s.root {
			return interval{m, m}
		}
		if count(a, s) == 1 {
			x.hi = m
		} else {
			x.lo = m
			a = s
		}
	}
	return x
}
func sturm() int64 {
	f := P{z(1)}
	for n := int64(20); n > 0; n-- {
		g := make(P, len(f)+1)
		copy(g, f)
		g[len(f)] = z(0)
		for i := 1; i < len(g); i++ {
			g[i] = zs(g[i], zm(z(n), f[i-1]))
		}
		f = g
	}
	u := P{z(1), z(0), z(0), z(0), z(0), z(0), z(0), z(0), z(-10000), z(200), z(-1)}
	h := int64(17)
	for _, p := range []P{f, u} {
		iv := isolate(p)
		h = mix(h, int64(len(iv)))
		for _, x := range iv {
			r := refine(p, x)
			h = digestQ(digestQ(h, r.lo), r.hi)
		}
	}
	return h
}
func coeffs(seed int64) P {
	a := make(P, 21)
	for i := range a {
		seed = (seed*48271 + 19) % mod
		c := seed%19 - 9
		if i == 0 && c == 0 {
			c = 1
		}
		a[i] = z(c)
	}
	return a
}
func gcdResultant() int64 {
	h := int64(17)
	for i := int64(0); i < 100; i++ {
		a, b := coeffs(i+1), coeffs(i+200)
		c := gcd(a, b)
		h = mix(h, int64(len(c)))
		for j := len(c) - 1; j >= 0; j-- {
			h = digestQ(h, new(big.Rat).SetFrac(c[j], c[0]))
		}
		h = digestQ(h, qz(sylvester(a, b)))
	}
	return h
}

type M [4]int
type term struct {
	m M
	q Q
}
type poly []term
type entry struct {
	p poly
	s int
}
type job struct {
	i, j, s int
	m       M
}

func degree(m M) int { return m[0] + m[1] + m[2] + m[3] }
func divides(a, b M) bool {
	for i, e := range a {
		if e > b[i] {
			return false
		}
	}
	return true
}
func compare(a, b M, lex bool) int {
	if lex {
		for i, e := range a {
			if e != b[i] {
				return e - b[i]
			}
		}
	} else {
		if d := degree(a) - degree(b); d != 0 {
			return d
		}
		for i := 3; i >= 0; i-- {
			if a[i] != b[i] {
				return b[i] - a[i]
			}
		}
	}
	return 0
}
func sep(a, b M, op int) M {
	c := M{}
	for i, x := range a {
		switch op {
		case 0:
			c[i] = x + b[i]
		case 1:
			c[i] = x - b[i]
		default:
			c[i] = max(x, b[i])
		}
	}
	return c
}
func shift(a poly, m M, c Q) poly {
	b := make(poly, len(a))
	for i, x := range a {
		b[i] = term{sep(x.m, m, 0), qm(x.q, c)}
	}
	return b
}
func merge(a, b poly, lex bool) poly {
	r := make(poly, 0, len(a)+len(b))
	i, j := 0, 0
	for i < len(a) && j < len(b) {
		x, y := a[i], b[j]
		d := compare(x.m, y.m, lex)
		if d > 0 {
			r = append(r, x)
			i++
		} else if d < 0 {
			r = append(r, y)
			j++
		} else {
			q := qadd(x.q, y.q)
			if q.Sign() != 0 {
				r = append(r, term{x.m, q})
			}
			i++
			j++
		}
	}
	r = append(r, a[i:]...)
	return append(r, b[j:]...)
}
func primitive(a poly) poly {
	d := z(1)
	for _, x := range a {
		d = lcm(d, x.q.Denom())
	}
	v := make(P, len(a))
	for i, x := range a {
		v[i] = zm(x.q.Num(), zd(d, x.q.Denom()))
	}
	v = prim(v)
	r := make(poly, len(a))
	for i, x := range a {
		r[i] = term{x.m, qz(v[i])}
	}
	return r
}
func normal(f poly, bs []entry, lex bool, sugar, skip int) (poly, int) {
	r := poly{}
	for len(f) > 0 {
		a := f[0]
		f = f[1:]
		i := 0
		for i < len(bs) && (i == skip || !divides(bs[i].p[0].m, a.m)) {
			i++
		}
		if i == len(bs) {
			r = append(r, a)
		} else {
			b := bs[i]
			d := sep(a.m, b.p[0].m, 1)
			sugar = max(sugar, b.s+degree(d))
			f = merge(f, shift(b.p[1:], d, qn(qd(a.q, b.p[0].q))), lex)
		}
	}
	return r, sugar
}
func key(i, j int) int { return min(i, j)*256 + max(i, j) }
func basis(gs []poly, lex bool) []poly {
	bs, qs0, done := []entry{}, []job{}, make(map[int]bool)
	install := func(f poly, s int) {
		j := len(bs)
		bs = append(bs, entry{primitive(f), s})
		b := f[0].m
		for i, r := range bs[:j] {
			a := r.p[0].m
			m := sep(a, b, 2)
			h := degree(m) + max(r.s-degree(a), s-degree(b))
			k := sort.Search(len(qs0), func(i int) bool { return qs0[i].s > h })
			qs0 = append(qs0, job{})
			copy(qs0[k+1:], qs0[k:])
			qs0[k] = job{i, j, h, m}
		}
	}
	for _, f := range gs {
		sort.Slice(f, func(i, j int) bool { return compare(f[i].m, f[j].m, lex) > 0 })
		s := 0
		for _, x := range f {
			s = max(s, degree(x.m))
		}
		install(f, s)
	}
	for len(qs0) > 0 {
		j := qs0[0]
		qs0 = qs0[1:]
		x, y := bs[j.i].p, bs[j.j].p
		a, b := x[0], y[0]
		skip := degree(a.m)+degree(b.m) == degree(j.m)
		if !skip {
			for k, r := range bs {
				if k != j.i && k != j.j && done[key(k, j.i)] && done[key(k, j.j)] && divides(r.p[0].m, j.m) {
					skip = true
					break
				}
			}
		}
		done[key(j.i, j.j)] = true
		if skip {
			continue
		}
		d := zg(a.q.Num(), b.q.Num())
		sp := merge(shift(x[1:], sep(j.m, a.m, 1), qz(zd(b.q.Num(), d))), shift(y[1:], sep(j.m, b.m, 1), qz(zd(zn(a.q.Num()), d))), lex)
		rem, s := normal(primitive(sp), bs, lex, j.s, -1)
		if len(rem) == 0 {
			continue
		}
		if degree(rem[0].m) == 0 {
			return []poly{{{M{}, qa(1)}}}
		}
		install(rem, s)
	}
	ms := []entry{}
	for i, r := range bs {
		skip := false
		a := r.p[0].m
		for j, x := range bs {
			b := x.p[0].m
			if i != j && divides(b, a) && (j < i || a != b) {
				skip = true
				break
			}
		}
		if !skip {
			ms = append(ms, r)
		}
	}
	out := make([]poly, len(ms))
	for i, x := range ms {
		r, _ := normal(x.p, ms, lex, x.s, i)
		c := r[0].q
		for j := range r {
			r[j].q = qd(r[j].q, c)
		}
		out[i] = r
	}
	sort.Slice(out, func(i, j int) bool { return compare(out[i][0].m, out[j][0].m, lex) > 0 })
	return out
}
func row(s string) poly {
	out := poly{}
	for _, x := range strings.Fields(s) {
		a, b, _ := strings.Cut(x, ":")
		m := M{}
		for i, e := range a {
			m[i] = int(e - '0')
		}
		n, err := strconv.ParseInt(b, 10, 64)
		if err != nil {
			panic(err)
		}
		out = append(out, term{m, qa(n)})
	}
	return out
}
func groebner() int64 {
	f := [][]string{
		{"1000:1 0100:1 0010:1 0001:1", "1100:1 0110:1 1001:1 0011:1", "1110:1 1101:1 1011:1 0111:1", "1111:1 0000:-1"},
		{"1000:1 0100:2 0010:2 0001:2 0000:-1", "2000:1 0200:2 0020:2 0002:2 1000:-1", "1100:2 0110:2 0011:2 0100:-1", "0200:1 1010:2 0101:2 0010:-1"},
		{"20:1 02:1 00:-1", "20:2 11:1 02:3 00:-2"},
	}
	h := int64(17)
	for i, x := range f {
		gs := make([]poly, len(x))
		for j, p := range x {
			gs[j] = row(p)
		}
		bs := basis(gs, i == 2)
		h = mix(h, int64(len(bs)))
		for _, p := range bs {
			h = mix(h, int64(len(p)))
			for _, t := range p {
				n := 4
				if i == 2 {
					n = 2
				}
				for _, e := range t.m[:n] {
					h = mix(h, int64(e))
				}
				h = digestQ(h, t.q)
			}
		}
	}
	return h
}
func main() {
	var times, sums [3]int64
	for i, f := range []func() int64{sturm, gcdResultant, groebner} {
		t := time.Now()
		sums[i] = f()
		times[i] = time.Since(t).Nanoseconds()
	}
	fmt.Println(times[0], times[1], times[2], sums[0], sums[1], sums[2])
}
