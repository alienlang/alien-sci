// bench/cas/baseline.go -- Go arm (math/big) of the exact-arithmetic benchmark: w1 (28-digit HALF_EVEN decimal
// accounting on a big.Int coefficient/exponent decimal following Python's decimal algorithms) and w3 (exact
// Hilbert H_12 solve with big.Rat and Fraction.limit_denominator on big.Int). Prints the same result lines as
// bench/cas/bench_cas.aln and kernel_ns=<best of reps>.
// Usage: baseline_go <w1|w3> [reps]
package main

import (
	"fmt"
	"math/big"
	"os"
	"strconv"
	"strings"
	"time"
)

// dec is (-1)^neg * coef * 10^exp with coef >= 0.
type dec struct {
	neg  bool
	coef *big.Int
	exp  int
}

var ten = big.NewInt(10)

func pow10(k int) *big.Int { return new(big.Int).Exp(ten, big.NewInt(int64(k)), nil) }

func ndigits(c *big.Int) int {
	if c.Sign() == 0 {
		return 1
	}
	return len(c.String())
}

// roundHalfEven rounds coef to keep leading digits (keep < nd) with ties to even.
func roundHalfEven(c *big.Int, drop int) *big.Int {
	p := pow10(drop)
	q, r := new(big.Int).QuoRem(c, p, new(big.Int))
	if r.Sign() == 0 {
		return q
	}
	twice := new(big.Int).Lsh(r, 1)
	cmp := twice.Cmp(p)
	if cmp > 0 || (cmp == 0 && q.Bit(0) == 1) {
		q.Add(q, big.NewInt(1))
	}
	return q
}

// fix rounds to prec digits (no exponent limits are reached by the workload).
func fix(d dec, prec int) dec {
	nd := ndigits(d.coef)
	if nd <= prec {
		return d
	}
	q := roundHalfEven(d.coef, nd-prec)
	e := d.exp + nd - prec
	if ndigits(q) > prec {
		q.Quo(q, ten)
		e++
	}
	return dec{d.neg, q, e}
}

func parse(s string) dec {
	neg := strings.HasPrefix(s, "-")
	s = strings.TrimPrefix(s, "-")
	e := 0
	if i := strings.IndexByte(s, '.'); i >= 0 {
		e = -(len(s) - i - 1)
		s = s[:i] + s[i+1:]
	}
	c, _ := new(big.Int).SetString(s, 10)
	return dec{neg, c, e}
}

func signed(d dec) *big.Int {
	if d.neg {
		return new(big.Int).Neg(d.coef)
	}
	return new(big.Int).Set(d.coef)
}

func fromSigned(v *big.Int, e int) dec {
	return dec{v.Sign() < 0, new(big.Int).Abs(v), e}
}

func add(a, b dec, prec int) dec {
	e := a.exp
	if b.exp < e {
		e = b.exp
	}
	x := new(big.Int).Mul(signed(a), pow10(a.exp-e))
	y := new(big.Int).Mul(signed(b), pow10(b.exp-e))
	return fix(fromSigned(x.Add(x, y), e), prec)
}

func mul(a, b dec, prec int) dec {
	return fix(dec{a.neg != b.neg, new(big.Int).Mul(a.coef, b.coef), a.exp + b.exp}, prec)
}

// div follows Python's Decimal.__truediv__ for nonzero operands.
func div(a, b dec, prec int) dec {
	shift := ndigits(b.coef) - ndigits(a.coef) + prec + 1
	e := a.exp - b.exp - shift
	num, den := new(big.Int).Set(a.coef), new(big.Int).Set(b.coef)
	if shift >= 0 {
		num.Mul(num, pow10(shift))
	} else {
		den.Mul(den, pow10(-shift))
	}
	q, r := new(big.Int).QuoRem(num, den, new(big.Int))
	if r.Sign() != 0 {
		if new(big.Int).Mod(q, big.NewInt(5)).Sign() == 0 {
			q.Add(q, big.NewInt(1))
		}
	} else {
		ideal := a.exp - b.exp
		for e < ideal {
			m := new(big.Int).Mod(q, ten)
			if m.Sign() != 0 {
				break
			}
			q.Quo(q, ten)
			e++
		}
	}
	return fix(dec{a.neg != b.neg, q, e}, prec)
}

// quantize rescales to exponent e with ties to even.
func quantize(a dec, e int) dec {
	if a.exp >= e {
		return dec{a.neg, new(big.Int).Mul(a.coef, pow10(a.exp-e)), e}
	}
	return dec{a.neg, roundHalfEven(a.coef, e-a.exp), e}
}

// sci is Python's str(Decimal).
func sci(d dec) string {
	ds := d.coef.String()
	left := d.exp + len(ds)
	sign := ""
	if d.neg {
		sign = "-"
	}
	if d.exp <= 0 && left > -6 {
		if left <= 0 {
			return sign + "0." + strings.Repeat("0", -left) + ds
		}
		if left >= len(ds) {
			return sign + ds
		}
		return sign + ds[:left] + "." + ds[left:]
	}
	m := ds[:1]
	if len(ds) > 1 {
		m += "." + ds[1:]
	}
	return fmt.Sprintf("%s%sE%+d", sign, m, left-1)
}

func w1() string {
	rate, three := parse("0.0825"), parse("3")
	total, share := parse("0"), parse("0")
	for i := 0; i < 71429; i++ {
		price := parse(fmt.Sprintf("%d.%02d", (i*7919)%100000, (i*31)%100))
		qty := dec{false, big.NewInt(int64(i%50 + 1)), 0}
		line := mul(price, qty, 28)
		tax := quantize(mul(line, rate, 28), -2)
		share = div(add(line, tax, 28), three, 28)
		total = add(total, quantize(share, -2), 28)
	}
	return "W1 total=" + sci(total) + " last=" + sci(share)
}

func ratStr(r *big.Rat) string {
	if r.IsInt() {
		return r.Num().String()
	}
	return r.Num().String() + "/" + r.Denom().String()
}

func hilbert() ([][]*big.Rat, []*big.Rat) {
	h := make([][]*big.Rat, 12)
	b := make([]*big.Rat, 12)
	for i := range h {
		h[i] = make([]*big.Rat, 12)
		b[i] = new(big.Rat)
		for j := range h[i] {
			h[i][j] = big.NewRat(1, int64(i+j+1))
			b[i].Add(b[i], new(big.Rat).Mul(h[i][j], big.NewRat(int64(j+1), 1)))
		}
	}
	return h, b
}

func solve(a [][]*big.Rat, b []*big.Rat) []*big.Rat {
	n := len(a)
	m := make([][]*big.Rat, n)
	for i := range a {
		m[i] = make([]*big.Rat, n+1)
		for j := 0; j < n; j++ {
			m[i][j] = new(big.Rat).Set(a[i][j])
		}
		m[i][n] = new(big.Rat).Set(b[i])
	}
	for c := 0; c < n; c++ {
		p := c
		for m[p][c].Sign() == 0 {
			p++
		}
		m[c], m[p] = m[p], m[c]
		piv := new(big.Rat).Set(m[c][c])
		for k := range m[c] {
			m[c][k].Quo(m[c][k], piv)
		}
		for r := 0; r < n; r++ {
			if r != c && m[r][c].Sign() != 0 {
				f := new(big.Rat).Set(m[r][c])
				for k := range m[r] {
					m[r][k].Sub(m[r][k], new(big.Rat).Mul(f, m[c][k]))
				}
			}
		}
	}
	x := make([]*big.Rat, n)
	for i := range x {
		x[i] = m[i][n]
	}
	return x
}

func det(a [][]*big.Rat) *big.Rat {
	n := len(a)
	m := make([][]*big.Rat, n)
	for i := range a {
		m[i] = make([]*big.Rat, n)
		for j := range a[i] {
			m[i][j] = new(big.Rat).Set(a[i][j])
		}
	}
	d := big.NewRat(1, 1)
	for c := 0; c < n; c++ {
		p := c
		for m[p][c].Sign() == 0 {
			p++
		}
		if p != c {
			m[c], m[p] = m[p], m[c]
			d.Neg(d)
		}
		d.Mul(d, m[c][c])
		for r := c + 1; r < n; r++ {
			f := new(big.Rat).Quo(m[r][c], m[c][c])
			for k := c; k < n; k++ {
				m[r][k].Sub(m[r][k], new(big.Rat).Mul(f, m[c][k]))
			}
		}
	}
	return d
}

// limitDenom is Python's Fraction.limit_denominator on a reduced num/den.
func limitDenom(n0, d0, maxd *big.Int) (*big.Int, *big.Int) {
	if d0.Cmp(maxd) <= 0 {
		return n0, d0
	}
	p0, q0, p1, q1 := big.NewInt(0), big.NewInt(1), big.NewInt(1), big.NewInt(0)
	n, d := new(big.Int).Set(n0), new(big.Int).Set(d0)
	for {
		a := new(big.Int).Div(n, d)
		q2 := new(big.Int).Add(q0, new(big.Int).Mul(a, q1))
		if q2.Cmp(maxd) > 0 {
			break
		}
		p0, q0, p1, q1 = p1, q1, new(big.Int).Add(p0, new(big.Int).Mul(a, p1)), q2
		n, d = d, new(big.Int).Sub(n, new(big.Int).Mul(a, d))
	}
	k := new(big.Int).Div(new(big.Int).Sub(maxd, q0), q1)
	bq := new(big.Int).Add(q0, new(big.Int).Mul(k, q1))
	lhs := new(big.Int).Mul(new(big.Int).Mul(big.NewInt(2), d), bq)
	if lhs.Cmp(d0) <= 0 {
		return p1, q1
	}
	return new(big.Int).Add(p0, new(big.Int).Mul(k, p1)), bq
}

func w3() string {
	h, b := hilbert()
	var x []*big.Rat
	for r := 0; r < 20; r++ {
		x = solve(h, b)
	}
	parts := make([]string, len(x))
	for i, v := range x {
		parts[i] = ratStr(v)
	}
	base, _ := new(big.Int).SetString("31415926535897932384626433832795", 10)
	scale := new(big.Int).Exp(ten, big.NewInt(31), nil)
	sn, sd := new(big.Int), new(big.Int)
	for i := 1; i <= 10000; i++ {
		f := new(big.Rat).SetFrac(new(big.Int).Add(base, big.NewInt(int64(i)*1000003)), new(big.Int).Add(scale, big.NewInt(int64(i))))
		gn, gd := limitDenom(f.Num(), f.Denom(), big.NewInt(int64(1000000+i)))
		sn.Add(sn, gn)
		sd.Add(sd, gd)
	}
	return "W3 x=" + strings.Join(parts, " ") + " det=" + ratStr(det(h)) + " ld-num=" + sn.String() + " ld-den=" + sd.String()
}

func main() {
	w := "w1"
	reps := 3
	if len(os.Args) > 1 {
		w = os.Args[1]
	}
	if len(os.Args) > 2 {
		reps, _ = strconv.Atoi(os.Args[2])
	}
	fn := map[string]func() string{"w1": w1, "w3": w3}[w]
	if fn == nil {
		fmt.Println("SKIP unsupported workload")
		return
	}
	best := int64(-1)
	out := ""
	for r := 0; r < reps; r++ {
		t0 := time.Now()
		out = fn()
		dt := time.Since(t0).Nanoseconds()
		if best < 0 || dt < best {
			best = dt
		}
	}
	fmt.Println(out)
	fmt.Printf("kernel_ns=%d\n", best)
}
