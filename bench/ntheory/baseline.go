// Matched segmented wheel, Lehmer counting and Brent factorization.
package main

import (
	"bufio"
	"fmt"
	"math"
	"math/bits"
	"os"
	"time"
)

var wheel = [...]int{1, 7, 11, 13, 17, 19, 23, 29}
var mask = [...]uint8{0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 4, 0, 8, 0, 0, 0, 16, 0, 32, 0, 0, 0, 64, 0, 0, 0, 0, 0, 128}

const bound = 500000
const period = 30030

func root(x uint64) int {
	r := uint64(math.Sqrt(float64(x)))
	if r*r > x {
		return int(r - 1)
	}
	if (r+1)*(r+1) <= x {
		return int(r + 1)
	}
	return int(r)
}
func cube(x uint64) int {
	r := uint64(1) << ((bits.Len64(x) + 2) / 3)
	for {
		y := (2*r + x/(r*r)) / 3
		if y >= r {
			return int(r)
		}
		r = y
	}
}
func basePrimes(n int) []uint32 {
	odd := make([]uint8, n/2+1)
	for p := 3; p*p <= n; p += 2 {
		if odd[p/2] == 0 {
			for i := p * p / 2; i < len(odd); i += p {
				odd[i] = 1
			}
		}
	}
	end, k := (n+1)/2, 1
	for i := 1; i < end; i++ {
		k += 1 - int(odd[i])
	}
	out := make([]uint32, k)
	out[0] = 2
	k = 1
	for i := 1; i < end; i++ {
		if odd[i] == 0 {
			out[k] = uint32(2*i + 1)
			k++
		}
	}
	return out
}
func sievePass(n int, ps []uint32, out []uint32) int {
	pos := 3
	if out != nil {
		out[0], out[1], out[2] = 2, 3, 5
	}
	end := n/30 + 1
	for base := 0; base < end; base += 4096 {
		size := min(4096, end-base)
		var v [4096]uint8
		for _, p0 := range ps[3:] {
			p := int(p0)
			first := max(p, (base*30+p-1)/p)
			z := first % 30
			for _, r := range wheel {
				d := r - z
				if d < 0 {
					d += 30
				}
				x := p * (first + d)
				b := mask[x%30]
				for j := x/30 - base; j < size; j += p {
					v[j] |= b
				}
			}
		}
		if base == 0 {
			v[0] |= 1
		}
		if base+size == end {
			for i, r := range wheel {
				if (end-1)*30+r > n {
					v[size-1] |= 1 << i
				}
			}
		}
		if out == nil {
			for _, b := range v[:size] {
				pos += 8 - bits.OnesCount8(b)
			}
		} else {
			for j, b := range v[:size] {
				if b != 255 {
					for k, r := range wheel {
						if b&(1<<k) == 0 {
							out[pos] = uint32((base+j)*30 + r)
							pos++
						}
					}
				}
			}
		}
	}
	return pos
}
func sieve(n int) []uint32 {
	ps := basePrimes(root(uint64(n)))
	out := make([]uint32, sievePass(n, ps, nil))
	if sievePass(n, ps, out) != len(out) {
		panic("sieve size mismatch")
	}
	return out
}

type tables struct{ ps, pi, ph []uint32 }

func (t tables) phi(x uint64, a int) uint64 {
	if x <= 1 || a == 0 {
		return x
	}
	if a <= 6 {
		b := a * period
		return uint64(t.ph[b+period-1])*(x/period) + uint64(t.ph[b+int(x%period)])
	}
	p := uint64(t.ps[a-1])
	if x <= p {
		return 1
	}
	if x <= bound && x < p*p {
		return uint64(t.pi[x]) + 1 - uint64(a)
	}
	return t.phi(x, a-1) - t.phi(x/p, a-1)
}
func (t tables) lehmer(x uint64) uint64 {
	if x <= bound {
		return uint64(t.pi[x])
	}
	r := root(x)
	a, b, c := int(t.pi[root(uint64(r))]), int(t.pi[r]), int(t.pi[cube(x)])
	sum := t.phi(x, a) + uint64((b+a-2)*(b-a+1)/2)
	for i := a; i < b; i++ {
		w := x / uint64(t.ps[i])
		sum -= t.lehmer(w)
		if i < c {
			for j, end := i, int(t.pi[root(w)]); j < end; j++ {
				sum -= t.lehmer(w/uint64(t.ps[j])) - uint64(j)
			}
		}
	}
	return sum
}
func primePi(n uint64) uint64 {
	ps := basePrimes(bound)
	pi := make([]uint32, bound+1)
	ph := make([]uint32, 7*period)
	for i, k := 2, 0; i <= bound; i++ {
		if k < len(ps) && uint32(i) == ps[k] {
			k++
		}
		pi[i] = uint32(k)
	}
	for x := 0; x < period; x++ {
		ph[x] = uint32(x)
	}
	for a := 1; a <= 6; a++ {
		p := int(ps[a-1])
		b := (a - 1) * period
		for x := 0; x < period; x++ {
			ph[b+period+x] = ph[b+x] - ph[b+x/p]
		}
	}
	return (tables{ps, pi, ph}).lehmer(n)
}
func mul(a, b, n uint64) uint64 { hi, lo := bits.Mul64(a, b); _, r := bits.Div64(hi, lo, n); return r }
func gcd(a, b uint64) uint64 {
	for b != 0 {
		a, b = b, a%b
	}
	return a
}
func step(y, c, n uint64) uint64 {
	z := mul(y, y, n) + c
	if z >= n {
		return z - n
	}
	return z
}
func diff(x, y uint64) uint64 {
	if x > y {
		return x - y
	}
	return y - x
}
func rho(n, s uint64) uint64 {
	y, c, fuel := (s+1)%n, (2*s+1)%n, 131072
	for span := 1; span < fuel; span *= 2 {
		x := y
		for i := 0; i < span; i++ {
			y = step(y, c, n)
		}
		fuel -= span
		for left := span; left > 0 && fuel > 0; {
			k := min(left, fuel, 64)
			saved, q := y, uint64(1)
			for i := 0; i < k; i++ {
				y = step(y, c, n)
				q = mul(q, diff(x, y), n)
			}
			fuel -= k
			left -= k
			d := gcd(q, n)
			if d == n {
				for i := 0; i < k && i < fuel; i++ {
					saved = step(saved, c, n)
					d = gcd(diff(x, saved), n)
					if d == n {
						return 0
					}
					if d > 1 {
						return d
					}
				}
				return 0
			}
			if d > 1 {
				return d
			}
		}
	}
	return 0
}
func factors(n uint64, row [4]uint64) uint64 {
	if n > 1 && (n == row[1] || n == row[2] || n == row[3]) {
		return n
	}
	for s := uint64(1); s <= 16; s++ {
		d := rho(n, s)
		if d > 1 && d < n && n%d == 0 {
			return factors(d, row) + factors(n/d, row)
		}
	}
	panic("unsplit composite")
}
func main() {
	file, err := os.Open(os.Args[1])
	if err != nil {
		panic(err)
	}
	in := bufio.NewReader(file)
	var rows [200][4]uint64
	for i := range rows {
		x := &rows[i]
		k, e := fmt.Fscan(in, &x[0], &x[1], &x[2], &x[3])
		if e != nil || k != 4 || x[0] != x[1]*x[2]*x[3] {
			panic("bad corpus")
		}
	}
	if err := file.Close(); err != nil {
		panic(err)
	}
	t := time.Now()
	ps := sieve(10000000)
	a := time.Since(t).Nanoseconds()
	var sum uint64
	for _, v := range ps {
		sum += uint64(v)
	}
	t = time.Now()
	pi := primePi(1000000000)
	b := time.Since(t).Nanoseconds()
	t = time.Now()
	var f uint64
	for _, r := range rows {
		f += factors(r[0], r)
	}
	c := time.Since(t).Nanoseconds()
	fmt.Printf("%d %d %d %d:%d %d %d\n", a, b, c, len(ps), sum, pi, f)
}
