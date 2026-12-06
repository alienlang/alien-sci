// Specialized reference kernels for the CP benchmark (standard library only).
package main

import (
	"fmt"
	"math/bits"
	"os"
	"strings"
)

const mask = (1 << 30) - 1

func mix(h uint32, x int) uint32 { return ((h ^ uint32(x+17)) * 65599) & mask }
func box(i int) int              { return 3*(i/27) + i%9/3 }

func require(ok bool) {
	if !ok {
		panic("CP reference check failed")
	}
}

func sudoku(x *[81]int, r, c, b *[9]uint) bool {
	v, best, options := -1, 10, uint(0)
	for i, value := range x {
		if value != 0 {
			continue
		}
		m := 511 & ^(r[i/9] | c[i%9] | b[box(i)])
		count := bits.OnesCount(m)
		if count == 0 {
			return false
		}
		if count < best {
			v, best, options = i, count, m
		}
	}
	if v < 0 {
		return true
	}
	rr, cc, bb := v/9, v%9, box(v)
	for options != 0 {
		bit := options & -options
		options ^= bit
		x[v] = bits.TrailingZeros(bit) + 1
		r[rr] ^= bit
		c[cc] ^= bit
		b[bb] ^= bit
		if sudoku(x, r, c, b) {
			return true
		}
		r[rr] ^= bit
		c[cc] ^= bit
		b[bb] ^= bit
		x[v] = 0
	}
	return false
}

func sudokus() {
	data, err := os.ReadFile("bench/cp/sudoku.txt")
	require(err == nil)
	puzzles := strings.Split(strings.TrimSuffix(string(data), "\n"), "\n")
	require(len(puzzles) == 200)
	h := uint32(1)
	for _, puzzle := range puzzles {
		require(len(puzzle) == 81)
		var x [81]int
		var r, c, b [9]uint
		for i := range x {
			x[i] = int(puzzle[i]) - '0'
			require(x[i] >= 0 && x[i] <= 9)
			if x[i] != 0 {
				bit := uint(1) << (x[i] - 1)
				r[i/9] |= bit
				c[i%9] |= bit
				b[box(i)] |= bit
			}
		}
		require(sudoku(&x, &r, &c, &b))
		for i, v := range x {
			require(v >= 1 && v <= 9 && (puzzle[i] == '0' || int(puzzle[i])-'0' == v))
			for j := 0; j < i; j++ {
				require(v != x[j] || (i/9 != j/9 && i%9 != j%9 && box(i) != box(j)))
			}
			h = mix(h, v)
		}
	}
	fmt.Println("sudoku 200", h)
}

func verifyQueens(x []int) {
	for i, v := range x {
		require(v >= 0 && v < len(x))
		for j := 0; j < i; j++ {
			d := v - x[j]
			require(d != 0 && d != i-j && d != j-i)
		}
	}
}

func enumQueens(x []int, i int, rows, left, right uint, count *int, total *uint32) {
	if i == len(x) {
		verifyQueens(x)
		h := uint32(1)
		for _, v := range x {
			h = mix(h, v)
		}
		*count += 1
		*total = (*total + h) & mask
		return
	}
	for options := 2047 & ^(rows | left | right); options != 0; {
		bit := options & -options
		options ^= bit
		x[i] = bits.TrailingZeros(bit)
		enumQueens(x, i+1, rows|bit, (left|bit)<<1, (right|bit)>>1, count, total)
	}
}

func queens() {
	x := make([]int, 100)
	for i := 0; i < 50; i++ {
		x[i], x[i+50] = 2*i+1, 2*i
	}
	verifyQueens(x)
	count, total := 0, uint32(0)
	enumQueens(make([]int, 11), 0, 0, 0, 0, &count, &total)
	require(count == 2680)
	fmt.Println("queens 100", count, total)
}

func jobs() {
	h := uint32(1)
	for i := 0; i < 200; i++ {
		a, b, c, d := 1+i%3, 1+i/3%3, 1+i/9%3, 1+i/27%3
		best := 11
		for w := 0; w <= 6; w++ {
			for x := w + a; x <= 6; x++ {
				for y := 0; y <= 6; y++ {
					for z := y + c; z <= 6; z++ {
						end := x + b
						if z+d > end {
							end = z + d
						}
						if end < best && (w+a <= z || z+d <= w) && (x+b <= y || y+c <= x) {
							best = end
						}
					}
				}
			}
		}
		require(best <= 10)
		h = mix(h, best)
	}
	fmt.Println("job 200", h)
}

func main() {
	require(len(os.Args) == 2)
	switch os.Args[1] {
	case "sudoku":
		sudokus()
	case "queens":
		queens()
	case "job":
		jobs()
	default:
		panic("unknown CP workload")
	}
}
