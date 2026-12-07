// Benchmark Algorithm X on contiguous seven-word records.
package main

import (
	"bufio"
	"fmt"
	"os"
	"time"
)

const (
	left = iota
	right
	up
	down
	column
	rowID
	size
	width
)

type node [width]int32
type matrix struct {
	p, c      int
	off, cols []int32
}

func cover(a []node, c int32) {
	a[a[c][left]][right], a[a[c][right]][left] = a[c][right], a[c][left]
	for i := a[c][down]; i != c; i = a[i][down] {
		for j := a[i][right]; j != i; j = a[j][right] {
			u, d, h := a[j][up], a[j][down], a[j][column]
			a[u][down], a[d][up] = d, u
			a[h][size]--
		}
	}
}

func uncover(a []node, c int32) {
	for i := a[c][up]; i != c; i = a[i][up] {
		for j := a[i][left]; j != i; j = a[j][left] {
			u, d, h := a[j][up], a[j][down], a[j][column]
			a[u][down], a[d][up] = j, j
			a[h][size]++
		}
	}
	a[a[c][left]][right], a[a[c][right]][left] = c, c
}

func search(a []node) uint64 {
	c := a[0][right]
	if c == 0 {
		return 1
	}
	for h := a[c][right]; h != 0 && a[c][size] != 0; h = a[h][right] {
		if a[h][size] < a[c][size] {
			c = h
		}
	}
	if a[c][size] == 0 {
		return 0
	}
	cover(a, c)
	var total uint64
	for r := a[c][down]; r != c; r = a[r][down] {
		for j := a[r][right]; j != r; j = a[j][right] {
			cover(a, a[j][column])
		}
		total += search(a)
		for j := a[r][left]; j != r; j = a[j][left] {
			uncover(a, a[j][column])
		}
	}
	uncover(a, c)
	return total
}

func solve(q matrix) uint64 {
	a := make([]node, q.c+len(q.cols)+1)
	for i := 0; i <= q.c; i++ {
		l, r := i, i
		if i == 0 {
			l = q.p
		} else if i <= q.p {
			l = i - 1
		}
		if i < q.p {
			r = i + 1
		} else if i == q.p {
			r = 0
		}
		a[i] = node{int32(l), int32(r), int32(i), int32(i), 0, 0, 0}
	}
	x := int32(q.c + 1)
	for row := range q.off[:len(q.off)-1] {
		cols := q.cols[q.off[row]:q.off[row+1]]
		base := x
		for j, y := range cols {
			c := y + 1
			u := a[c][up]
			l, r := x-1, x+1
			if j == 0 {
				l = base + int32(len(cols)) - 1
			}
			if j+1 == len(cols) {
				r = base
			}
			a[x] = node{l, r, u, c, c, int32(row), 0}
			a[u][down], a[c][up] = x, x
			a[c][size]++
			x++
		}
	}
	return search(a)
}

func main() {
	f, err := os.Open(os.Args[1])
	if err != nil {
		panic(err)
	}
	defer f.Close()
	r := bufio.NewReader(f)
	next := func() int {
		var v int
		if _, e := fmt.Fscan(r, &v); e != nil {
			panic(e)
		}
		return v
	}
	qs := make([]matrix, next())
	for i := range qs {
		p, c, rows, used := next(), next(), next(), next()
		off, cols := make([]int32, rows+1), make([]int32, 0, used)
		for j := 0; j < rows; j++ {
			for k := next(); k > 0; k-- {
				cols = append(cols, int32(next()))
			}
			off[j+1] = int32(len(cols))
		}
		if len(cols) != used {
			panic("invalid DLX fixture")
		}
		qs[i] = matrix{p, c, off, cols}
	}
	ans := make([]uint64, len(qs))
	start := time.Now()
	for i, q := range qs {
		ans[i] = solve(q)
	}
	fmt.Println(time.Since(start).Nanoseconds())
	for i, x := range ans {
		if i != 0 {
			fmt.Print(" ")
		}
		fmt.Print(x)
	}
	fmt.Println()
}
