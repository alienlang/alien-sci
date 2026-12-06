// Six-language SMT workload reference. See README.md for shared case generation.
package main

import (
	"fmt"
	"os"
)

func root(p *[400]int, x int) int {
	for p[x] != x {
		x = p[x]
	}
	return x
}
func merge(p *[400]int, a, b int) bool {
	x, y := root(p, a), root(p, b)
	p[y] = x
	return x != y
}

type triple struct{ a, b, c int }

func euf(k int) bool {
	var p [400]int
	for i := range p {
		p[i] = i
	}
	merge(&p, 0, 1)
	var sig [132]triple
	for i, prev := 0, 0; i < 66; i++ {
		x := 4 + 6*i
		merge(&p, x, x+1)
		merge(&p, x, x+2)
		if !(k%2 == 1 && i == 65) {
			merge(&p, x+1, x+3)
			merge(&p, x+2, x+3)
		}
		sig[2*i] = triple{x, prev, x + 4}
		sig[2*i+1] = triple{x + 3, prev + 1, x + 5}
		prev = x + 4
	}
	for {
		changed := false
		for i, s := range sig {
			for _, t := range sig[:i] {
				if root(&p, s.a) == root(&p, t.a) && root(&p, s.b) == root(&p, t.b) {
					changed = merge(&p, s.c, t.c) || changed
				}
			}
		}
		if !changed {
			return root(&p, 398) != root(&p, 399)
		}
	}
}
func step(s *uint32) uint32 { *s = *s*1664525 + 1013904223; return *s }
func pot(i, k int) int      { return (19*i+k)%11 - 5 }
func lra(k int) bool {
	s := uint32(k) + 1
	var es [24]triple
	for i := range es {
		if k%2 == 1 && i >= 22 {
			if i == 22 {
				es[i] = triple{0, 1, 0}
			} else {
				es[i] = triple{1, 0, -1}
			}
		} else {
			u := int(step(&s)>>16) % 12
			v := (u + 1 + int(step(&s)>>16)%11) % 12
			c := step(&s)
			extra := int((c >> 16) & 3)
			w := 65536 * (pot(v, k) - pot(u, k) + extra)
			if extra > 0 && ((c>>20)&1) == 1 {
				w--
			}
			es[i] = triple{u, v, w}
		}
	}
	var d [12]int
	for i := 0; i < 12; i++ {
		changed := false
		for _, e := range es {
			if d[e.a]+e.c < d[e.b] {
				d[e.b] = d[e.a] + e.c
				changed = true
			}
		}
		if !changed {
			return true
		}
	}
	return false
}
func combined(k int) bool {
	a, c, gap := k%7, (5*k)%11, (k/3)%4
	b, d := a+2+(k/4)%3, c+1+(k/5)%4
	for _, x := range []int{d - b, c - b, d - a} {
		if x > 0 && x >= gap {
			return true
		}
	}
	return false
}
func main() {
	if len(os.Args) != 2 {
		os.Exit(2)
	}
	phase := os.Args[1]
	var n int
	var solve func(int) bool
	switch phase {
	case "euf":
		n, solve = 50, euf
	case "lra":
		n, solve = 100, lra
	case "combined":
		n, solve = 40, combined
	default:
		os.Exit(2)
	}
	var count int
	h := uint32(2166136261)
	for i := 0; i < n; i++ {
		if solve(i) {
			count++
			h ^= 1
		}
		h *= 16777619
	}
	fmt.Printf("%s %d %d %d\n", phase, n, count, h)
}
