// Go comparison kernel for the lane fixture in scene.aln.
package main

import (
	"fmt"
	"math"
	"sort"
)

const n, lanes, steps = 500, 124, 500
const dt = 1.0 / 60.0

type body struct {
	x, y, a, vx, vy, w, hx, hy float64
	movable                    bool
}

type bound struct {
	x0, x1, y0, y1 float64
	id             int
}

func scene(b *[n]body) {
	b[0] = body{x: 992, y: -.5, hx: 1000, hy: .5}
	b[1] = body{x: 992, y: 900.5, hx: 1000, hy: .5}
	b[2] = body{x: -8.5, y: 450, hx: .5, hy: 450}
	b[3] = body{x: 1992.5, y: 450, hx: .5, hy: 450}
	for i := 0; i < lanes; i++ {
		j, x := 4+4*i, float64(8+16*i)
		b[j] = body{x: x, y: .5 + .3*float64(i%7), hx: .5, hy: .5, movable: true}
		b[j+1] = body{x: x + 3, y: 400, w: .5 + .125*float64(i%9), hx: .7, hy: .45, movable: true}
		b[j+2] = body{x: x + 6, y: 90, hx: .5, hy: .5}
		b[j+3] = body{x: x + 6, y: 80, hx: .5, hy: .5, movable: true}
	}
}

func broadphase(b *[n]body, ids *[n]int) int {
	var bounds [n]bound
	for i, p := range b {
		x, y := p.hx, p.hy
		if p.w != 0 {
			c, s := math.Abs(math.Cos(p.a)), math.Abs(math.Sin(p.a))
			x, y = c*x+s*y, s*x+c*y
		}
		bounds[i] = bound{p.x - x, p.x + x, p.y - y, p.y + y, i}
	}
	sort.Slice(bounds[:], func(i, j int) bool {
		a, c := bounds[i], bounds[j]
		return a.x0 < c.x0 || (a.x0 == c.x0 && a.id < c.id)
	})
	count := 0
	for i, a := range bounds {
		for j := i + 1; j < n && bounds[j].x0 <= a.x1; j++ {
			c := bounds[j]
			if a.y0 > c.y1 || c.y0 > a.y1 || (!b[a.id].movable && !b[c.id].movable) {
				continue
			}
			other := -1
			if a.id == 0 {
				other = c.id
			} else if c.id == 0 {
				other = a.id
			}
			if other < 4 || (other-4)%4 != 0 {
				panic("unexpected contact")
			}
			ids[count] = other
			count++
		}
	}
	return count
}

func joints(b *[n]body, position bool) {
	for i := 0; i < lanes; i++ {
		a, p := b[6+4*i], &b[7+4*i]
		x, y := p.x-a.x, p.y-a.y
		if i%2 == 0 {
			d := math.Sqrt(x*x + y*y)
			nx, ny := x/d, y/d
			if position {
				e := .5 * (d - 10)
				p.x -= nx * e
				p.y -= ny * e
			} else {
				e := nx*p.vx + ny*p.vy
				p.vx -= nx * e
				p.vy -= ny * e
			}
		} else if position {
			p.x -= .5 * x
			p.y -= .5 * (y + 10)
		} else {
			p.vx, p.vy = 0, 0
		}
	}
}

func step(b *[n]body, cache *[n]float64) {
	var ids [n]int
	var impulses [n]float64
	for i := range b {
		if b[i].movable {
			b[i].vy += -10 * dt
		}
	}
	hits := ids[:broadphase(b, &ids)]
	for _, id := range hits {
		impulses[id] = cache[id]
		b[id].vy += impulses[id]
	}
	for k := 0; k < 8; k++ {
		for _, id := range hits {
			old := impulses[id]
			impulses[id] = math.Max(0, old-b[id].vy)
			b[id].vy += impulses[id] - old
		}
		joints(b, false)
	}
	for i := range b {
		p := &b[i]
		p.x += p.vx * dt
		p.y += p.vy * dt
		p.a += p.w * dt
	}
	for k := 0; k < 4; k++ {
		for _, id := range hits {
			p := &b[id]
			p.y += math.Min(.2, math.Max(0, -.35*((p.y-.5)+.002)))
		}
		joints(b, true)
	}
	*cache = impulses
}

func main() {
	var b [n]body
	var cache [n]float64
	scene(&b)
	for i := 0; i < steps; i++ {
		step(&b, &cache)
	}
	var h uint32
	for _, p := range b {
		for _, x := range [...]float64{p.x, p.y, p.a, p.vx, p.vy, p.w} {
			q := x*1000000 + math.Copysign(.5, x)
			h = h*65599 + uint32(int64(q))
		}
	}
	fmt.Printf("CHECKSUM=%d BODY_COUNT=%d STEPS=%d\n", h, n, steps)
}
