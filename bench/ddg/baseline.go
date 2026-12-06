// Independent Go reference for the closed icosphere inputs.
package main

import (
	"bufio"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"time"
)

const tau = 2 * math.Pi

type vector [3]float64
type mesh struct {
	p  []vector
	tr []uint32
}
type lap struct {
	ptr, size, col   []int
	val, mass, angle []float64
	diffusion        float64
}
type curvature struct {
	l         lap
	h, k1, k2 []float64
}

func add(a, b vector) vector           { return vector{a[0] + b[0], a[1] + b[1], a[2] + b[2]} }
func sub(a, b vector) vector           { return vector{a[0] - b[0], a[1] - b[1], a[2] - b[2]} }
func scale(a vector, b float64) vector { return vector{a[0] * b, a[1] * b, a[2] * b} }
func dot(a, b vector) float64          { return (a[0]*b[0] + a[1]*b[1]) + a[2]*b[2] }
func cross(a, b vector) vector {
	return vector{a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}
}
func norm(a vector) float64 { return math.Sqrt(dot(a, a)) }

func load(path string) mesh {
	f, err := os.Open(path)
	if err != nil {
		panic(err)
	}
	defer f.Close()
	r := bufio.NewReader(f)
	var sizes [2]uint32
	if err = binary.Read(r, binary.LittleEndian, &sizes); err != nil {
		panic(err)
	}
	m := mesh{make([]vector, sizes[0]), make([]uint32, 3*sizes[1])}
	if err = binary.Read(r, binary.LittleEndian, m.p); err != nil {
		panic(err)
	}
	if err = binary.Read(r, binary.LittleEndian, m.tr); err != nil {
		panic(err)
	}
	return m
}

func (l lap) put(i, j int, v float64) {
	k, end := l.ptr[i], l.ptr[i]+l.size[i]
	for ; k < end && l.col[k] < j; k++ {
	}
	if k < end && l.col[k] == j {
		l.val[k] += v
		return
	}
	copy(l.col[k+1:end+1], l.col[k:end])
	copy(l.val[k+1:end+1], l.val[k:end])
	l.col[k], l.val[k] = j, v
	l.size[i]++
}

func assemble(m mesh) lap {
	n := len(m.p)
	l := lap{ptr: make([]int, n+1), size: make([]int, n), mass: make([]float64, n), angle: make([]float64, n)}
	for _, i := range m.tr {
		l.ptr[i+1] += 2
	}
	for i := range m.p {
		l.ptr[i+1] += 1 + l.ptr[i]
	}
	l.col = make([]int, l.ptr[n])
	l.val = make([]float64, l.ptr[n])
	length := 0.0
	for i := 0; i < len(m.tr); i += 3 {
		ids := [3]int{int(m.tr[i]), int(m.tr[i+1]), int(m.tr[i+2])}
		a, b, c := m.p[ids[0]], m.p[ids[1]], m.p[ids[2]]
		u, v, w := sub(b, a), sub(c, a), sub(c, b)
		ar := norm(cross(u, v))
		d := [3]float64{dot(u, v), -dot(u, w), dot(v, w)}
		s := [3]float64{dot(w, w), dot(v, v), dot(u, u)}
		q := [3]float64{d[0] / ar, d[1] / ar, d[2] / ar}
		length += math.Sqrt(s[2]) + math.Sqrt(s[0]) + math.Sqrt(s[1])
		for k, ii := range ids {
			j, h := (k+1)%3, (k+2)%3
			if d[k] < 0 {
				l.mass[ii] += .25 * ar
			} else if d[j] < 0 || d[h] < 0 {
				l.mass[ii] += .125 * ar
			} else {
				l.mass[ii] += (.125*s[j])*q[j] + (.125*s[h])*q[h]
			}
			l.angle[ii] += math.Atan2(ar, d[k])
			l.put(ii, ii, .5*(q[j]+q[h]))
			l.put(ids[j], ids[h], -.5*q[k])
			l.put(ids[h], ids[j], -.5*q[k])
		}
	}
	length /= float64(len(m.tr))
	l.diffusion = length * length
	return l
}

func geometry(m mesh) curvature {
	l := assemble(m)
	n := len(m.p)
	g := curvature{l, make([]float64, n), make([]float64, n), make([]float64, n)}
	for i, a := range m.p {
		var s vector
		for k := l.ptr[i]; k < l.ptr[i]+l.size[i]; k++ {
			s = add(s, scale(sub(m.p[l.col[k]], a), l.val[k]))
		}
		h := norm(s) / (2 * l.mass[i])
		r := math.Sqrt(math.Max(0, h*h-(tau-l.angle[i])/l.mass[i]))
		g.h[i], g.k1[i], g.k2[i] = h, h+r, h-r
	}
	return g
}

func inner(a, b []float64) float64 {
	s := 0.0
	for i, v := range a {
		s += v * b[i]
	}
	return s
}
func (l lap) apply(x, y []float64, a, b float64, pin int) {
	for i := range y {
		if i == pin {
			y[i] = x[i]
			continue
		}
		s := 0.0
		for k := l.ptr[i]; k < l.ptr[i]+l.size[i]; k++ {
			j := l.col[k]
			if j == pin {
				continue
			}
			v := a * l.val[k]
			if i == j {
				v += b * l.mass[i]
			}
			s += v * x[j]
		}
		y[i] = s
	}
}

func solve(l lap, x, b []float64, alpha, beta float64, pin int) {
	n := len(x)
	p, r, q, di := make([]float64, n), make([]float64, n), make([]float64, n), make([]float64, n)
	l.apply(x, q, alpha, beta, pin)
	rz := 0.0
	for i := range x {
		d := 0.0
		for k := l.ptr[i]; k < l.ptr[i]+l.size[i]; k++ {
			if l.col[k] == i {
				d = l.val[k]
			}
		}
		if i == pin {
			di[i] = 1
		} else {
			di[i] = 1 / (alpha*d + beta*l.mass[i])
		}
		r[i] = b[i] - q[i]
		p[i] = di[i] * r[i]
		rz += r[i] * p[i]
	}
	cut := 1e-26 * inner(b, b)
	for it := 0; inner(r, r) > cut; it++ {
		if it == 10000 {
			panic("PCG did not converge")
		}
		l.apply(p, q, alpha, beta, pin)
		a, next := rz/inner(p, q), 0.0
		for i := range x {
			x[i] += a * p[i]
			r[i] -= a * q[i]
			next += r[i] * (di[i] * r[i])
		}
		delta := next / rz
		rz = next
		for i := range p {
			p[i] = di[i]*r[i] + delta*p[i]
		}
	}
}

func heat(m mesh) []float64 {
	l := assemble(m)
	n := len(m.p)
	u, b, d := make([]float64, n), make([]float64, n), make([]float64, n)
	b[0] = 1
	solve(l, u, b, l.diffusion, 1, -1)
	b[0] = 0
	for k := 0; k < len(m.tr); k += 3 {
		i, j, h := m.tr[k], m.tr[k+1], m.tr[k+2]
		a, c := sub(m.p[j], m.p[i]), sub(m.p[h], m.p[i])
		n := cross(a, c)
		n = scale(n, 1/norm(n))
		g, q := cross(c, n), cross(n, a)
		z := add(scale(g, u[j]-u[i]), scale(q, u[h]-u[i]))
		mag := norm(z)
		if mag == 0 {
			continue
		}
		z = scale(z, -1/mag)
		y, w := .5*dot(g, z), .5*dot(q, z)
		b[i] -= y + w
		b[j] += y
		b[h] += w
	}
	b[0] = 0
	solve(l, d, b, 1, 0, 0)
	for i, v := range d {
		d[i] = math.Max(0, v)
	}
	return d
}

func flow(m mesh) []vector {
	m.p = append([]vector(nil), m.p...)
	x, b := make([]float64, len(m.p)), make([]float64, len(m.p))
	for i := 0; i < 5; i++ {
		l := assemble(m)
		for ax := 0; ax < 3; ax++ {
			for j, v := range m.p {
				x[j] = v[ax]
				b[j] = x[j] * l.mass[j]
			}
			solve(l, x, b, .0007, 1, -1)
			for j, v := range x {
				m.p[j][ax] = v
			}
		}
	}
	return m.p
}

func quant(x, scale float64) int64 { return int64(math.Round(x * scale)) }
func run(a, b mesh, report bool) {
	t0 := time.Now()
	g := geometry(a)
	t1 := time.Now()
	d := heat(b)
	t2 := time.Now()
	x := flow(b)
	t3 := time.Now()
	if !report {
		return
	}
	m, tr, k, h, k1, k2, dist, xyz := 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
	for i, v := range g.l.mass {
		w := float64(1 + i%17)
		m += v
		k += tau - g.l.angle[i]
		h += w * g.h[i]
		k1 += w * g.k1[i]
		k2 += w * g.k2[i]
		for j := g.l.ptr[i]; j < g.l.ptr[i]+g.l.size[i]; j++ {
			if g.l.col[j] == i {
				tr += g.l.val[j]
			}
		}
	}
	for i, v := range d {
		dist += float64(1+i%17) * v
		for j, a := range x[i] {
			xyz += float64(1+(3*i+j)%17) * math.Abs(a)
		}
	}
	fmt.Printf("%d %d %d %d:%d:%d:%d:%d:%d %d %d\n", t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(),
		quant(m, 1e8), quant(tr, 1e5), quant(k, 1e8), quant(h, 1e4), quant(k1, 1e4), quant(k2, 1e4), quant(dist, 1e5), quant(xyz, 1e5))
}

func main() { a, b := load(os.Args[1]), load(os.Args[2]); run(a, b, false); run(a, b, true) }
