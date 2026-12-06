// Independent Go reference: dense UKF and matrix-free pose-graph PCG.
package main

import (
	"fmt"
	"math"
	"os"
)

func dot(x, y []float64) (s float64) {
	for i, v := range x {
		s += v * y[i]
	}
	return
}

const spread = 2.94
const off = 0.5 / spread
const mid = 1 - 6/spread + (1 - 0.7*0.7 + 2)

type state [6]float64
type covar [6]state
type sigma [13]state

func motion(v state) state {
	x, y, u, w, a, b := v[0], v[1], v[2], v[3], v[4], v[5]
	return state{x + (0.1*u + 0.005*a), y + (0.1*w + 0.005*b), 0.99*u + 0.1*a, 0.99*w + 0.1*b, 0.98*a + 0.002*math.Sin(0.1*y), 0.98*b - 0.002*math.Sin(0.1*x)}
}
func observe(x state) state { return state{x[0] + 0.03*(x[1]*x[1]), x[1] + 0.015*math.Sin(x[0])} }
func points(x state, p covar, f func(state) state) (a, b sigma) {
	var l covar
	s := math.Sqrt(spread)
	for i := 0; i < 6; i++ {
		for j := 0; j <= i; j++ {
			v := p[i][j] - dot(l[i][:j], l[j][:j])
			if i == j {
				l[i][j] = math.Sqrt(v)
			} else {
				l[i][j] = v / l[j][j]
			}
		}
	}
	a[0] = x
	for j := 0; j < 6; j++ {
		for k := 0; k < 6; k++ {
			a[1+2*j][k] = x[k] + s*l[k][j]
			a[2+2*j][k] = x[k] - s*l[k][j]
		}
	}
	for i := range a {
		b[i] = f(a[i])
	}
	return
}
func moments(a sigma, d int, noise float64) (u state, p covar) {
	for i := 0; i < d; i++ {
		for k := 1; k < 13; k += 2 {
			u[i] += off * ((a[k][i] - a[0][i]) + (a[k+1][i] - a[0][i]))
		}
		u[i] += a[0][i]
	}
	for i := 0; i < d; i++ {
		for j := 0; j < d; j++ {
			v := mid * ((a[0][i] - u[i]) * (a[0][j] - u[j]))
			for k := 1; k < 13; k++ {
				v += off * ((a[k][i] - u[i]) * (a[k][j] - u[j]))
			}
			if i == j {
				v += noise
			}
			p[i][j] = v
		}
	}
	return
}
func ukf() []float64 {
	x, t := state{.1, -.1, .7, .5, 0, 0}, state{.2, -.3, .8, .6, .04, -.03}
	var p covar
	for i := range p {
		p[i][i] = .08
	}
	for i := 0; i < 500; i++ {
		t = motion(t)
		z := observe(t)
		z[0] += .03 * math.Sin(.17*float64(i))
		z[1] += .025 * math.Cos(.17*float64(i))
		_, y := points(x, p, motion)
		x, p = moments(y, 6, .0004)
		a, b := points(x, p, observe)
		mu, v := moments(b, 2, .0064)
		det := v[0][0]*v[1][1] - v[0][1]*v[1][0]
		var k, c [6][2]float64
		for l := 0; l < 6; l++ {
			for j := 0; j < 2; j++ {
				for h := 1; h < 13; h++ {
					c[l][j] += off * ((a[h][l] - x[l]) * (b[h][j] - mu[j]))
				}
			}
			k[l][0] = (c[l][0]*v[1][1] - c[l][1]*v[0][1]) / det
			k[l][1] = (c[l][1]*v[0][0] - c[l][0]*v[1][0]) / det
			x[l] += k[l][0]*(z[0]-mu[0]) + k[l][1]*(z[1]-mu[1])
		}
		for l := 0; l < 6; l++ {
			for j := 0; j < 6; j++ {
				p[l][j] -= dot(k[l][:], c[j][:])
			}
		}
	}
	out := append([]float64(nil), x[:]...)
	for i := range p {
		out = append(out, p[i][i])
	}
	return out
}

func rangeTo(x, y, a, b float64) float64 { x -= a; y -= b; return math.Sqrt(x*x + y*y) }
func pf() []float64 {
	const n = 2000
	x, y := new([n][2]float64), new([n][2]float64)
	var w [n]float64
	seed := uint32(8391)
	rand := func() float64 { seed = 1664525*seed + 1013904223; return float64(seed) / 4294967296. }
	for j := range x {
		x[j] = [2]float64{.01 * float64(j%50-25), .01 * float64(j/50-20)}
	}
	for i := 1; i <= 200; i++ {
		t := float64(i)
		a, b := .036*t, -.021*t
		z1, z2 := rangeTo(a, b, -1, -2)+.025*math.Sin(t*.13), rangeTo(a, b, 9, 2)+.025*math.Cos(t*.17)
		m, total := math.Inf(-1), 0.
		for j := range x {
			u := rand() - .5
			x[j][0] += .036 + .08*u
			x[j][1] += -.021 + .06*math.Sin(7*u)
			d1, d2 := rangeTo(x[j][0], x[j][1], -1, -2)-z1, rangeTo(x[j][0], x[j][1], 9, 2)-z2
			w[j] = -50 * (d1*d1 + d2*d2)
			if w[j] > m {
				m = w[j]
			}
		}
		for j := range w {
			w[j] = math.Exp(w[j] - m)
			total += w[j]
		}
		if i < 200 {
			u, k, c := rand(), 0, w[0]
			for j := range y {
				for k < n-1 && (float64(j)+u)/n*total >= c {
					k++
					c += w[k]
				}
				y[j] = x[k]
			}
			x, y = y, x
		} else {
			var a, b, xx, xy, yy, q float64
			for j := range w {
				w[j] /= total
				a += w[j] * x[j][0]
				b += w[j] * x[j][1]
				q += w[j] * w[j]
			}
			for j := range w {
				u, v := x[j][0]-a, x[j][1]-b
				xx += w[j] * (u * u)
				xy += w[j] * (u * v)
				yy += w[j] * (v * v)
			}
			return []float64{a, b, xx, xy, xy, yy, 1 / q}
		}
	}
	panic("unreachable")
}

const poses = 256
const edges = 400
const dim = 3 * poses

type pose [3]float64
type edge struct {
	ids [6]int
	z   pose
	h   [6][6]float64
}

func wrap(x float64) float64 {
	if x > math.Pi {
		x -= 2 * math.Pi
	}
	if x <= -math.Pi {
		x += 2 * math.Pi
	}
	return x
}
func relative(a, b pose) pose {
	x, y := b[0]-a[0], b[1]-a[1]
	c, s := math.Cos(a[2]), math.Sin(a[2])
	return pose{c*x + s*y, c*y - s*x, wrap(b[2] - a[2])}
}
func perturb(x pose, i int, n float64) pose {
	a := float64(i)
	return pose{x[0] + n*math.Sin(.73*a), x[1] + n*math.Cos(1.13*a), wrap(x[2] + .4*n*math.Sin(.29*a))}
}
func linearize(x []float64, e *edge, rhs, diag []float64) float64 {
	p, q := pose(x[e.ids[0]:]), pose(x[e.ids[3]:])
	z := e.z
	u := relative(p, q)
	cz, sz := math.Cos(z[2]), math.Sin(z[2])
	v, w := u[0]-z[0], u[1]-z[1]
	a, b := cz*v+sz*w, cz*w-sz*v
	d := wrap(u[2] - z[2])
	half, t := .5*d, d*d
	var c, dc float64
	if math.Abs(d) < .01 {
		c = 1 - t*(1./12+t*(1./720+t/30240))
		dc = -d * (1./6 + t*(1./180+t/5040))
	} else {
		s := math.Sin(half)
		cot := math.Cos(half) / s
		c = half * cot
		dc = .5 * (cot - half/(s*s))
	}
	r := [3]float64{c*a + half*b, c*b - half*a, d}
	weights := [3]float64{4, 4, 16}
	if rhs != nil {
		cp, sp := math.Cos(p[2]+z[2]), math.Sin(p[2]+z[2])
		g, j, k, l := c*cp-half*sp, c*sp+half*cp, dc*a+.5*b, dc*b-.5*a
		tx, ty := cz*u[1]-sz*u[0], -cz*u[0]-sz*u[1]
		jac := [3][6]float64{{-g, -j, c*tx + half*ty - k, g, j, k}, {j, -g, c*ty - half*tx - l, -j, g, l}, {0, 0, -1, 0, 0, 1}}
		for i, ii := range e.ids {
			if ii >= 3 {
				for s, w := range weights {
					rhs[ii] -= w * jac[s][i] * r[s]
					diag[ii] += w * jac[s][i] * jac[s][i]
				}
				for j, jj := range e.ids {
					if jj >= 3 {
						v := 0.
						for s, w := range weights {
							v += w * jac[s][i] * jac[s][j]
						}
						e.h[i][j] = v
					}
				}
			}
		}
	}
	return 4*(r[0]*r[0]+r[1]*r[1]) + 16*r[2]*r[2]
}
func objective(x []float64, es []edge, b, d []float64) (s float64) {
	for i := range es {
		s += linearize(x, &es[i], b, d)
	}
	return
}
func solve(es []edge, b, d []float64, l float64) []float64 {
	x := make([]float64, dim)
	var r, p, q, z [dim]float64
	copy(r[:], b)
	for i := 3; i < dim; i++ {
		p[i] = r[i] / ((1 + l) * d[i])
	}
	rz, tol := dot(r[:], p[:]), 1e-24*dot(b, b)
	for k := 0; k < 2048 && rz > 0; k++ {
		for i := range q {
			q[i] = l * d[i] * p[i]
		}
		for h := range es {
			e := &es[h]
			for i, ii := range e.ids {
				if ii >= 3 {
					sum := 0.
					for j, jj := range e.ids {
						sum += e.h[i][j] * p[jj]
					}
					q[ii] += sum
				}
			}
		}
		a := rz / dot(p[:], q[:])
		for i := 3; i < dim; i++ {
			x[i] += a * p[i]
			r[i] -= a * q[i]
		}
		if dot(r[:], r[:]) <= tol {
			break
		}
		for i := 3; i < dim; i++ {
			z[i] = r[i] / ((1 + l) * d[i])
		}
		nr := dot(r[:], z[:])
		beta := nr / rz
		rz = nr
		for i := 3; i < dim; i++ {
			p[i] = z[i] + beta*p[i]
		}
	}
	return x
}
func graph() []float64 {
	var truth [poses]pose
	x := make([]float64, dim)
	es := make([]edge, edges)
	lam := 1e-5
	for i := range truth {
		a := 2 * math.Pi * (float64(i) / poses)
		t := pose{6 * math.Cos(a), 6 * math.Sin(a), wrap(a + math.Pi/2)}
		truth[i] = t
		if i != 0 {
			t = perturb(t, i, .55)
		}
		copy(x[3*i:], t[:])
	}
	for i := range es {
		a := i % poses
		step := 1
		if i >= poses {
			step = poses / 4
		}
		b := (a + step) % poses
		es[i].ids = [6]int{3 * a, 3*a + 1, 3*a + 2, 3 * b, 3*b + 1, 3*b + 2}
		es[i].z = perturb(relative(truth[a], truth[b]), i+1, .005)
	}
	cost := objective(x, es, nil, nil)
	for i := 0; i < 10; i++ {
		var b, d [dim]float64
		objective(x, es, b[:], d[:])
		dx := solve(es, b[:], d[:], lam)
		for j := range dx {
			dx[j] += x[j]
			if j%3 == 2 {
				dx[j] = wrap(dx[j])
			}
		}
		if c := objective(dx, es, nil, nil); c < cost {
			x, cost, lam = dx, c, lam*.25
		} else {
			lam *= 8
		}
	}
	return append([]float64{cost}, x...)
}
func main() {
	var x []float64
	switch os.Args[1] {
	case "ukf":
		x = ukf()
	case "pf":
		x = pf()
	case "graph":
		x = graph()
	default:
		os.Exit(2)
	}
	fmt.Print("CHECK")
	for _, v := range x {
		fmt.Printf(" %d", int64(math.Round(v*100000)))
	}
	fmt.Println()
}
