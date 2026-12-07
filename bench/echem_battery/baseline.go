// Binary64 reference kernels for the matched electrochemistry benchmark.
package main

import (
	"fmt"
	"math"
	"time"
)

func quant(h int64, i int64, x float64) int64 {
	return ((h + ((1 + (i % 1021)) * int64(math.Floor(((x * 100000.0) + 0.5))))) & 4294967295)
}

func checksum(h int64, data []float64, n int64) int64 {
	for i := int64(0); i < n; i++ {
		h = quant(h, i, data[i])
	}
	return h
}

func objective(x []float64, freq []float64, obs []float64, n int64, residual []float64, jac []float64) float64 {
	// Five-coordinate analytic Randles Jacobian and modulus-weighted residuals.
	var rs float64 = math.Exp(x[0])
	var rct float64 = math.Exp(x[1])
	var q float64 = math.Exp(x[2])
	var alpha float64 = x[3]
	var aw float64 = math.Exp(x[4])
	var ca float64 = math.Cos((1.5707963267948966 * alpha))
	var sa float64 = math.Sin((1.5707963267948966 * alpha))
	var cost float64 = 0.0
	for i := int64(0); i < n; i++ {
		var w float64 = (6.283185307179586 * freq[i])
		var lw float64 = math.Log(w)
		var yp float64 = (q * math.Exp((alpha * lw)))
		var yr float64 = (yp * ca)
		var yi float64 = (yp * sa)
		var wr float64 = ((0.7071067811865476 * aw) / math.Sqrt(w))
		var wi float64 = -(wr)
		var fr float64 = (rct + wr)
		var fi float64 = wi
		var dr float64 = (1.0 + ((yr * fr) - (yi * fi)))
		var di float64 = ((yr * fi) + (yi * fr))
		var k float64 = math.Max(math.Abs(dr), math.Abs(di))
		var u float64 = (dr / k)
		var v float64 = (di / k)
		var ds float64 = ((u * u) + (v * v))
		var ir float64 = ((u / k) / ds)
		var ii float64 = (-(v / k) / ds)
		var zr float64 = ((fr * ir) - (fi * ii))
		var zi float64 = ((fr * ii) + (fi * ir))
		var ur float64 = ((ir * ir) - (ii * ii))
		var ui float64 = ((ir * ii) + (ii * ir))
		var qr float64 = ((zr * zr) - (zi * zi))
		var qi float64 = ((zr * zi) + (zi * zr))
		var cr float64 = -((qr * yr) - (qi * yi))
		var ci float64 = -((qr * yi) + (qi * yr))
		var ar float64 = ((cr * lw) - (ci * 1.5707963267948966))
		var ai float64 = ((cr * 1.5707963267948966) + (ci * lw))
		var er float64 = ((ur * wr) - (ui * wi))
		var ei float64 = ((ur * wi) + (ui * wr))
		var j int64 = (2 * i)
		var m float64 = math.Max(1e-100, math.Max(math.Abs(obs[j]), math.Abs(obs[(j+1)])))
		var orr float64 = (obs[j] / m)
		var oii float64 = (obs[(j+1)] / m)
		var weight float64 = ((1.0 / m) / math.Max(1.0, math.Sqrt(((orr*orr)+(oii*oii)))))
		var xr float64 = (weight * ((rs + zr) - obs[j]))
		var xi float64 = (weight * (zi - obs[(j+1)]))
		residual[j] = xr
		residual[(j + 1)] = xi
		cost += ((xr * xr) + (xi * xi))
		var off int64 = (10 * i)
		jac[off] = (weight * rs)
		jac[(off + 1)] = (weight * (rct * ur))
		jac[(off + 2)] = (weight * cr)
		jac[(off + 3)] = (weight * ar)
		jac[(off + 4)] = (weight * er)
		jac[(off + 5)] = 0.0
		jac[(off + 6)] = (weight * (rct * ui))
		jac[(off + 7)] = (weight * ci)
		jac[(off + 8)] = (weight * ai)
		jac[(off + 9)] = (weight * ei)
	}
	return cost
}

func gram(jac []float64, residual []float64, rows int64, a []float64, g []float64) {
	// Compute J'J and J'r using the same row order as the production solver.
	for i := int64(0); i < 5; i++ {
		var gs float64 = 0.0
		for k := int64(0); k < rows; k++ {
			gs += (jac[((5*k)+i)] * residual[k])
		}
		g[i] = gs
		for j := int64(i); j < 5; j++ {
			var s float64 = 0.0
			for k := int64(0); k < rows; k++ {
				s += (jac[((5*k)+i)] * jac[((5*k)+j)])
			}
			a[((5 * i) + j)] = s
			a[((5 * j) + i)] = s
		}
	}
}

func damped_step(a []float64, g []float64, mu float64, out []float64) bool {
	// Solves the damped five-dimensional normal equations by Cholesky.
	l := make([]float64, 25)
	for i := int64(0); i < 5; i++ {
		for j := int64(0); j < (i + 1); j++ {
			var s float64 = 0.0
			for k := int64(0); k < j; k++ {
				s += (l[((5*i)+k)] * l[((5*j)+k)])
			}
			var d float64 = a[((5 * i) + j)]
			if i == j {
				d += (mu * (func() float64 {
					if d > 0.0 {
						return d
					}
					return 1.0
				})())
				if d <= s {
					return false
				}
				l[((5 * i) + j)] = math.Sqrt((d - s))
			} else {
				l[((5 * i) + j)] = ((d - s) / l[((5*j)+j)])
			}
		}
	}
	for i := int64(0); i < 5; i++ {
		var s float64 = 0.0
		for j := int64(0); j < i; j++ {
			s += (l[((5*i)+j)] * out[j])
		}
		out[i] = ((-(g[i]) - s) / l[((5*i)+i)])
	}
	for v := int64(0); v < 5; v++ {
		var i int64 = (4 - v)
		var s float64 = 0.0
		for j := int64((i + 1)); j < 5; j++ {
			s += (l[((5*j)+i)] * out[j])
		}
		out[i] = ((out[i] - s) / l[((5*i)+i)])
	}
	return true
}

func cnls(freq []float64, data []float64, n int64, p []float64) {
	// LM with log-positive parameters, direct alpha, and a decrease-only damping schedule.
	p[0] = math.Log(1.2)
	p[1] = math.Log(3.0)
	p[2] = math.Log(0.05)
	p[3] = 0.71
	p[4] = math.Log(0.8)
	residual := make([]float64, (2 * n))
	jac := make([]float64, (10 * n))
	trial_residual := make([]float64, (2 * n))
	trial_jac := make([]float64, (10 * n))
	a := make([]float64, 25)
	g := make([]float64, 5)
	d := make([]float64, 5)
	y := make([]float64, 5)
	var cost float64 = objective(p, freq, data, n, residual, jac)
	var mu float64 = 0.001
	var refresh bool = true
	for attempt := int64(0); attempt < 80; attempt++ {
		if cost < 1e-30 {
			break
		}
		if refresh {
			gram(jac, residual, (2 * n), a, g)
			refresh = false
		}
		if !(damped_step(a, g, mu, d)) {
			mu *= 10.0
			continue
		}
		var step float64 = 0.0
		var valid bool = true
		for j := int64(0); j < 5; j++ {
			step = math.Max(step, math.Abs(d[j]))
			y[j] = (p[j] + d[j])
			if j == 3 {
				valid = (valid && (y[j] > 0.0) && (y[j] < 1.0))
			} else {
				valid = (valid && (math.Abs(y[j]) < 75.0))
			}
		}
		if !(valid) {
			mu *= 10.0
			continue
		}
		var new_cost float64 = objective(y, freq, data, n, trial_residual, trial_jac)
		if new_cost < cost {
			for j := int64(0); j < 5; j++ {
				p[j] = y[j]
			}
			if (new_cost < 1e-30) || (step < 2e-14) || ((step < 1e-09) && ((cost - new_cost) <= (2e-14 * cost))) {
				break
			}
			for j := int64(0); j < (2 * n); j++ {
				residual[j] = trial_residual[j]
			}
			for j := int64(0); j < (10 * n); j++ {
				jac[j] = trial_jac[j]
			}
			cost = new_cost
			mu = math.Max(1e-15, (0.2 * mu))
			refresh = true
		} else {
			if (mu < 0.1) && (step < 2e-12) {
				break
			}
			mu *= 10.0
		}
	}
	for i := int64(0); i < 5; i++ {
		if i != 3 {
			p[i] = math.Exp(p[i])
		}
	}
}

func eis_fixture(freq []float64, data []float64, n int64, count int64) {
	// Shared geometric frequency window and independent synthetic Randles spectra.
	for i := int64(0); i < n; i++ {
		freq[i] = math.Exp((-(5.0) + (13.0 * (float64(i) / float64((n - 1))))))
	}
	for rep := int64(0); rep < count; rep++ {
		var rs float64 = (0.8 + (0.002 * float64(rep)))
		var rct float64 = (4.1 + (0.01 * float64(rep)))
		var q float64 = (0.032 + (3e-05 * float64(rep)))
		var alpha float64 = (0.84 - (0.0002 * float64(rep)))
		var aw float64 = (0.6 + (0.003 * float64(rep)))
		for i := int64(0); i < n; i++ {
			var w float64 = (6.283185307179586 * freq[i])
			var w0 float64 = ((0.7071067811865476 * aw) / math.Sqrt(w))
			var angle float64 = (1.5707963267948966 * alpha)
			var yp float64 = (q * math.Exp((alpha * math.Log(w))))
			var yr float64 = (yp * math.Cos(angle))
			var yi float64 = (yp * math.Sin(angle))
			var fr float64 = (rct + w0)
			var fi float64 = -(w0)
			var dr float64 = (1.0 + ((yr * fr) - (yi * fi)))
			var di float64 = ((yr * fi) + (yi * fr))
			var ds float64 = ((dr * dr) + (di * di))
			var j int64 = (2 * ((rep * n) + i))
			data[j] = (rs + (((fr * dr) + (fi * di)) / ds))
			data[(j + 1)] = (((fi * dr) - (fr * di)) / ds)
		}
	}
}

func eis(count int64, n int64, freq []float64, data []float64) int64 {
	var h int64 = 0
	p := make([]float64, 5)
	obs := make([]float64, (2 * n))
	for rep := int64(0); rep < count; rep++ {
		for i := int64(0); i < (2 * n); i++ {
			obs[i] = data[(((rep * 2) * n) + i)]
		}
		cnls(freq, obs, n, p)
		h = checksum(h, p, 5)
	}
	return h
}

func volume(i int64) float64 {
	var x float64 = float64(i)
	return (1.0 + (3.0 * (x * (x + 1.0))))
}

func factor(a []float64, impulse []float64, n int64, dt float64, sign float64) {
	// Conservative volume weights and a precomputed Thomas factor/flux response.
	var rate float64 = (1e-13 / (1e-05 * 1e-05))
	var x float64 = float64(n)
	var k float64 = (1.5 * ((x * x) * (rate * dt)))
	var upper float64 = 0.0
	for i := int64(0); i < n; i++ {
		var f float64 = float64(i)
		var norm float64 = (k / volume(i))
		var l float64 = (norm * (f * f))
		var r float64 = (func() float64 {
			if (i + 1) < n {
				return (norm * ((f + 1.0) * (f + 1.0)))
			}
			return 0.0
		})()
		var d float64 = (1.0 / (1.0 + ((l * (1.0 - upper)) + r)))
		upper = (r * d)
		a[(4 * i)] = l
		a[((4 * i) + 1)] = r
		a[((4 * i) + 2)] = d
		a[((4 * i) + 3)] = upper
	}
	var rhs float64 = (((sign / 18000.0) * dt) * ((x * (x * x)) / volume((n - 1))))
	impulse[(n - 1)] = (rhs * a[((4*(n-1))+2)])
	for t := int64(0); t < (n - 1); t++ {
		var i int64 = ((n - 2) - t)
		impulse[i] = (impulse[(i+1)] * a[((4*i)+3)])
	}
}

func solve_shells(a []float64, impulse []float64, x []float64, d []float64, n int64, current float64) float64 {
	// Advances the zero-flux system, adds the affine flux response, and returns volume average.
	var prev float64 = 0.0
	for i := int64(0); i < n; i++ {
		var y float64 = x[i]
		var l float64 = (func() float64 {
			if i > 0 {
				return x[(i - 1)]
			}
			return y
		})()
		var r float64 = (func() float64 {
			if (i + 1) < n {
				return x[(i + 1)]
			}
			return y
		})()
		var b float64 = (y + ((a[(4*i)] * (l - y)) + (a[((4*i)+1)] * (r - y))))
		prev = (a[((4*i)+2)] * (b + (a[(4*i)] * prev)))
		d[i] = prev
	}
	prev = 0.0
	for j := int64(0); j < n; j++ {
		var i int64 = ((n - 1) - j)
		prev = (d[i] + (prev * a[((4*i)+3)]))
		d[i] = prev
	}
	var s float64 = 0.0
	for i := int64(0); i < n; i++ {
		var y float64 = (d[i] + (current * impulse[i]))
		x[i] = y
		s += (y * volume(i))
	}
	var f float64 = float64(n)
	return (s / (f * (f * f)))
}

func moment(h float64, x float64, y float64, z float64, d float64, e float64) float64 {
	return ((x + (h * ((-(2.0) * y) + (h * z)))) / (1.0 + (h * ((-(2.0) * d) + (h * e)))))
}

func spm(cells int64, n int64, steps int64) int64 {
	var h int64 = 0
	var hs float64 = (1.0 / float64(n))
	var m1 float64 = moment(hs, 0.5, 0.3333333333333333, 0.25, 0.5, 0.3333333333333333)
	var m2 float64 = moment(hs, 1.5, 2.3333333333333335, 3.75, 1.5, 2.3333333333333335)
	var n1 float64 = moment(hs, 0.3333333333333333, 0.25, 0.2, 0.5, 0.3333333333333333)
	var n2 float64 = moment(hs, 2.3333333333333335, 3.75, 6.2, 1.5, 2.3333333333333335)
	var sb float64 = (n1 / (n2 - n1))
	var sa float64 = (hs * (m1 - (sb * (m2 - m1))))
	var grad float64 = ((1.0 / 18000.0) / (3.0 * (1e-13 / (1e-05 * 1e-05))))
	var dt float64 = 3.6
	for rep := int64(0); rep < cells; rep++ {
		var i float64 = (1.0 + (0.02 * float64(rep)))
		ap := make([]float64, (4 * n))
		an := make([]float64, (4 * n))
		bp := make([]float64, n)
		bn := make([]float64, n)
		p := make([]float64, n)
		q := make([]float64, n)
		dp := make([]float64, n)
		dn := make([]float64, n)
		trace := make([]float64, (9 * steps))
		factor(ap, bp, n, dt, 1.0)
		factor(an, bn, n, dt, -(1.0))
		for j := int64(0); j < n; j++ {
			p[j] = 0.2
			q[j] = 0.8
		}
		var temp float64 = 298.15
		for j := int64(0); j < steps; j++ {
			var mp float64 = solve_shells(ap, bp, p, dp, n, i)
			var mn float64 = solve_shells(an, bn, q, dn, n, i)
			var sp float64 = (p[(n-1)] + ((sb * (p[(n-1)] - p[(n-2)])) + (sa * (i * grad))))
			var sn float64 = (q[(n-1)] + ((sb * (q[(n-1)] - q[(n-2)])) + (sa * (i * -(grad)))))
			var yn float64 = (1.0 - sn)
			var up float64 = (4.35 - (sp * (0.6 + (sp * 0.35))))
			var un float64 = (0.06 + (yn * (0.1 + (0.2 * yn))))
			var ocv float64 = (up - un)
			var ip float64 = (8.0 * (2.0 * math.Sqrt((sp * (1.0 - sp)))))
			var inn float64 = (8.0 * (2.0 * math.Sqrt((sn * (1.0 - sn)))))
			var vt float64 = (8.617333262145179e-05 * temp)
			var vp float64 = (vt * (2.0 * math.Asinh((0.5 * (i / ip)))))
			var vn float64 = (vt * (2.0 * math.Asinh((0.5 * (i / inn)))))
			var volt float64 = (ocv - ((vp + vn) + (i * 0.025)))
			var k float64 = (dt * (1.0 / 170.0))
			var b float64 = (0.5 * (k * 0.25))
			temp += (((k * (i * (ocv - volt))) - ((2.0 * b) * (temp - 298.15))) / (1.0 + b))
			var off int64 = (9 * j)
			trace[off] = (float64((j + 1)) * dt)
			trace[(off + 1)] = i
			trace[(off + 2)] = volt
			trace[(off + 3)] = ocv
			trace[(off + 4)] = temp
			trace[(off + 5)] = sp
			trace[(off + 6)] = sn
			trace[(off + 7)] = mp
			trace[(off + 8)] = mn
		}
		h = checksum(h, trace, (9 * steps))
	}
	return h
}

func mesh(i int64, n int64, end float64) float64 {
	var x float64 = (float64(i) / float64(n))
	return (end * (x * (0.075 + (0.925 * x))))
}

func cv(count int64, n int64, half int64) int64 {
	var h int64 = 0
	var span float64 = 48.0
	var vt float64 = (8.617333262145179e-05 * 298.15)
	var dt float64 = ((2.0 * span) / float64(half))
	var end float64 = (18.0 * math.Sqrt(span))
	var hh float64 = mesh(1, n, end)
	var xx float64 = mesh(2, n, end)
	var d0 float64 = (xx / (hh * (xx - hh)))
	var d1 float64 = (hh / (xx * (xx - hh)))
	var far float64 = (1.0 / (1.0 + math.Exp(span)))
	for rep := int64(0); rep < count; rep++ {
		var scan float64 = (0.025 + (0.01 * float64(rep)))
		var amp float64 = (96485.33212331001 * (0.0001 * (10.0 * (math.Sqrt(1e-09) * math.Sqrt((scan / vt))))))
		a := make([]float64, (4 * n))
		old := make([]float64, (n + 1))
		w := make([]float64, (n + 1))
		trace := make([]float64, ((4 * half) + 2))
		var prev float64 = 0.0
		for i := int64(1); i < n; i++ {
			var x float64 = mesh(i, n, end)
			var h0 float64 = (x - mesh((i-1), n, end))
			var h1 float64 = (mesh((i+1), n, end) - x)
			var l float64 = (dt / (h0 * (h0 + h1)))
			var r float64 = (dt / (h1 * (h0 + h1)))
			var d float64 = (1.0 / (1.0 + ((l * (1.0 - prev)) + r)))
			prev = (r * d)
			a[(4 * i)] = l
			a[((4 * i) + 1)] = r
			a[((4 * i) + 2)] = d
			a[((4 * i) + 3)] = prev
		}
		for j := int64(0); j < (n + 1); j++ {
			old[j] = far
		}
		trace[0] = (-(span) * vt)
		for j := int64(1); j < ((2 * half) + 1); j++ {
			var p int64 = (func() int64 {
				if j <= half {
					return j
				}
				return ((2 * half) - j)
			})()
			var e float64 = (span * ((float64((2 * p)) / float64(half)) - 1.0))
			var s float64 = (1.0 / (1.0 + math.Exp(-(e))))
			prev = s
			for i := int64(1); i < n; i++ {
				var x float64 = old[i]
				var b float64 = (x + ((a[(4*i)] * (old[(i-1)] - x)) + (a[((4*i)+1)] * (old[(i+1)] - x))))
				prev = (a[((4*i)+2)] * (b + (a[(4*i)] * prev)))
				w[i] = prev
			}
			w[(n - 1)] += (far * a[((4*(n-1))+3)])
			prev = 0.0
			for t := int64(0); t < (n - 1); t++ {
				var i int64 = ((n - 1) - t)
				prev = (w[i] + (prev * a[((4*i)+3)]))
				old[i] = prev
			}
			old[0] = s
			trace[(2 * j)] = (e * vt)
			trace[((2 * j) + 1)] = ((((s - old[1]) * d0) - ((s - old[2]) * d1)) * amp)
		}
		h = checksum(h, trace, ((4 * half) + 2))
	}
	return h
}

func main() {
	freq := make([]float64, 60)
	data := make([]float64, 100*120)
	eis_fixture(freq, data, 60, 100)
	wa := eis(100, 60, freq, data)
	wb := spm(20, 40, 1000)
	wc := cv(10, 128, 400)
	start := time.Now()
	a := eis(100, 60, freq, data)
	middle := time.Now()
	b := spm(20, 40, 1000)
	last := time.Now()
	c := cv(10, 128, 400)
	end := time.Now()
	if a != wa || b != wb || c != wc {
		panic("unstable checksum")
	}
	fmt.Println(middle.Sub(start).Nanoseconds(), last.Sub(middle).Nanoseconds(), end.Sub(last).Nanoseconds(), a, b, c)
}
