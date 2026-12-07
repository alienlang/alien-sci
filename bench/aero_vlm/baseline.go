package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func isFinite(x float64) bool { return !math.IsInf(x, 0) && !math.IsNaN(x) }
func d(x int) float64         { return float64(x) }

func sq(x float64) float64 {
	return x * x
}

func weight(i int) float64 {
	return d(1 + i*13%97)
}

// Pivoted row LU, with active-row swaps and all right-hand sides in the augmented columns.
func dense(a []float64, x []float64, n int, nr int) {
	s := n + nr
	for k := 0; k < n; k++ {
		p := k
		best := 0.0
		for i := k; i < n; i++ {
			q := math.Abs(a[i*s+k])
			if q > best {
				best = q
				p = i
			}
		}
		if best == 0.0 || !isFinite(best) {
			panic("singular pivot")
		}
		if p != k {
			for j := k; j < s; j++ {
				r := a[k*s+j]
				a[k*s+j] = a[p*s+j]
				a[p*s+j] = r
			}
		}
		for i := k + 1; i < n; i++ {
			f := a[i*s+k] / a[k*s+k]
			for j := k + 1; j < s; j++ {
				a[i*s+j] = a[i*s+j] - f*a[k*s+j]
			}
		}
	}
	for k := 0; k < n; k++ {
		i := n - 1 - k
		for j := 0; j < nr; j++ {
			sum := a[i*s+n+j]
			for c := i + 1; c < n; c++ {
				sum = sum - a[i*s+c]*x[c*nr+j]
			}
			x[i*nr+j] = sum / a[i*s+i]
		}
	}
}

// Cosine-clustered NACA 2412 and midpoint geometry.
func foil_geometry(g []float64, n int) {
	xy := make([]float64, 400)
	xy[0] = 1.0
	xy[1] = 0.0
	for i := 1; i < n; i++ {
		j := i
		sign := 5.0
		if i > n/2 {
			j = n - i
			sign = -5.0
		}
		x := 0.5 * (1.0 + math.Cos(6.283185307179586*(d(j)/d(n))))
		q := 0.6
		if x < 0.4 {
			q = 0.4
		}
		dx := x - 0.4
		cam := 0.02 / sq(q)
		yc := 0.02 - cam*sq(dx)
		slope := -2.0 * (cam * dx)
		yt := sign * (0.12 * (0.2969*math.Sqrt(x) + x*(-0.126+x*(-0.3516+x*(0.2843+x*-0.1036)))))
		yn := yt / math.Sqrt(1.0+sq(slope))
		xy[2*i] = x - slope*yn
		xy[2*i+1] = yc + yn
	}
	for i := 0; i < n; i++ {
		j := (i + 1) % n
		x := xy[2*i]
		y := xy[2*i+1]
		dx := xy[2*j] - x
		dy := xy[2*j+1] - y
		l := math.Sqrt(sq(dx) + sq(dy))
		k := 7 * i
		g[k] = x
		g[k+1] = y
		g[k+2] = dx / l
		g[k+3] = dy / l
		g[k+4] = l
		g[k+5] = x + 0.5*dx
		g[k+6] = y + 0.5*dy
	}
}

// Exterior linear vortex endpoint influences from analytic source moments.
func influence(g []float64, p int, x float64, y float64, a float64, b float64, own bool, out []float64) {
	u := 0.0
	w := -0.5
	u1 := -0.15915494309189535
	w1 := -0.25
	tx := g[p+2]
	ty := g[p+3]
	if !own {
		dx := x - g[p]
		dy := y - g[p+1]
		s := dx*tx + dy*ty
		h := dy*tx - dx*ty
		l := g[p+4]
		e := s - l
		u = 0.07957747154594767 * math.Log((sq(s)+sq(h))/(sq(e)+sq(h)))
		w = 0.15915494309189535 * math.Atan2(h*l, s*e+sq(h))
		u1 = (s/l)*u + (h/l)*w - 0.15915494309189535
		w1 = (s/l)*w - (h/l)*u
	}
	t0 := a*tx + b*ty
	z := b*tx - a*ty
	out[1] = z*u1 - t0*w1
	out[0] = (z*u - t0*w) - out[1]
}

// Twenty full factorizations and surface pressure integrations.
func panel(out []float64) {
	g := make([]float64, 1400)
	n := 200
	s := n + 2
	foil_geometry(g, n)
	for k := 0; k < 20; k++ {
		a := make([]float64, 40602)
		z := make([]float64, 201)
		basis := make([]float64, 2)
		alpha := -0.12 + 0.012*d(k)
		ca := math.Cos(alpha)
		sa := math.Sin(alpha)
		for i := 0; i < n; i++ {
			p := 7 * i
			nx := g[p+3]
			ny := -g[p+2]
			prev := 0.0
			for j := 0; j < n; j++ {
				influence(g, 7*j, g[p+5], g[p+6], nx, ny, j == i, basis)
				a[i*s+j] = prev + basis[0]
				prev = basis[1]
			}
			a[i*s+n] = prev
			a[i*s+n+1] = -(ca*nx + sa*ny)
		}
		a[n*s] = 1.0
		a[n*s+n] = 1.0
		dense(a, z, n+1, 1)
		cl := 0.0
		cm := 0.0
		circ := 0.0
		cp_sum := 0.0
		vt_sum := 0.0
		for i := 0; i < n; i++ {
			p := 7 * i
			tx := g[p+2]
			ty := g[p+3]
			x := g[p+5]
			y := g[p+6]
			u := ca*tx + sa*ty
			for j := 0; j < n; j++ {
				influence(g, 7*j, x, y, tx, ty, j == i, basis)
				u = u + (basis[0]*z[j] + basis[1]*z[j+1])
			}
			cp := 1.0 - sq(u)
			f := cp * g[p+4]
			fx := f * -ty
			fy := f * tx
			cl = cl + (fy*ca - fx*sa)
			cm = cm + (y*fx - (x-0.25)*fy)
			circ = circ + 0.5*g[p+4]*(z[i]+z[i+1])
			cp_sum = cp_sum + weight(i)*cp
			vt_sum = vt_sum + weight(i)*u
		}
		out[0] = out[0] + weight(k)*(cl-4.0*circ+5.0*cm)/20.0
		out[1] = out[1] + cp_sum/4000.0
		out[2] = out[2] + vt_sum/4000.0
	}
}

// Exactly reflected cosine span grid.
func station(i int, n int) float64 {
	if 2*i == n {
		return 0.0
	}
	if i == 0 {
		return -1.0
	}
	if i == n {
		return 1.0
	}
	if 2*i < n {
		return -math.Sin(1.5707963267948966 * d(n-2*i) / d(n))
	}
	return math.Sin(1.5707963267948966 * d(2*i-n) / d(n))
}

func point(g []float64, k int, y float64, frac float64, sweep float64, dih float64) {
	a := math.Abs(y)
	twist := -0.05 * a
	chord := frac * (1.0 - 0.5*a)
	b := 4.0 * a
	g[k] = b*sweep + chord*math.Cos(twist)
	g[k+1] = 4.0 * y
	g[k+2] = b*dih - chord*math.Sin(twist)
}

func leg(x float64, y float64, z float64, rn float64, core float64) float64 {
	l := rn
	if sq(rn) <= core {
		l = math.Sqrt(core)
	}
	return (1.0 + x/l) / (core + (sq(y) + sq(z)))
}

// Regularized finite segment plus both semi-infinite legs.
func horse(g []float64, j int, px float64, py float64, pz float64, nx float64, ny float64, nz float64, core float64) float64 {
	ux := px - g[j]
	uy := py - g[j+1]
	uz := pz - g[j+2]
	vx := px - g[j+3]
	vy := py - g[j+4]
	vz := pz - g[j+5]
	dx := g[j+3] - g[j]
	dy := g[j+4] - g[j+1]
	dz := g[j+5] - g[j+2]
	x := uy*vz - uz*vy
	y := uz*vx - ux*vz
	z := ux*vy - uy*vx
	l1 := math.Sqrt((sq(ux) + sq(uy)) + sq(uz))
	l2 := math.Sqrt((sq(vx) + sq(vy)) + sq(vz))
	a := l1
	b := l2
	if sq(l1) <= core {
		a = math.Sqrt(core)
	}
	if sq(l2) <= core {
		b = math.Sqrt(core)
	}
	den := ((sq(x) + sq(y)) + sq(z)) + core*((sq(dx)+sq(dy))+sq(dz))
	bound := (((dx*ux+dy*uy)+dz*uz)/a - ((dx*vx+dy*vy)+dz*vz)/b) / den
	la := leg(ux, uy, uz, l1, core)
	lb := leg(vx, vy, vz, l2, core)
	return 0.07957747154594767 * (((x*nx+y*ny)+z*nz)*bound + (lb*(nz*vy-ny*vz) - la*(nz*uy-ny*uz)))
}

func lattice(g []float64, ns int, nc int) {
	sweep := math.Sin(0.18) / math.Cos(0.18)
	dih := math.Sin(0.10) / math.Cos(0.10)
	for i := 0; i < ns*nc; i++ {
		k := 12 * i
		lo := station(i/nc, ns)
		hi := station(i/nc+1, ns)
		mid := station(2*(i/nc)+1, 2*ns)
		bound := (d(i%nc) + 0.25) / d(nc)
		coll := (d(i%nc) + 0.75) / d(nc)
		t := make([]float64, 6)
		point(g, k, lo, bound, sweep, dih)
		point(g, k+3, hi, bound, sweep, dih)
		point(g, k+6, mid, coll, sweep, dih)
		point(t, 0, lo, coll, sweep, dih)
		point(t, 3, hi, coll, sweep, dih)
		a := -0.05 * math.Abs(mid)
		tx := math.Cos(a)
		tz := -math.Sin(a)
		dx := t[3] - t[0]
		dy := t[4] - t[1]
		dz := t[5] - t[2]
		nx := -tz * dy
		ny := tz*dx - tx*dz
		nz := tx * dy
		l := math.Sqrt((sq(nx) + sq(ny)) + sq(nz))
		g[k+9] = nx / l
		g[k+10] = ny / l
		g[k+11] = nz / l
	}
}

func wake(g []float64, x []float64, n int, y float64, z float64, core float64, out []float64) {
	wy := 0.0
	wz := 0.0
	for i := 0; i < n; i++ {
		k := 12 * i
		ay := y - g[k+1]
		az := z - g[k+2]
		by := y - g[k+4]
		bz := z - g[k+5]
		a := x[2*i] / (core + (sq(ay) + sq(az)))
		b := x[2*i] / (core + (sq(by) + sq(bz)))
		wy = wy + (a*az - b*bz)
		wz = wz + (b*by - a*ay)
	}
	out[0] = 0.15915494309189535 * wy
	out[1] = 0.15915494309189535 * wz
}

// Full AIC, two right-hand sides, moments and Trefftz-plane drag.
func vlm(out []float64) {
	ns := 32
	nc := 8
	n := ns * nc
	g := make([]float64, 3072)
	a := make([]float64, 66048)
	x := make([]float64, 512)
	wr := make([]float64, 2)
	ca := math.Cos(0.07)
	sa := math.Sin(0.07)
	core := sq(1e-7)
	lattice(g, ns, nc)
	for i := 0; i < n; i++ {
		k := 12 * i
		o := i * (n + 2)
		nx := g[k+9]
		ny := g[k+10]
		nz := g[k+11]
		for j := 0; j < n; j++ {
			a[o+j] = horse(g, 12*j, g[k+6], g[k+7], g[k+8], nx, ny, nz, core)
		}
		a[o+n] = -(ca*nx + sa*nz)
		a[o+n+1] = sa*nx - ca*nz
	}
	dense(a, x, n, 2)
	cl := 0.0
	cm := 0.0
	roll := 0.0
	cla := 0.0
	cma := 0.0
	drag := 0.0
	cirsum := 0.0
	strips := 0.0
	for s := 0; s < ns; s++ {
		strip_d := 0.0
		strip_c := 0.0
		strip_w := 0.0
		mid := station(2*s+1, 2*ns)
		lo := station(s, ns)
		hi := station(s+1, ns)
		tau := (mid - lo) / (hi - lo)
		for j := 0; j < nc; j++ {
			i := s*nc + j
			k := 12 * i
			y := 0.5 * (g[k+1] + g[k+4])
			z := 0.5 * (g[k+2] + g[k+5])
			xx := 0.5*(g[k]+g[k+3]) - 0.25
			dx := g[k+3] - g[k]
			dy := g[k+4] - g[k+1]
			dz := g[k+5] - g[k+2]
			gam := x[2*i]
			da := x[2*i+1]
			m0 := -dy * (z*sa + xx*ca)
			m1 := dy * (xx*sa - z*ca)
			cl = cl + gam*dy
			cm = cm + gam*m0
			roll = roll + gam*(y*(ca*dy)-z*(sa*dx-ca*dz))
			cla = cla + da*dy
			cma = cma + (gam*m1 + da*m0)
			wake(g, x, n, g[k+1]+tau*dy, g[k+2]+tau*dz, core, wr)
			strip_d = strip_d + gam*(wr[0]*dz-wr[1]*dy)
			strip_w = strip_w + wr[1]
			strip_c = strip_c + gam
			cirsum = cirsum + weight(i)*gam
		}
		drag = drag + strip_d
		strips = strips + weight(s)*(2.0*strip_c/(1.0-0.5*math.Abs(mid))+3.0*strip_w/d(nc))
	}
	c := cl * (2.0 / 6.0)
	cd := drag / 6.0
	den := 3.141592653589793 * ((64.0 / 6.0) * cd)
	e := 0.0
	if den > 0.0 {
		e = sq(c) / den
	}
	scale := (2.0 / 6.0) / (7.0 / 9.0)
	out[0] = c + 3.0*cd + 5.0*(cm*scale) + 0.2*(cla*(2.0/6.0)) + 0.4*(cma*scale) + e + roll*((2.0/6.0)/8.0)
	out[1] = cirsum / d(n)
	out[2] = strips / d(ns)
}

func theta_tan(z float64, k float64, c float64, d0 float64) float64 {
	return ((2.0 * z) / (c + d0*sq(z))) * (1.0 - k*(1.0+sq(z)))
}

func beta_theta(beta float64, k float64, c float64, d0 float64) float64 {
	sn := math.Sin(beta)
	cs := math.Cos(beta)
	s2 := sq(sn)
	return ((2.0 * (sn * cs)) / (c*s2 + d0*sq(cs))) * (1.0 - k/s2)
}

// Attached branches in cotangent space, and equivalent normal shock ratios.
func shock(mach float64, theta float64, weak bool, out []float64) {
	k := 1.0 / sq(mach)
	gm := 1.4 - 1.0
	c := gm + 2.0*k
	d0 := c + 2.0
	a := 1.0 - k
	b := a*(d0/c) + 3.0*k
	q := 4.0 * (k * ((d0 / c) * a))
	peak := math.Sqrt((2.0 * a) / (b + math.Sqrt(sq(b)+q)))
	beta_peak := math.Atan2(1.0, peak)
	tgt := math.Sin(theta) / math.Cos(theta)
	lo := beta_peak
	hi := 1.5707963267948966
	if weak {
		lo = math.Atan2(1.0, math.Sqrt((mach-1.0)*(mach+1.0)))
		for i := 0; i < 512; i++ {
			hi = 2.0 * lo
			if hi >= beta_peak {
				hi = beta_peak
			}
			if hi == beta_peak || tgt <= beta_theta(hi, k, c, d0) {
				break
			}
			lo = hi
		}
	}
	beta := 0.0
	for i := 0; i < 65; i++ {
		beta = 0.5 * (lo + hi)
		turn := beta_theta(beta, k, c, d0)
		if beta == lo || beta == hi || turn == tgt {
			break
		}
		if (turn < tgt) == weak {
			lo = beta
		} else {
			hi = beta
		}
	}
	mn := mach * math.Sin(beta)
	dm := (mn - 1.0) * (mn + 1.0)
	r := gm / (1.4 + 1.0)
	dp := (1.0 + r) * dm
	p := 1.0 + dp
	den := 1.0 + r*dm
	rho := sq(mn) / den
	ent := math.Log1p((r*(dm/(1.0+dm)))*(2.0+dp))/gm - math.Log1p(((2.0/(1.4+1.0))*dm)/den)
	down := math.Sqrt(den/p) / math.Sin(beta-theta)
	out[0] = beta + math.Atan(theta_tan(peak, k, c, d0)) + down
	out[1] = 0.01*p + rho + p/rho + ent + math.Exp(-ent)
}

func pm(mach float64) float64 {
	y := math.Sqrt((mach - 1.0) * (mach + 1.0))
	a := math.Sqrt((1.4 - 1.0) / (1.4 + 1.0))
	b := (2.0 / (1.4 + 1.0)) / (1.0 + a)
	return (b/a)*math.Atan(a*y) - math.Atan(b/(1.0/y+a*y))
}

// Bracketed Newton inversion using the analytic derivative.
func pm_inv(nu float64) float64 {
	hi := 2.0
	for i := 0; i < 9; i++ {
		if nu <= pm(hi) {
			break
		}
		hi = 2.0 * hi
	}
	lo := 0.5 * hi
	x := 0.5 * (lo + hi)
	for i := 0; i < 81; i++ {
		err := pm(x) - nu
		if err < 0.0 {
			lo = x
		} else {
			hi = x
		}
		mid := 0.5 * (lo + hi)
		if err == 0.0 {
			return x
		}
		if lo == mid || hi == mid {
			other := lo
			if err < 0.0 {
				other = hi
			}
			if math.Abs(pm(other)-nu) < math.Abs(err) {
				return other
			}
			return x
		}
		slope := (math.Sqrt((x-1.0)*(x+1.0)) / x) / (1.0 + 0.5*(1.4-1.0)*sq(x))
		next := x - err/slope
		x = mid
		if next > lo && next < hi {
			x = next
		}
	}
	return x
}

func gas(out []float64) {
	q := make([]float64, 2)
	for i := 0; i < 50000; i++ {
		mach := 1.5 + d((37*i)%4096)/128.0
		theta := 0.04 + d((11*i)%91)*0.0005
		shock(mach, theta, i%2 == 0, q)
		nu := pm(mach)
		x := pm_inv(nu)
		out[0] = out[0] + weight(i)*q[0]
		out[1] = out[1] + weight(i)*q[1]
		out[2] = out[2] + weight(i)*x
	}
	for i := 0; i < 3; i++ {
		out[i] = out[i] / 50000.0
	}
}

func main() {
	if len(os.Args) != 2 {
		panic("workload name")
	}
	var run func([]float64)
	switch os.Args[1] {
	case "vlm":
		run = vlm
	case "panel":
		run = panel
	case "gas":
		run = gas
	default:
		panic("unknown workload")
	}
	out := make([]float64, 3)
	t0 := time.Now()
	run(out)
	ms := float64(time.Since(t0).Nanoseconds()) * 1e-6
	for _, x := range out {
		if !isFinite(x) {
			panic("nonfinite workload result")
		}
	}
	fmt.Printf("%.9f %.0f:%.0f:%.0f\n", ms, math.Round(1e7*out[0]), math.Round(1e7*out[1]), math.Round(1e7*out[2]))
}
