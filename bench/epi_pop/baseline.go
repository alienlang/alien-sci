// Scalar Go algorithms matched to baseline.py.
package main

import (
	"fmt"
	"math"
	"time"
)

func sumv(v_v []float64, n_i int) float64 {
	total := 0.0
	for i_i := 0; i_i < n_i; i_i++ {
		total += v_v[i_i]
	}
	return total
}

func force(matrix_v []float64, state_v []float64, row_i int, n_i int) float64 {
	s := 0.0
	c := 0.0
	for j_i := 0; j_i < n_i; j_i++ {
		u := ((matrix_v[((row_i*n_i)+j_i)] * state_v[j_i]) - c)
		z := (s + u)
		c = ((z - s) - u)
		s = z
	}
	return s
}

func seirs_rhs(y_v []float64, b float64, k_o []float64, i_i int) {
	inf := (b * (y_v[0] * y_v[2]))
	reach := (0.35 * y_v[1])
	back := (0.05 * y_v[3])
	recover := (0.17 * y_v[2])
	k_o[i_i] = (back - inf)
	k_o[(i_i + 1)] = (inf - reach)
	k_o[(i_i + 2)] = (reach - recover)
	k_o[(i_i + 3)] = (recover - back)
}

func seirs(beta float64, seed float64) float64 {
	tableau_v := []float64{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, (1.0 / 5.0), 0.0, 0.0, 0.0, 0.0, 0.0, (3.0 / 40.0), (9.0 / 40.0), 0.0, 0.0, 0.0, 0.0, (44.0 / 45.0), ((-56.0) / 15.0), (32.0 / 9.0), 0.0, 0.0, 0.0, (19372.0 / 6561.0), ((-25360.0) / 2187.0), (64448.0 / 6561.0), ((-212.0) / 729.0), 0.0, 0.0, (9017.0 / 3168.0), ((-355.0) / 33.0), (46732.0 / 5247.0), (49.0 / 176.0), ((-5103.0) / 18656.0), 0.0, (35.0 / 384.0), 0.0, (500.0 / 1113.0), (125.0 / 192.0), ((-2187.0) / 6784.0), (11.0 / 84.0)}
	err_v := []float64{((-71.0) / 57600.0), 0.0, (71.0 / 16695.0), ((-71.0) / 1920.0), (17253.0 / 339200.0), ((-22.0) / 525.0), (1.0 / 40.0)}
	y_v := []float64{(1.0 - seed), 0.0, seed, 0.0}
	k_v := make([]float64, 28)
	tmp_v := make([]float64, 4)
	scale_v := make([]float64, 4)
	seirs_rhs(y_v, beta, k_v, 0)
	d0 := 0.0
	d1 := 0.0
	for j_i := 0; j_i < 4; j_i++ {
		scale_v[j_i] = (2e-16 + (4e-14 * y_v[j_i]))
		q := (y_v[j_i] / scale_v[j_i])
		r := (k_v[j_i] / scale_v[j_i])
		d0 += (q * q)
		d1 += (r * r)
	}
	d0 = math.Sqrt((d0 * 0.25))
	d1 = math.Sqrt((d1 * 0.25))
	h := min(24.0, ((0.01 * d0) / d1))
	for j_i := 0; j_i < 4; j_i++ {
		tmp_v[j_i] = (y_v[j_i] + (h * k_v[j_i]))
	}
	seirs_rhs(tmp_v, beta, k_v, 4)
	d2 := 0.0
	for j_i := 0; j_i < 4; j_i++ {
		q := ((k_v[(4+j_i)] - k_v[j_i]) / scale_v[j_i])
		d2 += (q * q)
	}
	d2 = (math.Sqrt((d2 * 0.25)) / h)
	h = min(min((100.0*h), math.Pow((0.01/max(d1, d2)), 0.2)), 24.0)
	t := 0.0
	rejected_i := 0
	for t < 24.0 {
		tn := min((t + h), 24.0)
		h = (tn - t)
		for i_i := 1; i_i < 7; i_i++ {
			for j_i := 0; j_i < 4; j_i++ {
				s := 0.0
				for k_i := 0; k_i < i_i; k_i++ {
					s += (tableau_v[((i_i*6)+k_i)] * k_v[((k_i*4)+j_i)])
				}
				tmp_v[j_i] = (y_v[j_i] + (h * s))
			}
			seirs_rhs(tmp_v, beta, k_v, (i_i * 4))
		}
		error := 0.0
		for j_i := 0; j_i < 4; j_i++ {
			term := 0.0
			for k_i := 0; k_i < 7; k_i++ {
				term += (err_v[k_i] * k_v[((k_i*4)+j_i)])
			}
			q := ((h * term) / (2e-16 + (4e-14 * max(math.Abs(y_v[j_i]), math.Abs(tmp_v[j_i])))))
			error += (q * q)
		}
		error = math.Sqrt((error * 0.25))
		fac := 10.0
		if error > 0.0 {
			fac = (0.9 * math.Pow(error, (-0.2)))
		}
		if error < 1.0 {
			t = tn
			fac = min(10.0, fac)
			if rejected_i != 0 {
				fac = min(1.0, fac)
			}
			rejected_i = 0
			for j_i := 0; j_i < 4; j_i++ {
				y_v[j_i] = tmp_v[j_i]
				k_v[j_i] = k_v[(24 + j_i)]
			}
		} else {
			rejected_i = 1
			fac = max(0.2, fac)
		}
		h *= fac
	}
	return ((((y_v[0] + (y_v[1] * 0.5)) + (y_v[2] * 0.25)) + (y_v[3] * 0.125)) / sumv(y_v, 4))
}

func ngm(id_i int) float64 {
	a_v := make([]float64, 256)
	v_v := make([]float64, 16)
	w_v := make([]float64, 16)
	attack_v := make([]float64, 16)
	amax := 0.0
	for i_i := 0; i_i < 16; i_i++ {
		for j_i := 0; j_i < 16; j_i++ {
			entry := (float64((14 + ((((19 * i_i) + (13 * j_i)) + id_i) % 17))) / 128.0)
			a_v[((16 * i_i) + j_i)] = entry
			amax = max(amax, entry)
		}
		v_v[i_i] = 0.0625
	}
	scale_v := make([]float64, 256)
	for j_i := 0; j_i < 256; j_i++ {
		scale_v[j_i] = (a_v[j_i] / amax)
	}
	rho := 0.0
	for it_i := 0; it_i < 512; it_i++ {
		for i_i := 0; i_i < 16; i_i++ {
			w_v[i_i] = force(scale_v, v_v, i_i, 16)
		}
		rho = sumv(w_v, 16)
		res := 0.0
		for i_i := 0; i_i < 16; i_i++ {
			res = max(res, math.Abs((w_v[i_i] - (rho * v_v[i_i]))))
		}
		if res <= (5e-16 * rho) {
			break
		}
		den := (sumv(v_v, 16) + rho)
		for i_i := 0; i_i < 16; i_i++ {
			v_v[i_i] = ((v_v[i_i] + w_v[i_i]) / den)
		}
	}
	for i_i := 0; i_i < 16; i_i++ {
		v_v[i_i] = 0.0
	}
	for it2_i := 0; it2_i < 512; it2_i++ {
		for i_i := 0; i_i < 16; i_i++ {
			seed := (float64((8 + (i_i % 3))) / 1024.0)
			attack_v[i_i] = (seed + ((1.0 - seed) * (-math.Expm1((-v_v[i_i])))))
		}
		changed_i := 0
		for i_i := 0; i_i < 16; i_i++ {
			w_v[i_i] = force(a_v, attack_v, i_i, 16)
			old := (-math.Expm1((-v_v[i_i])))
			latest := (-math.Expm1((-w_v[i_i])))
			if math.Abs((old - latest)) > (4e-16 * latest) {
				changed_i = 1
			}
			v_v[i_i] = w_v[i_i]
		}
		if changed_i == 0 {
			break
		}
	}
	size := 0.0
	for i_i := 0; i_i < 16; i_i++ {
		size += ((1.0 - (float64((8 + (i_i % 3))) / 1024.0)) * math.Exp((-v_v[i_i])))
	}
	return (((rho * amax) + size) + seirs((0.45+(float64((id_i%31))/128.0)), (float64((8+(id_i%7)))/1024.0)))
}

func birthsum(w_v []float64, x float64) float64 {
	s := 0.0
	c := 0.0
	for j_i := 0; j_i < 32; j_i++ {
		v := (math.Exp((w_v[j_i] - (float64((j_i + 1)) * x))) - c)
		z := (s + v)
		c = ((z - s) - v)
		s = z
	}
	return s
}

func leslie(id_i int) float64 {
	f_v := make([]float64, 32)
	surv_v := make([]float64, 31)
	birth_v := make([]float64, 32)
	left_v := make([]float64, 32)
	wl_v := make([]float64, 32)
	stable_v := make([]float64, 32)
	right_v := make([]float64, 32)
	sens_v := make([]float64, 1024)
	elast_v := make([]float64, 1024)
	rows_v := make([]float64, 3232)
	loglife := 0.0
	life := 1.0
	net := 0.0
	correction := 0.0
	lo := (-1e+300)
	for j_i := 0; j_i < 32; j_i++ {
		f_v[j_i] = (float64((1 + (((j_i * 7) + (id_i % 31)) % 13))) / 64.0)
		right_v[j_i] = loglife
		birth_v[j_i] = (math.Log(f_v[j_i]) + loglife)
		lo = max(lo, (birth_v[j_i] / float64((j_i + 1))))
		a := ((life * f_v[j_i]) - correction)
		sn := (net + a)
		correction = ((sn - net) - a)
		net = sn
		if j_i < 31 {
			surv_v[j_i] = (float64((102 + ((j_i + id_i) % 15))) / 128.0)
			loglife += math.Log(surv_v[j_i])
			life *= surv_v[j_i]
		}
		rows_v[j_i] = (float64((1 + ((id_i + j_i) % 31))) / 16.0)
	}
	hi := (lo + math.Log(32.0))
	x := 0.0
	for k_i := 0; k_i < 110; k_i++ {
		x = (lo + (0.5 * (hi - lo)))
		y := birthsum(birth_v, x)
		if (x == lo) || (x == hi) || (y == 1.0) {
			break
		}
		if y > 1.0 {
			lo = x
		} else {
			hi = x
		}
	}
	lam := math.Exp(x)
	ws := (-1e+300)
	ls := (-1e+300)
	last := (-1e+300)
	mass := 0.0
	den := 0.0
	for j_i := 0; j_i < 32; j_i++ {
		i_i := (31 - j_i)
		y := math.Log(f_v[i_i])
		if i_i < 31 {
			z := (math.Log(surv_v[i_i]) + last)
			mx := max(y, z)
			y = (mx + math.Log((1.0 + math.Exp((min(y, z) - mx)))))
		}
		last = (y - x)
		left_v[i_i] = last
		ls = max(ls, last)
		right_v[j_i] -= (float64(j_i) * x)
		ws = max(ws, right_v[j_i])
		w := math.Exp((birth_v[j_i] - (float64((j_i + 1)) * x)))
		mass += w
		den += (float64((j_i + 1)) * w)
	}
	scaled_v := make([]float64, 32)
	age := 0.0
	for j_i := 0; j_i < 32; j_i++ {
		scaled_v[j_i] = math.Exp((right_v[j_i] - ws))
		age += scaled_v[j_i]
		wl_v[j_i] = math.Exp((left_v[j_i] - ls))
	}
	h := 0.0
	a := (ws + math.Log(age))
	pairing := 0.0
	correction = 0.0
	for j_i := 0; j_i < 32; j_i++ {
		term := ((wl_v[j_i] * scaled_v[j_i]) - correction)
		nxt := (pairing + term)
		correction = ((nxt - pairing) - term)
		pairing = nxt
	}
	for j_i := 0; j_i < 32; j_i++ {
		stable_v[j_i] = math.Exp((right_v[j_i] - a))
		i_i := (31 - j_i)
		f := (math.Exp((birth_v[i_i] - (float64((i_i + 1)) * x))) / den)
		elast_v[i_i] = f
		if i_i < 31 {
			elast_v[(((i_i + 1) * 32) + i_i)] = h
		}
		h += f
		factor := (wl_v[j_i] / pairing)
		for z_i := 0; z_i < 32; z_i++ {
			sens_v[((j_i * 32) + z_i)] = (factor * scaled_v[z_i])
		}
	}
	for i_i := 0; i_i < 100; i_i++ {
		s := 0.0
		c := 0.0
		for j_i := 0; j_i < 32; j_i++ {
			v := ((f_v[j_i] * rows_v[((i_i*32)+j_i)]) - c)
			z := (s + v)
			c = ((z - s) - v)
			s = z
			if j_i < 31 {
				rows_v[((((i_i + 1) * 32) + j_i) + 1)] = (rows_v[((i_i*32)+j_i)] * surv_v[j_i])
			}
		}
		rows_v[((i_i + 1) * 32)] = s
	}
	return (((((((lam + net) + (den / mass)) + sumv(stable_v, 32)) + (sumv(wl_v, 32) / 32.0)) + (sumv(sens_v, 1024) / 1024.0)) + sumv(elast_v, 1024)) + (sumv(rows_v, 3232) / 3232.0))
}

func gamma_tail(a float64, x float64, high_i int) float64 {
	shift := (x - a)
	delta := (shift / a)
	dev := ((a * math.Log1p(delta)) - shift)
	u := (1.0 / a)
	v := (u * u)
	rem := (u * ((1.0 / 12.0) + (v * (((-1.0) / 360.0) + (v * ((1.0 / 1260.0) + (v * (((-1.0) / 1680.0) + (v * ((1.0 / 1188.0) + (v * (((-691.0) / 360360.0) + (v * ((1.0 / 156.0) - ((v * 3617.0) / 122400.0)))))))))))))))
	if x < (a + 1.0) {
		s := 1.0
		term := 1.0
		for k_i := 1; k_i < 20000; k_i++ {
			term *= (x / (a + float64(k_i)))
			s += term
			if term <= (s * 2.2e-16) {
				break
			}
		}
		p := min(1.0, math.Exp((((dev - (0.5 * math.Log(a))) - (0.9189385332046728 + rem)) + math.Log(s))))
		if high_i != 0 {
			return (1.0 - p)
		}
		return p
	}
	b := (shift + 1.0)
	c := 1e+300
	d := (1.0 / b)
	h := d
	for k_i := 1; k_i < 20000; k_i++ {
		k := float64(k_i)
		an := (k * (a - k))
		b += 2.0
		d = (1.0 / (b + (an * d)))
		c = (b + (an / c))
		f := (c * d)
		h *= f
		if math.Abs((f - 1.0)) < 8e-16 {
			break
		}
	}
	q := min(1.0, math.Exp((((dev + (0.5 * math.Log(a))) - (0.9189385332046728 + rem)) + math.Log(h))))
	if high_i != 0 {
		return q
	}
	return (1.0 - q)
}

func qgamma(a float64, p float64, high_i int) float64 {
	lo := 0.0
	hi := a
	for (gamma_tail(a, hi, high_i) < p) == (high_i == 0) {
		lo = hi
		hi *= 2.0
	}
	x := 0.0
	for j_i := 0; j_i < 1100; j_i++ {
		x = (lo + (0.5 * (hi - lo)))
		fx := gamma_tail(a, x, high_i)
		if (x == lo) || (x == hi) || (fx == p) {
			break
		}
		if (fx < p) == (high_i == 0) {
			lo = x
		} else {
			hi = x
		}
	}
	return x
}

func renew(id_i int) float64 {
	inc_v := make([]float64, 365)
	lam_v := make([]float64, 365)
	weights_v := []float64{0.125, 0.25, 0.5, 0.125}
	for j_i := 0; j_i < 365; j_i++ {
		inc_v[j_i] = (float64((1 + (((13 * j_i) + (id_i * 7)) % 37))) / 16.0)
		s := 0.0
		c := 0.0
		for k_i := 0; k_i < min(j_i, 4); k_i++ {
			y := ((inc_v[(j_i-(k_i+1))] * weights_v[k_i]) - c)
			z := (s + y)
			c = ((z - s) - y)
			s = z
		}
		lam_v[j_i] = s
	}
	total := 0.0
	for j_i := 1; j_i < 16; j_i++ {
		a := 2.0
		b := 1.0
		ac := 0.0
		bc := 0.0
		for k_i := j_i; k_i < (j_i + 350); k_i++ {
			u := (inc_v[k_i] - ac)
			v := (lam_v[k_i] - bc)
			sa := (a + u)
			sb := (b + v)
			ac = ((sa - a) - u)
			bc = ((sb - b) - v)
			a = sa
			b = sb
		}
		total += ((((((a + b) + (a / b)) + (math.Sqrt(a) / b)) + (qgamma(a, 0.025, 0) / b)) + (qgamma(a, 0.5, 0) / b)) + (qgamma(a, (1.0-0.975), 1) / b))
	}
	return (total / 10000.0)
}

func extinct(id_i int) float64 {
	mean := (1.5 + (float64((id_i % 71)) / 16.0))
	k := (0.25 + (float64((id_i % 33)) / 8.0))
	if k == 1.0 {
		return (1.0 / mean)
	}
	lo := 0.0
	hi := 1.0
	u := 0.5
	dep := 0.0
	for j_i := 0; j_i < 1150; j_i++ {
		u = (lo + (0.5 * (hi - lo)))
		dep = (k * math.Log1p(((mean * u) / k)))
		if (u == lo) || (u == hi) {
			break
		}
		if dep > (-math.Log1p((-u))) {
			lo = u
		} else {
			hi = u
		}
	}
	return math.Exp((-dep))
}

func main() {
	warm, a, b, c := 0.0, 0.0, 0.0, 0.0
	for i := 0; i < 500; i++ {
		warm += ngm(i) + leslie(i) + renew(i) + extinct(i)
	}
	if !(warm > 0.0) {
		panic("invalid warmup")
	}
	t := time.Now()
	for i := 0; i < 500; i++ {
		a += ngm(i)
	}
	ta := time.Since(t).Nanoseconds()
	t = time.Now()
	for i := 0; i < 5000; i++ {
		b += leslie(i)
	}
	tb := time.Since(t).Nanoseconds()
	t = time.Now()
	for i := 0; i < 1000; i++ {
		c += renew(i)
	}
	for i := 0; i < 20000; i++ {
		c += extinct(i)
	}
	tc := time.Since(t).Nanoseconds()
	fmt.Println(ta, tb, tc, uint64(a*1e6+0.5), uint64(b*1e6+0.5), uint64(c*1e6+0.5))
}
