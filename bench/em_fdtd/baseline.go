// Apples-to-apples Go baseline for the 6-language EM & acoustic FDTD benchmark.
package main

import (
	"fmt"
	"math"
	"os"
	"time"
)

func ricker(amp, t0, f0, t float64) float64 {
	u := 3.141592653589793 * f0 * (t - t0)
	u2 := u * u
	return amp * (1.0 - 2.0*u2) * math.Exp(-u2)
}

func cpmlCoeffs(n, pml int, d, dt, cRef float64) (be, ae, kei, bh, ah, khi []float64) {
	kapMax := 1.5
	sigMax := 3.2 * kapMax * cRef / d
	alpMax := 0.04 * cRef / d
	pf := float64(pml)
	be, ae, kei = make([]float64, n), make([]float64, n), make([]float64, n)
	bh, ah, khi = make([]float64, n), make([]float64, n), make([]float64, n)
	for i := 0; i < n; i++ {
		kei[i], khi[i] = 1.0, 1.0
		xie := 0.0
		if i < pml {
			xie = float64(pml-i) / pf
		} else if i >= n-pml {
			xie = float64(i-(n-1-pml)) / pf
		}
		if xie > 0.0 {
			x3 := xie * xie * xie
			sig := sigMax * x3
			kap := 1.0 + (kapMax-1.0)*x3
			alp := alpMax * (1.0 - xie)
			b := math.Exp(-(sig/kap + alp) * dt)
			den := sig*kap + kap*kap*alp
			be[i] = b
			if den > 0.0 {
				ae[i] = (sig / den) * (b - 1.0)
			}
			kei[i] = 1.0 / kap
		}
		xih := 0.0
		if i < n-1 {
			if i < pml {
				xih = (pf - (float64(i) + 0.5)) / pf
			} else if i >= n-1-pml {
				xih = ((float64(i) + 0.5) - float64(n-1-pml)) / pf
			}
		}
		if xih > 0.0 {
			x3 := xih * xih * xih
			sig := sigMax * x3
			kap := 1.0 + (kapMax-1.0)*x3
			alp := alpMax * (1.0 - xih)
			b := math.Exp(-(sig/kap + alp) * dt)
			den := sig*kap + kap*kap*alp
			bh[i] = b
			if den > 0.0 {
				ah[i] = (sig / den) * (b - 1.0)
			}
			khi[i] = 1.0 / kap
		}
	}
	return
}

func quant(x, scale float64) int64 {
	if x < 0.0 {
		return int64(x*scale - 0.5)
	}
	return int64(x*scale + 0.5)
}

func printResult(ms float64, v []float64) {
	sq, w := 0.0, 0.0
	for i, x := range v {
		sq += x * x
		w += x * float64(1+(i%101))
	}
	rms := math.Sqrt(sq / float64(len(v)))
	wm := w / float64(len(v))
	fmt.Printf("%.6f %d:%d:%d\n", ms, quant(rms, 1e7), quant(wm, 1e7), quant(sq, 1e4))
}

func runMaxwell2D() []float64 {
	const nx, ny, pml, steps = 256, 256, 12, 300
	const n, px2 = nx * ny, 2 * pml
	dt := 0.707 / math.Sqrt(2.0)
	invDx, invDy, c0Dt := 1.0, 1.0, dt
	chx, chy := dt, dt

	cb := make([]float64, n)
	for j := 0; j < ny; j++ {
		for i := 0; i < nx; i++ {
			if i < 148 {
				cb[j*nx+i] = c0Dt
			} else {
				cb[j*nx+i] = c0Dt / 2.25
			}
		}
	}
	ez := make([]float64, n)
	hx := make([]float64, n)
	hy := make([]float64, n)
	pezX := make([]float64, px2*ny)
	phyX := make([]float64, px2*ny)
	pezY := make([]float64, 2*pml*nx)
	phxY := make([]float64, 2*pml*nx)
	beX, aeX, keiX, bhX, ahX, khiX := cpmlCoeffs(nx, pml, 1.0, dt, 1.0)
	beY, aeY, keiY, bhY, ahY, khiY := cpmlCoeffs(ny, pml, 1.0, dt, 1.0)
	rstartH, rstartE := nx-1-pml, nx-pml

	for s := 0; s < steps; s++ {
		for j := 0; j < ny-1; j++ {
			if j < pml || j >= ny-1-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - 1 - pml))
				}
				bh, ah := bhY[j], ahY[j]
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dez := (ez[row+i+nx] - ez[row+i]) * invDy
					phxY[prow+i] = bh*phxY[prow+i] + ah*dez
				}
			}
		}
		for k := 0; k < (ny-1)*nx; k++ {
			hx[k] -= chy * (ez[k+nx] - ez[k])
		}
		for j := 0; j < ny-1; j++ {
			if j < pml || j >= ny-1-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - 1 - pml))
				}
				dk := khiY[j] - 1.0
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dez := (ez[row+i+nx] - ez[row+i]) * invDy
					hx[row+i] -= c0Dt * (dk*dez + phxY[prow+i])
				}
			}
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 0; q < pml; q++ {
				dez := (ez[row+q+1] - ez[row+q]) * invDx
				phyX[prow+q] = bhX[q]*phyX[prow+q] + ahX[q]*dez
			}
			for q := 0; q < pml; q++ {
				i := rstartH + q
				dez := (ez[row+i+1] - ez[row+i]) * invDx
				phyX[prow+pml+q] = bhX[i]*phyX[prow+pml+q] + ahX[i]*dez
			}
		}
		for k := nx; k < (ny-1)*nx-1; k++ {
			hy[k] += chx * (ez[k+1] - ez[k])
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 0; q < pml; q++ {
				dez := (ez[row+q+1] - ez[row+q]) * invDx
				hy[row+q] += c0Dt * ((khiX[q]-1.0)*dez + phyX[prow+q])
			}
			for q := 0; q < pml; q++ {
				i := rstartH + q
				dez := (ez[row+i+1] - ez[row+i]) * invDx
				hy[row+i] += c0Dt * ((khiX[i]-1.0)*dez + phyX[prow+pml+q])
			}
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 1; q < pml; q++ {
				dhy := (hy[row+q] - hy[row+q-1]) * invDx
				pezX[prow+q] = beX[q]*pezX[prow+q] + aeX[q]*dhy
			}
			for q := 0; q < pml-1; q++ {
				i := rstartE + q
				dhy := (hy[row+i] - hy[row+i-1]) * invDx
				pezX[prow+pml+q] = beX[i]*pezX[prow+pml+q] + aeX[i]*dhy
			}
		}
		for j := 1; j < ny-1; j++ {
			if j < pml || j >= ny-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - pml))
				}
				be, ae := beY[j], aeY[j]
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dhx := (hx[row+i] - hx[row+i-nx]) * invDy
					pezY[prow+i] = be*pezY[prow+i] + ae*dhx
				}
			}
		}
		for k := nx + 1; k < (ny-1)*nx-1; k++ {
			dhy := (hy[k] - hy[k-1]) * invDx
			dhx := (hx[k] - hx[k-nx]) * invDy
			ez[k] += cb[k] * (dhy - dhx)
		}
		for j := 1; j < ny-1; j++ {
			ez[j*nx] = 0.0
			ez[j*nx+nx-1] = 0.0
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 1; q < pml; q++ {
				dhy := (hy[row+q] - hy[row+q-1]) * invDx
				ez[row+q] += cb[row+q] * ((keiX[q]-1.0)*dhy + pezX[prow+q])
			}
			for q := 0; q < pml-1; q++ {
				i := rstartE + q
				dhy := (hy[row+i] - hy[row+i-1]) * invDx
				ez[row+i] += cb[row+i] * ((keiX[i]-1.0)*dhy + pezX[prow+pml+q])
			}
		}
		for j := 1; j < ny-1; j++ {
			if j < pml || j >= ny-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - pml))
				}
				dk := keiY[j] - 1.0
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dhx := (hx[row+i] - hx[row+i-nx]) * invDy
					ez[row+i] -= cb[row+i] * (dk*dhx + pezY[prow+i])
				}
			}
		}
		ez[128*nx+96] += ricker(1.0, 20.0, 0.08, float64(s+1)*dt)
	}
	return ez
}

func runMaxwell3D() []float64 {
	const nx, ny, nz, steps = 48, 48, 48, 100
	const nxy, n = nx * ny, nx * ny * nz
	dt := 0.55 / math.Sqrt(3.0)
	rx, ry, rz := dt, dt, dt
	ie := make([]float64, n)
	for i := range ie {
		ie[i] = 1.0
	}
	for k := 16; k < 32; k++ {
		for j := 16; j < 32; j++ {
			for i := 28; i < 40; i++ {
				ie[(k*ny+j)*nx+i] = 1.0 / 2.25
			}
		}
	}
	ex, ey, ez := make([]float64, n), make([]float64, n), make([]float64, n)
	hx, hy, hz := make([]float64, n), make([]float64, n), make([]float64, n)

	for s := 0; s < steps; s++ {
		for k := 0; k < nz-1; k++ {
			p0 := k * nxy
			for idx := p0; idx < p0+(ny-1)*nx; idx++ {
				hx[idx] = hx[idx] - ry*(ez[idx+nx]-ez[idx]) + rz*(ey[idx+nxy]-ey[idx])
			}
			for idx := p0 + nx; idx < p0+(ny-1)*nx-1; idx++ {
				hy[idx] = hy[idx] - rz*(ex[idx+nxy]-ex[idx]) + rx*(ez[idx+1]-ez[idx])
			}
		}
		for k := 1; k < nz-1; k++ {
			p0 := k * nxy
			for idx := p0; idx < p0+(ny-1)*nx-1; idx++ {
				hz[idx] = hz[idx] - rx*(ey[idx+1]-ey[idx]) + ry*(ex[idx+nx]-ex[idx])
			}
		}
		for k := 1; k < nz-1; k++ {
			p0 := k * nxy
			for idx := p0 + nx; idx < p0+(ny-1)*nx; idx++ {
				ex[idx] += ie[idx] * (ry*(hz[idx]-hz[idx-nx]) - rz*(hy[idx]-hy[idx-nxy]))
			}
			for idx := p0 + 1; idx < p0+(ny-1)*nx-1; idx++ {
				ey[idx] += ie[idx] * (rz*(hx[idx]-hx[idx-nxy]) - rx*(hz[idx]-hz[idx-1]))
			}
			for j := 0; j < ny-1; j++ {
				ey[p0+j*nx] = 0.0
				ey[p0+j*nx+nx-1] = 0.0
			}
		}
		for k := 0; k < nz-1; k++ {
			p0 := k * nxy
			for idx := p0 + nx + 1; idx < p0+(ny-1)*nx-1; idx++ {
				ez[idx] += ie[idx] * (rx*(hy[idx]-hy[idx-1]) - ry*(hx[idx]-hx[idx-nx]))
			}
			for j := 1; j < ny-1; j++ {
				ez[p0+j*nx] = 0.0
				ez[p0+j*nx+nx-1] = 0.0
			}
		}
		ez[(24*ny+24)*nx+18] += ricker(1.0, 10.0, 0.1, float64(s+1)*dt)
	}
	return ez
}

func runAcoustic2D() []float64 {
	const nx, ny, pml, steps = 256, 256, 12, 300
	const n, px2 = nx * ny, 2 * pml
	dt := 0.65 / (1.5 * math.Sqrt(2.0))
	invDx, invDy := 1.0, 1.0

	rho, kdt, bx, by := make([]float64, n), make([]float64, n), make([]float64, n), make([]float64, n)
	for j := 0; j < ny; j++ {
		for i := 0; i < nx; i++ {
			k := j*nx + i
			c, r := 1.0, 1.0
			if i >= 148 {
				c, r = 1.5, 2.0
			}
			rho[k] = r
			kdt[k] = r * c * c * dt
		}
	}
	for j := 0; j < ny; j++ {
		for i := 0; i < nx; i++ {
			k := j*nx + i
			i1, j1 := i, j
			if i+1 < nx {
				i1 = i + 1
			}
			if j+1 < ny {
				j1 = j + 1
			}
			bx[k] = dt / (0.5 * (rho[k] + rho[j*nx+i1]))
			by[k] = dt / (0.5 * (rho[k] + rho[j1*nx+i]))
		}
	}
	p, vx, vy := make([]float64, n), make([]float64, n), make([]float64, n)
	ppX, pvxX := make([]float64, px2*ny), make([]float64, px2*ny)
	ppY, pvyY := make([]float64, 2*pml*nx), make([]float64, 2*pml*nx)
	beX, aeX, keiX, bhX, ahX, khiX := cpmlCoeffs(nx, pml, 1.0, dt, 1.5)
	beY, aeY, keiY, bhY, ahY, khiY := cpmlCoeffs(ny, pml, 1.0, dt, 1.5)
	rstartV, rstartP := nx-1-pml, nx-pml

	for s := 0; s < steps; s++ {
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 0; q < pml; q++ {
				dp := (p[row+q+1] - p[row+q]) * invDx
				pvxX[prow+q] = bhX[q]*pvxX[prow+q] + ahX[q]*dp
			}
			for q := 0; q < pml; q++ {
				i := rstartV + q
				dp := (p[row+i+1] - p[row+i]) * invDx
				pvxX[prow+pml+q] = bhX[i]*pvxX[prow+pml+q] + ahX[i]*dp
			}
		}
		for k := nx; k < (ny-1)*nx-1; k++ {
			vx[k] -= bx[k] * invDx * (p[k+1] - p[k])
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 0; q < pml; q++ {
				dp := (p[row+q+1] - p[row+q]) * invDx
				vx[row+q] -= bx[row+q] * ((khiX[q]-1.0)*dp + pvxX[prow+q])
			}
			for q := 0; q < pml; q++ {
				i := rstartV + q
				dp := (p[row+i+1] - p[row+i]) * invDx
				vx[row+i] -= bx[row+i] * ((khiX[i]-1.0)*dp + pvxX[prow+pml+q])
			}
		}
		for j := 0; j < ny-1; j++ {
			if j < pml || j >= ny-1-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - 1 - pml))
				}
				bh, ah := bhY[j], ahY[j]
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dp := (p[row+i+nx] - p[row+i]) * invDy
					pvyY[prow+i] = bh*pvyY[prow+i] + ah*dp
				}
			}
		}
		for k := 0; k < (ny-1)*nx; k++ {
			vy[k] -= by[k] * invDy * (p[k+nx] - p[k])
		}
		for j := 0; j < ny-1; j++ {
			if j < pml || j >= ny-1-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - 1 - pml))
				}
				dk := khiY[j] - 1.0
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dp := (p[row+i+nx] - p[row+i]) * invDy
					vy[row+i] -= by[row+i] * (dk*dp + pvyY[prow+i])
				}
			}
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 1; q < pml; q++ {
				dvx := (vx[row+q] - vx[row+q-1]) * invDx
				ppX[prow+q] = beX[q]*ppX[prow+q] + aeX[q]*dvx
			}
			for q := 0; q < pml-1; q++ {
				i := rstartP + q
				dvx := (vx[row+i] - vx[row+i-1]) * invDx
				ppX[prow+pml+q] = beX[i]*ppX[prow+pml+q] + aeX[i]*dvx
			}
		}
		for j := 1; j < ny-1; j++ {
			if j < pml || j >= ny-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - pml))
				}
				be, ae := beY[j], aeY[j]
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dvy := (vy[row+i] - vy[row+i-nx]) * invDy
					ppY[prow+i] = be*ppY[prow+i] + ae*dvy
				}
			}
		}
		for k := nx + 1; k < (ny-1)*nx-1; k++ {
			dvx := (vx[k] - vx[k-1]) * invDx
			dvy := (vy[k] - vy[k-nx]) * invDy
			p[k] -= kdt[k] * (dvx + dvy)
		}
		for j := 1; j < ny-1; j++ {
			p[j*nx] = 0.0
			p[j*nx+nx-1] = 0.0
		}
		for j := 1; j < ny-1; j++ {
			row, prow := j*nx, j*px2
			for q := 1; q < pml; q++ {
				dvx := (vx[row+q] - vx[row+q-1]) * invDx
				p[row+q] -= kdt[row+q] * ((keiX[q]-1.0)*dvx + ppX[prow+q])
			}
			for q := 0; q < pml-1; q++ {
				i := rstartP + q
				dvx := (vx[row+i] - vx[row+i-1]) * invDx
				p[row+i] -= kdt[row+i] * ((keiX[i]-1.0)*dvx + ppX[prow+pml+q])
			}
		}
		for j := 1; j < ny-1; j++ {
			if j < pml || j >= ny-pml {
				pr := j
				if j >= pml {
					pr = pml + (j - (ny - pml))
				}
				dk := keiY[j] - 1.0
				row, prow := j*nx, pr*nx
				for i := 1; i < nx-1; i++ {
					dvy := (vy[row+i] - vy[row+i-nx]) * invDy
					p[row+i] -= kdt[row+i] * (dk*dvy + ppY[prow+i])
				}
			}
		}
		p[128*nx+96] += ricker(1.0, 20.0, 0.08, float64(s+1)*dt)
	}
	return p
}

func main() {
	if len(os.Args) < 2 {
		fmt.Fprintln(os.Stderr, "usage: baseline <maxwell2d|maxwell3d|acoustic2d>")
		os.Exit(2)
	}
	switch os.Args[1] {
	case "maxwell2d":
		_ = runMaxwell2D()
		t0 := time.Now()
		res := runMaxwell2D()
		printResult(float64(time.Since(t0).Nanoseconds())*1e-6, res)
	case "maxwell3d":
		_ = runMaxwell3D()
		t0 := time.Now()
		res := runMaxwell3D()
		printResult(float64(time.Since(t0).Nanoseconds())*1e-6, res)
	case "acoustic2d":
		_ = runAcoustic2D()
		t0 := time.Now()
		res := runAcoustic2D()
		printResult(float64(time.Since(t0).Nanoseconds())*1e-6, res)
	default:
		fmt.Fprintf(os.Stderr, "unknown workload: %s\n", os.Args[1])
		os.Exit(2)
	}
}
