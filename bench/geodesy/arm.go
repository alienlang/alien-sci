package main

import (
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"time"
)

func load(path string, n int) []float64 {
	b, err := os.ReadFile(path)
	if err != nil || len(b) != n*8 {
		panic("invalid fixture")
	}
	v := make([]float64, n)
	for i := range v {
		v[i] = math.Float64frombits(binary.LittleEndian.Uint64(b[i*8:]))
	}
	return v
}

func scan(p []float64, mode string, stride int) float64 {
	sum := 0.0
	for i := 0; i < len(p); i += stride {
		switch mode {
		case "inverse":
			var s, a, b, m, k1, k2, area float64
			WGS84.GenInverse(p[i], p[i+1], p[i+2], p[i+3], &s, &a, &b, &m, &k1, &k2, &area)
			sum += s + 0.25*m + 0.125*(a+2.0*b) + 3.0*(k1+k2) + 1e-9*area
		case "utm":
			sum += utm_value(p[i], p[i+1])
		case "ecef":
			sum += ecef_value(p[i], p[i+1], p[i+2])
		}
	}
	return sum
}

func quantize(x float64) int64 { return int64(x / 16.0) }

func main() {
	mode := os.Args[1]
	n, stride := 250000, 3
	if mode == "inverse" {
		n, stride = 50000, 4
	} else if mode == "utm" {
		stride = 2
	} else if mode != "ecef" {
		panic("invalid mode")
	}
	v := load(os.Args[2], n*stride)
	var ring []float64
	if mode == "ecef" {
		ring = load(os.Args[3], 20000)
	}
	k := 4096 * stride
	warm := scan(v[:k], mode, stride) + scan(v[k:k*2], mode, stride)
	if math.IsNaN(warm) || math.IsInf(warm, 0) {
		panic("invalid warmup")
	}
	t0 := time.Now()
	x := scan(v, mode, stride)
	var area, perimeter float64
	if mode == "ecef" {
		p := WGS84.PolygonInit(false)
		for i := 0; i < len(ring); i += 2 {
			p.AddPoint(ring[i], ring[i+1])
		}
		p.Compute(false, true, &area, &perimeter)
	}
	ns := time.Since(t0).Nanoseconds()
	check := "-"
	if mode == "ecef" {
		check = fmt.Sprintf("%d:%d", quantize(area*0.001), quantize(perimeter))
	}
	fmt.Printf("RESULT %d %d %s\n", ns, quantize(x), check)
}
