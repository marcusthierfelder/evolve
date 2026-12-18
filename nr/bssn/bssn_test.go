package bssn

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// kerrSchild returns the ADM data of Schwarzschild in Kerr-Schild
// coordinates (a stationary solution with non-trivial metric, extrinsic
// curvature, lapse and shift).
func kerrSchild(m float64, x [3]float64) (g, Kd [3][3]float64, alpha float64, beta [3]float64) {
	r := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
	H := m / r
	var l [3]float64
	for i := range l {
		l[i] = x[i] / r
	}
	alpha = 1 / math.Sqrt(1+2*H)
	for i := 0; i < 3; i++ {
		beta[i] = 2 * H / (1 + 2*H) * l[i]
		for j := 0; j < 3; j++ {
			d := 0.0
			if i == j {
				d = 1
			}
			g[i][j] = d + 2*H*l[i]*l[j]
			Kd[i][j] = 2 * m * alpha / (r * r) * (d - (2+H)*l[i]*l[j])
		}
	}
	return
}

func det3(g [3][3]float64) float64 {
	return g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[2][1]) -
		g[0][1]*(g[1][0]*g[2][2]-g[1][2]*g[2][0]) +
		g[0][2]*(g[1][0]*g[2][1]-g[1][1]*g[2][0])
}

func inv3(g [3][3]float64) (u [3][3]float64) {
	d := det3(g)
	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			i1, i2 := (j+1)%3, (j+2)%3
			j1, j2 := (i+1)%3, (i+2)%3
			u[i][j] = (g[i1][j1]*g[i2][j2] - g[i1][j2]*g[i2][j1]) / d
		}
	}
	return
}

// bssnKS returns the BSSN variables of Kerr-Schild at x (Γ̃^i by accurate
// numerical differentiation of the analytic γ̃^ij).
func bssnKS(m float64, x [3]float64) [nVarMax]float64 {
	var u [nVarMax]float64
	g, Kd, alpha, beta := kerrSchild(m, x)
	gu := inv3(g)
	chi := math.Pow(det3(g), -1.0/3)
	var K float64
	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			K += gu[i][j] * Kd[i][j]
		}
	}
	u[iChi] = chi
	u[iK] = K
	u[iAlpha] = alpha
	for a := 0; a < 3; a++ {
		for b := a; b < 3; b++ {
			c := sym6[a][b]
			u[iGxx+c] = chi * g[a][b]
			u[iAxx+c] = chi * (Kd[a][b] - g[a][b]*K/3)
		}
		u[iBetax+a] = beta[a]
	}
	// Γ̃^i = -∂_j γ̃^ij
	gtu := func(y [3]float64) [3][3]float64 {
		g, _, _, _ := kerrSchild(m, y)
		gu := inv3(g)
		c := math.Pow(det3(g), 1.0/3)
		for i := range gu {
			for j := range gu {
				gu[i][j] *= c
			}
		}
		return gu
	}
	const e = 1e-3
	for j := 0; j < 3; j++ {
		var f [5][3][3]float64
		for s := -2; s <= 2; s++ {
			y := x
			y[j] += float64(s) * e
			f[s+2] = gtu(y)
		}
		for i := 0; i < 3; i++ {
			d := (f[0][i][j] - 8*f[1][i][j] + 8*f[3][i][j] - f[4][i][j]) / (12 * e)
			u[iGamx+i] -= d
		}
	}
	return u
}

// TestKerrSchildStationary checks that the BSSN right hand sides of the
// stationary Kerr-Schild solution vanish with 4th- or 6th-order
// convergence.
func TestKerrSchildStationary(t *testing.T) {
	for _, order := range []int{4, 6} {
		par := DefaultParams()
		par.Diss = 0
		par.Order = order
		g := Ghosts(order)
		center := [3]float64{1.5, 1.0, 2.0}
		errs := []float64{}
		for _, n := range []int{8, 16} {
			h := 0.4 / float64(n)
			var x0 [3]float64
			for d := range x0 {
				x0[d] = center[d] - float64(n)*h/2
			}
			lv := grid.NewLevel(0, nVarMax, 1, [3]int{n, n, n}, g, h, x0, [3]bool{})
			for k := -g; k < n+g; k++ {
				for j := -g; j < n+g; j++ {
					for i := -g; i < n+g; i++ {
						x := [3]float64{lv.Coord(0, i), lv.Coord(1, j), lv.Coord(2, k)}
						u := bssnKS(1, x)
						p := lv.Idx(i, j, k)
						for v := 0; v < nVarMax; v++ {
							lv.U[v][p] = u[v]
						}
					}
				}
			}
			bssnRHS(lv, &par, lv.U, lv.K, nil, nil)
			// error at the cell nearest to the centre
			p := lv.Idx(n/2, n/2, n/2)
			var e float64
			for v := iChi; v <= iGamz; v++ {
				e = math.Max(e, math.Abs(lv.K[v][p]))
			}
			bssnRHS(lv, &par, lv.U, nil, lv.Aux[0], nil)
			t.Logf("order %d n=%d h=%g  max|rhs|=%.3e  H=%.3e", order, n, h, e, lv.Aux[0][p])
			errs = append(errs, e)
		}
		// the evaluation point moves by h/2 between resolutions; demand
		// at least order-1
		want := math.Pow(2, float64(order-1))
		if r := errs[0] / errs[1]; r < want {
			t.Errorf("order %d: convergence factor %g, expected ~%g", order, r, 2*want)
		}
	}
}

// TestStencils checks the exactness of the stencils for polynomials.
func TestStencils(t *testing.T) {
	for _, order := range []int{4, 6} {
		h := 0.1
		o := newFD(order, h, 1)
		n := 21
		c := n / 2
		f := make([]float64, n)
		for deg := 0; deg <= order; deg++ {
			for i := range f {
				f[i] = math.Pow(float64(i-c)*h+0.3, float64(deg))
			}
			x := 0.3
			d1 := float64(deg) * math.Pow(x, float64(deg-1))
			d2 := float64(deg*(deg-1)) * math.Pow(x, float64(deg-2))
			if deg == 0 {
				d1, d2 = 0, 0
			}
			if deg == 1 {
				d2 = 0
			}
			if deg <= order {
				if e := math.Abs(o.d1(f, c, 1) - d1); e > 1e-9 {
					t.Errorf("order %d deg %d: d1 error %g", order, deg, e)
				}
				if e := math.Abs(o.d2(f, c, 1) - d2); deg <= order+1 && e > 1e-7 {
					t.Errorf("order %d deg %d: d2 error %g", order, deg, e)
				}
				for _, b := range []float64{1, -1} {
					if e := math.Abs(o.advect(f, c, 1, b) - b*d1); e > 1e-9 {
						t.Errorf("order %d deg %d b %g: advect error %g", order, deg, b, e)
					}
				}
			}
			// dissipation annihilates polynomials below its degree
			if deg < order+2 {
				if e := math.Abs(o.diss(f, c, 1)); e > 1e-8 {
					t.Errorf("order %d deg %d: diss %g", order, deg, e)
				}
			}
		}
	}
}

func BenchmarkRHS(b *testing.B) {
	par := DefaultParams()
	n := 48
	lv := grid.NewLevel(0, nVarMax, 1, [3]int{n, n, n}, 3, 0.1, [3]float64{}, [3]bool{true, true, true})
	sys := New(par)
	f, _ := sys.Puncture(1, [3]float64{}, "one")
	u := make([]float64, nVarMax)
	lv.ForAll(func(p int, x [3]float64) {
		f(x, u)
		for v := range u {
			lv.U[v][p] = u[v]
		}
	})
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		bssnRHS(lv, &par, lv.U, lv.K, nil, nil)
	}
	b.ReportMetric(float64(b.Elapsed().Nanoseconds())/float64(b.N)/float64(n*n*n), "ns/point")
}
