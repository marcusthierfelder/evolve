package bssn

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// TestPsi4PlaneWave: a linearised plane wave travelling in +x,
// h_yy = −h_zz = a f(t−x), h_yz = b f(t−x). On the x-axis e_θ = −z,
// e_φ = y, so h₊ = −a f, h× = −b f and Ψ₄ = ḧ₊ − i ḧ× = −a f” + i b f”.
// A wrong sign of the magnetic part gives Ψ₄ ≈ 0 (that is Ψ₀).
func TestPsi4PlaneWave(t *testing.T) {
	const a, b, kw = 1e-6, 0.7e-6, 1.3
	f := func(u float64) float64 { return math.Sin(kw * u) }
	fp := func(u float64) float64 { return kw * math.Cos(kw*u) }
	for _, x0 := range []float64{2, -3.1} { // outgoing on +x; on −x the wave runs inwards
		par := DefaultParams()
		g := Ghosts(4)
		n, h := 16, 0.05
		org := [3]float64{x0 - float64(n)*h/2, -float64(n) * h / 2, -float64(n) * h / 2}
		lv := grid.NewLevel(0, nVarMax, 1, [3]int{n, n, n}, g, h, org, [3]bool{})
		for k := -g; k < n+g; k++ {
			for j := -g; j < n+g; j++ {
				for i := -g; i < n+g; i++ {
					x := lv.Coord(0, i)
					var gm, Kd [3][3]float64
					for d := 0; d < 3; d++ {
						gm[d][d] = 1
					}
					gm[1][1] += a * f(-x)
					gm[2][2] -= a * f(-x)
					gm[1][2] += b * f(-x)
					gm[2][1] = gm[1][2]
					Kd[1][1] = -0.5 * a * fp(-x)
					Kd[2][2] = 0.5 * a * fp(-x)
					Kd[1][2] = -0.5 * b * fp(-x)
					Kd[2][1] = Kd[1][2]
					det := gm[0][0]*(gm[1][1]*gm[2][2]-gm[1][2]*gm[2][1]) - gm[0][1]*(gm[1][0]*gm[2][2]-gm[1][2]*gm[2][0]) +
						gm[0][2]*(gm[1][0]*gm[2][1]-gm[1][1]*gm[2][0])
					chi := math.Pow(det, -1.0/3)
					// K = γ^ij K_ij (to first order: δ^ij K_ij = 0 here)
					p := lv.Idx(i, j, k)
					lv.U[iChi][p] = chi
					lv.U[iAlpha][p] = 1
					for c, ij := range [6][2]int{{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}} {
						lv.U[iGxx+c][p] = chi * gm[ij[0]][ij[1]]
						lv.U[iAxx+c][p] = chi * Kd[ij[0]][ij[1]]
					}
				}
			}
		}
		s := New(par)
		re := make([]float64, len(lv.U[0]))
		im := make([]float64, len(lv.U[0]))
		s.Psi4(lv, [3]float64{}, re, im)
		p := lv.Idx(n/2, n/2, n/2) // cell centre (x0+h/2, h/2, h/2)
		// the same via the smooth fields used for the extraction spheres
		eb := make([][]float64, NEB)
		for i := range eb {
			eb[i] = make([]float64, len(lv.U[0]))
		}
		s.EBFields(lv, eb)
		vals := make([]float64, NEB)
		for i := range vals {
			vals[i] = eb[i][p]
		}
		r2, i2 := Psi4At([3]float64{lv.Coord(0, n/2), lv.Coord(1, n/2), lv.Coord(2, n/2)}, vals)
		if math.Abs(r2-re[p]) > 1e-15 || math.Abs(i2-im[p]) > 1e-15 {
			t.Errorf("Psi4At %g%+gi != Psi4 %g%+gi", r2, i2, re[p], im[p])
		}
		xc := lv.Coord(0, n/2)
		fpp := -kw * kw * f(-xc)
		wantRe, wantIm := -a*fpp, b*fpp
		t.Logf("x0=%g: Ψ₄ = %.6e %+.6ei, expected %.6e %+.6ei (outgoing)", x0, re[p], im[p], wantRe, wantIm)
		if x0 > 0 {
			if math.Abs(re[p]-wantRe) > 0.02*math.Abs(wantRe) || math.Abs(im[p]-wantIm) > 0.02*math.Abs(wantIm) {
				t.Errorf("outgoing wave: Ψ₄ = %g%+gi, want %g%+gi", re[p], im[p], wantRe, wantIm)
			}
		} else if math.Hypot(re[p], im[p]) > 0.05*math.Hypot(wantRe, wantIm) {
			t.Errorf("ingoing wave: |Ψ₄| = %g, want ≈ 0", math.Hypot(re[p], im[p]))
		}
	}
}
