package bssn

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// TestQuasiCircular checks the 2PN momentum against the Newtonian limit
// and its known size at D = 8 (equal masses, M = 1).
func TestQuasiCircular(t *testing.T) {
	pN := 0.25 * math.Sqrt(1/1000.0) // μ sqrt(M/D)
	if p := QuasiCircularMomentum(0.5, 0.5, 1000); math.Abs(p/pN-1) > 3e-3 {
		t.Errorf("D=1000: p=%g, Newtonian %g", p, pN)
	}
	p8 := QuasiCircularMomentum(0.5, 0.5, 8)
	t.Logf("D=8: p=%.5f (Newtonian %.5f)", p8, 0.25*math.Sqrt(1/8.0))
	if p8 < 0.095 || p8 > 0.12 {
		t.Errorf("D=8: p=%g outside [0.095, 0.12]", p8)
	}
}

// TestBowenYork solves the data of an orbiting binary (bitant symmetry,
// moving boxes around both punctures) and checks the puncture masses and
// that the Hamiltonian constraint is much smaller than without the
// correction u (only Brill-Lindquist + Bowen-York curvature).
func TestBowenYork(t *testing.T) {
	p := QuasiCircularMomentum(0.5, 0.5, 6)
	ps := []BYPuncture{
		{MTarget: 0.5, C: [3]float64{3, 0, 0}, P: [3]float64{0, p, 0}},
		{MTarget: 0.5, C: [3]float64{-3, 0, 0}, P: [3]float64{0, -p, 0}},
	}
	cfg := amr.Config{Levels: 6, N: 24, HFine: 1.0 / 16, Ghosts: 3, Courant: 0.5, Bitant: true,
		Moving: 3, Objects: [][3]float64{ps[0].C, ps[1].C}}
	s := New(DefaultParams())
	init, res, err := s.BowenYork(cfg, ps, "psi2", func(m string) { t.Log(m) })
	if err != nil {
		t.Fatal(err)
	}
	t.Logf("p=%.5f bare %v puncture %v M_ADM %.5f J %v (%d sweeps)", p, res.Bare, res.Mpunc, res.MADM, res.J, res.Sweeps)
	for _, m := range res.Mpunc {
		if math.Abs(m-0.5) > 1e-6 {
			t.Errorf("puncture mass %g", m)
		}
	}
	if res.MADM < 0.97 || res.MADM > 1.01 {
		t.Errorf("M_ADM = %g", res.MADM)
	}
	ham := func(withU bool) float64 {
		h, err := amr.New(cfg, s)
		if err != nil {
			t.Fatal(err)
		}
		h.SetInitialDataBoxes(func(b *grid.Level, q int, x [3]float64, u []float64) {
			init(b, q, x, u)
			if !withU {
				psi := psiBL(ps, res.Bare, x)
				u[iChi] = math.Pow(psi, -4)
				f := math.Pow(psi, -6)
				A := byCurv(ps, x)
				u[iAxx], u[iAxy], u[iAxz], u[iAyy], u[iAyz], u[iAzz] = f*A[0], f*A[1], f*A[2], f*A[3], f*A[4], f*A[5]
			}
		})
		h.Analyse()
		var out []float64
		for l := range h.Levels {
			l2, _ := h.Norm(l, func(b *grid.Level) []float64 { return b.Aux[AuxHam] }, 1)
			out = append(out, l2)
		}
		t.Logf("with u %v: |H|_2 per level %.2e", withU, out)
		return out[len(out)-1]
	}
	h1, h0 := ham(true), ham(false)
	t.Logf("|H|_2 (finest level, r > 1): with u %.3e, without %.3e", h1, h0)
	if h1 > h0/20 {
		t.Errorf("Hamiltonian constraint not reduced: %g vs %g", h1, h0)
	}
}
