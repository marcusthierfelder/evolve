package grhd

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/bssn"
)

// Model A0 of the thesis (tab. 3.1): Γ=2, K=100, ρc=1.28e-3:
// M = 1.400, M0 = 1.506.
func TestTOV(t *testing.T) {
	tov, err := SolveTOV(EoS{K: 100, Gamma: 2}, 1.28e-3)
	if err != nil {
		t.Fatal(err)
	}
	t.Logf("M=%.4f M0=%.4f R=%.4f Riso=%.4f alpha_c=%.4f", tov.M, tov.M0, tov.R, tov.RIso, tov.alpha[0])
	if math.Abs(tov.M-1.400) > 2e-3 || math.Abs(tov.M0-1.506) > 2e-3 {
		t.Errorf("A0 masses wrong")
	}
	// unstable model U0: ρc = 4.94e15 g/cm³ = 8.0e-3, M = 1.448, M0 = 1.535
	// (tab. 3.1 lists M0 = 1.506, copied from A0)
	u0, err := SolveTOV(EoS{K: 100, Gamma: 2}, 8.0e-3)
	if err != nil {
		t.Fatal(err)
	}
	t.Logf("U0: M=%.4f M0=%.4f R=%.4f Riso=%.4f", u0.M, u0.M0, u0.R, u0.RIso)
	if math.Abs(u0.M-1.448) > 2e-3 || math.Abs(u0.M0-1.535) > 2e-3 {
		t.Errorf("U0 masses wrong")
	}
	// continuity at the surface
	_, a1, p1 := tov.At(tov.RIso * (1 - 1e-9))
	_, a2, p2 := tov.At(tov.RIso * (1 + 1e-9))
	if math.Abs(a1-a2) > 1e-6 || math.Abs(p1-p2) > 1e-6 {
		t.Errorf("surface jump: alpha %g %g psi4 %g %g", a1, a2, p1, p2)
	}
}

func TestCon2Prim(t *testing.T) {
	gt := [6]float64{1.1, 0.05, -0.02, 0.95, 0.03, 1.0}
	m := admFrom(0.7, &gt)
	for _, eos := range []EoS{{K: 100, Gamma: 2}, {Ideal: true, K: 100, Gamma: 2}, {Dust: true, K: 100, Gamma: 2}} {
		w := prim{rho: 1e-3, v: [3]float64{0.3, -0.2, 0.1}}
		w.p, w.eps = eos.Cold(w.rho)
		if eos.Ideal {
			w.eps *= 1.7
			w.p = eos.Pressure(w.rho, w.eps)
		}
		q := eos.cons(&w, &m)
		g := prim{rho: 0.5e-3, p: 1e-5}
		if !eos.con2prim(&q, &m, &g) {
			t.Fatalf("ideal=%v: no solution", eos.Ideal)
		}
		if math.Abs(g.rho-w.rho) > 1e-12 || math.Abs(g.eps-w.eps) > 1e-10 ||
			math.Abs(g.v[0]-w.v[0]) > 1e-10 || math.Abs(g.v[1]-w.v[1]) > 1e-10 {
			t.Errorf("ideal=%v: got %+v want %+v", eos.Ideal, g, w)
		}
	}
}

func TestRecon(t *testing.T) {
	n := 20
	w := make([]float64, n)
	for i := range w {
		w[i] = 1 + 0.5*float64(i)
	}
	wm, wp := make([]float64, n), make([]float64, n)
	for _, m := range []Recon{MinMod, MC2, CENO3} {
		reconstruct(m, w, wm, wp, 2, n-2)
		for i := 2; i < n-2; i++ {
			if math.Abs(wp[i]-(w[i]+0.25)) > 1e-14 || math.Abs(wm[i]-(w[i]-0.25)) > 1e-14 {
				t.Errorf("recon %d not exact for linear data at %d", m, i)
			}
		}
	}
	// step: no new extrema
	for i := range w {
		w[i] = 0
		if i >= n/2 {
			w[i] = 1
		}
	}
	for _, m := range []Recon{MinMod, MC2, CENO3} {
		reconstruct(m, w, wm, wp, 2, n-2)
		for i := 2; i < n-2; i++ {
			if wp[i] < 0 || wp[i] > 1 || wm[i] < 0 || wm[i] > 1 {
				t.Errorf("recon %d overshoot at %d: %g %g", m, i, wm[i], wp[i])
			}
		}
	}
}

// TestStars checks the superposed initial data of two stars: a single
// star is unchanged, and for two stars ψ⁵ e = ψ_1⁵ e_1 inside star 1 (so
// the Hamiltonian constraint Δψ = −2πψ⁵e holds exactly), with
// ψ = ψ_1 + ψ_2 − 1 and α = α_1 α_2.
func TestStars(t *testing.T) {
	poly := EoS{K: 100, Gamma: 2}
	for _, rho := range []float64{1e-6, 1e-4, 1.28e-3, 8e-3} {
		_, eps := poly.Cold(rho)
		if r := poly.rhoOfE(rho * (1 + eps)); math.Abs(r-rho) > 1e-13*rho {
			t.Errorf("rhoOfE: %g -> %g", rho, r)
		}
	}
	tov, err := SolveTOV(poly, 1.28e-3)
	if err != nil {
		t.Fatal(err)
	}
	s := New(Params{EoS: poly, Recon: MC2, Flux: HLLE, Fatm: 1e-10, Fthr: 100, RhoMax: 1.28e-3})
	bs := bssn.New(bssn.DefaultParams())
	bs.Matter = s
	nb := bs.NB()
	u := make([]float64, bs.NVar())
	// rest-frame density and conformal factor from the evolved fields
	get := func(f func([3]float64, []float64), x [3]float64) (rho, psi, alpha float64) {
		f(x, u)
		psi = math.Pow(u[bssn.IChi], -0.25)
		return u[nb+iD] / math.Pow(psi, 6), psi, u[bssn.IAlpha]
	}
	one, two := s.InitialData(tov, bs, 0), s.Stars(tov, bs, [][3]float64{{12, 0, 0}, {-12, 0, 0}}, 0)
	for _, r := range []float64{0, 2, 5, 7.9} {
		x := [3]float64{r + 0.1, 0.2, 0.3}
		rr := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
		rho0, a0, psi4 := tov.At(rr)
		rho1, psi1, al1 := get(one, x)
		if math.Abs(rho1-rho0) > 1e-12*rho0 || math.Abs(psi1*psi1*psi1*psi1-psi4) > 1e-12 || math.Abs(al1-a0) > 1e-12 {
			t.Errorf("single star changed at r=%g", rr)
		}
		// same point relative to the star at x = +12
		y := [3]float64{12 + x[0], x[1], x[2]}
		rho2, psi2, al2 := get(two, y)
		r2 := math.Sqrt((y[0]+12)*(y[0]+12) + y[1]*y[1] + y[2]*y[2])
		_, ao, po := tov.At(r2)
		psiO := math.Sqrt(math.Sqrt(po))
		if math.Abs(psi2-(psi1+psiO-1)) > 1e-12 || math.Abs(al2-a0*ao) > 1e-12 {
			t.Errorf("superposition wrong at r=%g", rr)
		}
		_, eps0 := poly.Cold(rho0)
		_, eps2 := poly.Cold(rho2)
		lhs, rhs := math.Pow(psi2, 5)*rho2*(1+eps2), math.Pow(psi1, 5)*rho0*(1+eps0)
		if math.Abs(lhs-rhs) > 1e-10*rhs {
			t.Errorf("r=%g: psi^5 e = %g, want %g", rr, lhs, rhs)
		}
		t.Logf("r=%4.1f: rho %.6e -> %.6e (psi %.5f -> %.5f)", rr, rho0, rho2, psi1, psi2)
	}
}

// TestScaleToMass: U0 in units of its mass has M = 1 and the same M0/M
// and R/M.
func TestScaleToMass(t *testing.T) {
	eos := EoS{K: 100, Gamma: 2}
	u0, err := SolveTOV(eos, 8e-3)
	if err != nil {
		t.Fatal(err)
	}
	e1, rc, u1, err := ScaleToMass(eos, 8e-3, 1)
	if err != nil {
		t.Fatal(err)
	}
	t.Logf("K=%.6g rho_c=%.6g: M=%.6f M0=%.6f R=%.5f Riso=%.5f", e1.K, rc, u1.M, u1.M0, u1.R, u1.RIso)
	if math.Abs(u1.M-1) > 1e-6 || math.Abs(u1.M0-u0.M0/u0.M) > 1e-5 || math.Abs(u1.R-u0.R/u0.M) > 1e-4 {
		t.Errorf("scaled model wrong")
	}
}
