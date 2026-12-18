package grhd

import (
	"fmt"
	"math"
	"sort"

	"github.com/marcusthierfelder/evolve/nr/bssn"
)

// TOV is a static spherical star (thesis ch. 3.1) in isotropic coordinates.
type TOV struct {
	EoS  EoS
	RhoC float64
	// results
	M, M0   float64 // gravitational and rest mass
	R, RIso float64 // Schwarzschild and isotropic radius
	// profile in isotropic radius
	r, rho, alpha, psi4 []float64
}

// SolveTOV integrates the TOV equations (3.3)-(3.5) for the polytrope of
// eos and central rest-mass density rhoC and maps them to isotropic
// coordinates (3.9)-(3.13).
func SolveTOV(eos EoS, rhoC float64) (*TOV, error) {
	K, G := eos.K, eos.Gamma
	edens := func(p float64) (e, rho float64) {
		if p <= 0 {
			return 0, 0
		}
		rho = math.Pow(p/K, 1/G)
		return rho + p/(G-1), rho
	}
	// y = (m, p, φ, I, m0) as functions of the Schwarzschild radius
	// I = ∫ (1-s)/(r s) dr, s = sqrt(1-2m/r) (eq. 3.12);
	// m0 = rest mass ∫ 4π r² ρ / s dr
	rhs := func(r float64, y [5]float64) (dy [5]float64) {
		e, rho := edens(y[1])
		s := math.Sqrt(1 - 2*y[0]/r)
		a := (y[0] + 4*math.Pi*r*r*r*y[1]) / (r * (r - 2*y[0]))
		dy[0] = 4 * math.Pi * r * r * e
		dy[1] = -(e + y[1]) * a
		dy[2] = a
		dy[3] = (1 - s) / (r * s)
		dy[4] = 4 * math.Pi * r * r * rho / s
		return
	}
	pc := K * math.Pow(rhoC, G)
	ec, _ := edens(pc)
	// series start
	h := 1e-4 * math.Pow(rhoC/1.28e-3, -0.5)
	r := h
	y := [5]float64{4 * math.Pi / 3 * ec * r * r * r, pc, 0, 0, 4 * math.Pi / 3 * rhoC * r * r * r}

	var rs, ps, phis, Is []float64
	push := func() {
		rs = append(rs, r)
		ps = append(ps, y[1])
		phis = append(phis, y[2])
		Is = append(Is, y[3])
	}
	push()
	step := func(y [5]float64, h float64) [5]float64 {
		add := func(a [5]float64, f float64, b [5]float64) (c [5]float64) {
			for i := range a {
				c[i] = a[i] + f*b[i]
			}
			return
		}
		k1 := rhs(r, y)
		k2 := rhs(r+h/2, add(y, h/2, k1))
		k3 := rhs(r+h/2, add(y, h/2, k2))
		k4 := rhs(r+h, add(y, h, k3))
		for i := range y {
			y[i] += h / 6 * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])
		}
		return y
	}
	for it := 0; ; it++ {
		if it > 10000000 {
			return nil, fmt.Errorf("tov: no surface found")
		}
		yn := step(y, h)
		if yn[1] <= 0 || math.IsNaN(yn[1]) {
			if h < 1e-13 {
				break
			}
			h /= 2
			continue
		}
		y = yn
		r += h
		push()
	}
	t := &TOV{EoS: eos, RhoC: rhoC, M: y[0], R: r, M0: y[4]}
	M, R := t.M, t.R
	// φ(R) = ln(1-2M/R)/2 (eq. 3.6)
	dphi := 0.5*math.Log(1-2*M/R) - y[2]
	// isotropic radius: r = C r̄ exp(I) (eqs. 3.12, 3.13)
	C := (math.Sqrt(R*R-2*M*R) + R - M) / (2 * R) * math.Exp(-y[3])
	t.RIso = C * R * math.Exp(y[3])
	n := len(rs)
	t.r = make([]float64, n+1)
	t.rho = make([]float64, n+1)
	t.alpha = make([]float64, n+1)
	t.psi4 = make([]float64, n+1)
	for i := 0; i < n; i++ {
		ri := C * rs[i] * math.Exp(Is[i])
		_, rho := edens(ps[i])
		t.r[i+1] = ri
		t.rho[i+1] = rho
		t.alpha[i+1] = math.Exp(phis[i] + dphi)
		t.psi4[i+1] = (rs[i] / ri) * (rs[i] / ri) // e^{2ψ} = (r̄/r)² (eq. 3.8; 3.10 has a typo)
	}
	// centre
	t.r[0] = 0
	t.rho[0] = rhoC
	t.alpha[0] = math.Exp(dphi)
	t.psi4[0] = 1 / (C * C)
	return t, nil
}

// At returns ρ, α and ψ⁴ at isotropic radius r.
func (t *TOV) At(r float64) (rho, alpha, psi4 float64) {
	if r >= t.RIso {
		psi := 1 + t.M/(2*r)
		return 0, (1 - t.M/(2*r)) / psi, psi * psi * psi * psi
	}
	n := len(t.r)
	i := sort.SearchFloat64s(t.r, r) - 1 // t.r[i] <= r < t.r[i+1]
	if i < 1 {
		i = 1
	}
	if i > n-3 {
		i = n - 3
	}
	// cubic Lagrange through i-1..i+2
	xs := t.r[i-1 : i+3]
	lag := func(f []float64) float64 {
		var s float64
		for a := 0; a < 4; a++ {
			w := 1.0
			for b := 0; b < 4; b++ {
				if b != a {
					w *= (r - xs[b]) / (xs[a] - xs[b])
				}
			}
			s += w * f[a]
		}
		return s
	}
	rho = math.Max(lag(t.rho[i-1:i+3]), 0)
	return rho, lag(t.alpha[i-1 : i+3]), lag(t.psi4[i-1 : i+3])
}

// InitialData returns the initial data of the star centred at the origin
// (see Stars).
func (s *System) InitialData(t *TOV, bs *bssn.System, vpert float64) func(x [3]float64, u []float64) {
	return s.Stars(t, bs, [][3]float64{{}}, vpert)
}

// Stars returns the initial data of copies of the star t centred at c[i]
// for the coupled system bs (BSSN fields followed by the matter fields):
// β = 0, K_ij = 0, γ_ij = ψ⁴ δ_ij plus atmosphere.
//
// A single star is the TOV solution: α = e^φ, ψ⁴ from the isotropic
// radius. Several stars (head-on collisions from rest) are superposed:
// ψ = 1 + Σ(ψ_i − 1), α = Π α_i, and the energy density of star i is
// rescaled, e = e_i (ψ_i/ψ)⁵, so that the Hamiltonian constraint
// Δψ = −2π ψ⁵ e holds exactly (the momentum constraint is trivial); ρ
// follows from e on the cold polytrope. The stars are then not in
// equilibrium, which for a head-on collision only matters little.
//
// The star is the polytrope (K, Γ) of the EoS; for an ideal gas it starts
// on the cold polytrope, for dust ρ is set to the total energy density
// e = ρ(1+ε) so that ρ_ADM (and the Hamiltonian constraint) is unchanged.
//
// vpert ≠ 0 adds the radial velocity perturbation (sec. 6.1)
// v^r = vpert sin(π r/R) inside each star (vpert < 0: inwards); the
// constraints are not solved again.
func (s *System) Stars(t *TOV, bs *bssn.System, c [][3]float64, vpert float64) func(x [3]float64, u []float64) {
	return s.StarsPunctures(t, bs, c, vpert, nil, nil, "one")
}

// StarsPunctures adds punctures of bare masses m[i] at pc[i] to the stars
// (e.g. a neutron star and a black hole): ψ gets the terms m_i/(2 r_i)
// (harmonic, the Hamiltonian constraint still holds exactly with the
// rescaled energy density) and α the factors ψ_i⁻² for lapse "psi2".
func (s *System) StarsPunctures(t *TOV, bs *bssn.System, c [][3]float64, vpert float64,
	m []float64, pc [][3]float64, lapse string) func(x [3]float64, u []float64) {
	nb := bs.NB()
	atm := s.atmosphere()
	eos := s.Par.EoS
	poly := EoS{K: eos.K, Gamma: eos.Gamma}
	return func(x [3]float64, u []float64) {
		psi, alpha := 1.0, 1.0
		var e, psiStar float64 // energy density and ψ of the star containing x
		var xs [3]float64      // x relative to that star
		var rs float64
		for i := range c {
			var y [3]float64
			var r2 float64
			for d := 0; d < 3; d++ {
				y[d] = x[d] - c[i][d]
				r2 += y[d] * y[d]
			}
			r := math.Sqrt(r2)
			rho, a, psi4 := t.At(r)
			pi := math.Sqrt(math.Sqrt(psi4))
			psi += pi - 1
			alpha *= a
			if rho > 0 {
				_, eps := poly.Cold(rho)
				e, psiStar, xs, rs = rho*(1+eps), pi, y, r
			}
		}
		for i := range m {
			var r2 float64
			for d := 0; d < 3; d++ {
				r2 += (x[d] - pc[i][d]) * (x[d] - pc[i][d])
			}
			pp := m[i] / (2 * math.Sqrt(r2))
			psi += pp
			if lapse == "psi2" {
				alpha /= (1 + pp) * (1 + pp)
			}
		}
		for v := range u {
			u[v] = 0
		}
		chi := math.Pow(psi, -4)
		u[bssn.IChi] = chi
		u[bssn.IGxx], u[bssn.IGxx+3], u[bssn.IGxx+5] = 1, 1, 1
		u[bssn.IAlpha] = alpha
		w := atm
		if e > 0 {
			e *= math.Pow(psiStar/psi, 5)
			rho := poly.rhoOfE(e)
			if rho > atm.rho {
				w.rho = rho
				w.p, w.eps = poly.Cold(rho)
				if eos.Dust {
					w.rho, w.p, w.eps = e, 0, 0
				}
				if vpert != 0 && rs > 0 {
					// v^r is the coordinate component; v^i = v^r x^i/r
					vr := vpert * math.Sin(math.Pi*rs/t.RIso)
					for d := 0; d < 3; d++ {
						w.v[d] = vr * xs[d] / rs
					}
				}
			}
		}
		g := admFrom(chi, &[6]float64{1, 0, 0, 1, 0, 1})
		q := eos.cons(&w, &g)
		copy(u[nb:nb+nVar], q[:])
	}
}

// rhoOfE inverts e = ρ(1+ε(ρ)) = ρ + Kρ^Γ/(Γ−1) on the cold polytrope.
func (e EoS) rhoOfE(en float64) float64 {
	rho := en
	for it := 0; it < 50; it++ {
		f := rho + e.K*math.Pow(rho, e.Gamma)/(e.Gamma-1) - en
		df := 1 + e.Gamma*e.K*math.Pow(rho, e.Gamma-1)/(e.Gamma-1)
		d := f / df
		rho -= d
		if rho <= 0 {
			rho = en * 1e-3
		}
		if math.Abs(d) < 1e-15*en {
			break
		}
	}
	return rho
}

// ScaleToMass rescales the polytropic model (eos.K, rhoC) to the units in
// which its gravitational mass is m (e.g. m = 1: lengths and times in units
// of the star's mass). With the length scale L ∝ K^(1/(2(Γ−1))) a factor
// s = m/M gives K' = K s^(2(Γ−1)) and ρ_c' = ρ_c/s²; the model is the
// same (same compactness, same stability), only the unit changes.
func ScaleToMass(eos EoS, rhoC, m float64) (EoS, float64, *TOV, error) {
	t, err := SolveTOV(eos, rhoC)
	if err != nil {
		return eos, rhoC, nil, err
	}
	s := m / t.M
	eos.K *= math.Pow(s, 2*(eos.Gamma-1))
	rhoC /= s * s
	t, err = SolveTOV(eos, rhoC)
	return eos, rhoC, t, err
}
