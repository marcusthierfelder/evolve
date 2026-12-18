package grhd

import (
	"fmt"
	"math"
	"sync"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/bssn"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Binary neutron stars on an orbit: conformally flat, maximally sliced
// initial data that solve both constraints (conformal transverse-traceless
// method with the source rescalings that make the problem well posed),
//
//	γ_ij = ψ⁴ δ_ij,  K_ij = ψ⁻² Ā_ij,  E = ψ⁻⁸ Ē,  S^i = ψ⁻¹⁰ S̄^i,
//	∂_j Ā^ij = 8π S̄^i,                         (momentum constraint)
//	Δψ = −⅛ Ā_ij Ā^ij ψ⁻⁷ − 2π Ē ψ⁻³.         (Hamiltonian constraint)
//
// Every star is a copy of the TOV star t with the conformal energy density
// Ē = ψ_TOV⁸ e_TOV (a single star at rest is the TOV solution) and the
// conformal momentum density S̄^i = σ(r) P^i, σ ∝ ψ_TOV¹⁰ (e+p)_TOV
// normalised to ∫σ d³x = 1 (total momentum P, the star moves as a whole).
// For such a spherical source the momentum constraint has a closed
// solution, the extended-source generalisation of Bowen-York: with
// Ā_ij = ∂_iW_j + ∂_jW_i − ⅔δ_ij ∂_kW^k, W^i = −2G P^i − ¼ ∂^i(P·x f),
// ΔG = −4πσ, Δ(P·x f) = ∂_i(−2G P^i),
//
//	Ā_ij = a (n_i P_j + n_j P_i) + b (P·n) δ_ij + c (P·n) n_i n_j,
//	a = −2G′ − ½f′,  b = G′ − ½f′,  c = G′ + (5/2) f′,
//	G′ = −m(r)/r²,  f′ = 2/r⁴ ∫₀^r r′ m(r′) dr′,  m(r) = ∫₀^r 4π r′² σ dr′,
//
// which outside the star is Bowen-York plus a term ∝ 1/r⁴ (and Bowen-York
// for a point source). The Hamiltonian constraint is solved on the boxes
// of the evolution grid (amr.SolveElliptic). The fluid follows from E and
// S_i on the cold polytrope: e + p = ρhW², S = (e + p) v.
//
// The stars are not in equilibrium (no tidal deformation, uniform
// velocity instead of an irrotational flow), so they oscillate somewhat
// and the orbit has some eccentricity.

// BNSStar is one star of the binary.
type BNSStar struct {
	C, P [3]float64 // centre and momentum
}

// BNSResult describes the solved data.
type BNSResult struct {
	MADM   float64
	M0     []float64 // rest masses of the stars (= that of the TOV star)
	Kappa  []float64 // scaling of Ē of the stars that gives them
	J      [3]float64
	Sweeps int
	VMax   float64 // largest fluid speed
}

type scalar1 struct{}

func (scalar1) NVar() int                                     { return 1 }
func (scalar1) NAux() int                                     { return 0 }
func (scalar1) VarName(int) string                            { return "u" }
func (scalar1) AuxName(int) string                            { return "" }
func (scalar1) Parity(int, int) float64                       { return 1 }
func (scalar1) RHS(*grid.Level, grid.State, grid.State, bool) {}
func (scalar1) PostStep(*grid.Level, grid.State)              {}
func (scalar1) Analyse(*grid.Level)                           {}
func (scalar1) Interp(int) amr.InterpKind                     { return amr.Lagrange }

// starProfile are the radial functions of a star on a uniform grid in r.
type starProfile struct {
	dr       float64
	R        float64 // isotropic radius
	ebar     []float64
	sigma    []float64
	m, integ []float64 // m(r), ∫ r m dr
}

func newStarProfile(t *TOV, eos EoS) *starProfile {
	const n = 4000
	sp := &starProfile{R: t.RIso, dr: t.RIso / n}
	poly := EoS{K: eos.K, Gamma: eos.Gamma}
	var norm float64
	for k := 0; k <= n; k++ {
		r := float64(k) * sp.dr
		rho, _, psi4 := t.At(math.Min(r, t.RIso*(1-1e-12)))
		if k == n {
			rho = 0
		}
		p, eps := poly.Cold(math.Max(rho, 1e-300))
		if rho <= 0 {
			p, eps = 0, 0
		}
		e := rho * (1 + eps)
		psi := math.Sqrt(math.Sqrt(psi4))
		sp.ebar = append(sp.ebar, math.Pow(psi, 8)*e)
		s := math.Pow(psi, 10) * (e + p)
		sp.sigma = append(sp.sigma, s)
		if k > 0 {
			r0 := r - sp.dr
			norm += 0.5 * sp.dr * 4 * math.Pi * (r0*r0*sp.sigma[k-1] + r*r*s)
		}
	}
	sp.m = make([]float64, n+1)
	sp.integ = make([]float64, n+1)
	for k := range sp.sigma {
		sp.sigma[k] /= norm
		if k > 0 {
			r, r0 := float64(k)*sp.dr, float64(k-1)*sp.dr
			sp.m[k] = sp.m[k-1] + 0.5*sp.dr*4*math.Pi*(r0*r0*sp.sigma[k-1]+r*r*sp.sigma[k])
			sp.integ[k] = sp.integ[k-1] + 0.5*sp.dr*(r0*sp.m[k-1]+r*sp.m[k])
		}
	}
	return sp
}

// at returns Ē, σ, G′ and f′ at radius r (linear interpolation).
func (sp *starProfile) at(r float64) (ebar, sigma, gp, fp float64) {
	n := len(sp.m) - 1
	if r >= sp.R {
		m, in := sp.m[n], sp.integ[n]+(r*r-sp.R*sp.R)/2*sp.m[n]
		return 0, 0, -m / (r * r), 2 * in / (r * r * r * r)
	}
	f := r / sp.dr
	k := min(int(f), n-1)
	w := f - float64(k)
	lin := func(a []float64) float64 { return (1-w)*a[k] + w*a[k+1] }
	ebar, sigma = lin(sp.ebar), lin(sp.sigma)
	if r < 1e-12 {
		return ebar, sigma, 0, 0
	}
	m, in := lin(sp.m), lin(sp.integ)
	return ebar, sigma, -m / (r * r), 2 * in / (r * r * r * r)
}

// bnsCurv returns Ā_ij (flat indices) and the source terms Ē, S̄^i at x;
// the Ē of star i is scaled by kappa[i]. star is the star containing x
// (−1: none).
func bnsCurv(sp *starProfile, stars []BNSStar, kappa []float64, x [3]float64) (A [3][3]float64, ebar float64, sbar [3]float64, star int) {
	star = -1
	for si, st := range stars {
		var n [3]float64
		var r2 float64
		for d := 0; d < 3; d++ {
			n[d] = x[d] - st.C[d]
			r2 += n[d] * n[d]
		}
		r := math.Sqrt(r2)
		e, sg, gp, fp := sp.at(r)
		if e > 0 {
			star = si
		}
		ebar += kappa[si] * e
		for d := 0; d < 3; d++ {
			sbar[d] += sg * st.P[d]
		}
		if r == 0 {
			continue
		}
		for d := 0; d < 3; d++ {
			n[d] /= r
		}
		pn := st.P[0]*n[0] + st.P[1]*n[1] + st.P[2]*n[2]
		a, b, c := -2*gp-0.5*fp, gp-0.5*fp, gp+2.5*fp
		for i := 0; i < 3; i++ {
			for j := 0; j < 3; j++ {
				dl := 0.0
				if i == j {
					dl = 1
				}
				A[i][j] += a*(n[i]*st.P[j]+n[j]*st.P[i]) + b*pn*dl + c*pn*n[i]*n[j]
			}
		}
	}
	return
}

// BinaryStars solves for the data of copies of the star t with the given
// centres and momenta on the boxes of cfg (the boxes of the evolution
// hierarchy built from cfg) and returns the initial data for
// amr.Hierarchy.SetInitialDataBoxes. The initial lapse is the product of
// the TOV lapses, the shift zero.
func (s *System) BinaryStars(t *TOV, bs *bssn.System, cfg amr.Config, stars []BNSStar, log func(string)) (
	func(b *grid.Level, p int, x [3]float64, u []float64), BNSResult, error) {
	var res BNSResult
	eos := s.Par.EoS
	if eos.Dust {
		return nil, res, fmt.Errorf("binary stars need pressure (eos poly or ideal)")
	}
	if log == nil {
		log = func(string) {}
	}
	sp := newStarProfile(t, eos)
	cfg.AdaptTol, cfg.Tracking = 0, false
	hs, err := amr.New(cfg, scalar1{})
	if err != nil {
		return nil, res, err
	}
	// initial guess: superposed TOV conformal factors
	psiTOV := func(x [3]float64) float64 {
		psi := 1.0
		for _, st := range stars {
			var r2 float64
			for d := 0; d < 3; d++ {
				r2 += (x[d] - st.C[d]) * (x[d] - st.C[d])
			}
			_, _, p4 := t.At(math.Sqrt(r2))
			psi += math.Sqrt(math.Sqrt(p4)) - 1
		}
		return psi
	}
	hs.SetInitialData(func(x [3]float64, u []float64) { u[0] = psiTOV(x) - 1 })
	kappa := make([]float64, len(stars))
	for i := range kappa {
		kappa[i] = 1
	}
	poly := EoS{K: eos.K, Gamma: eos.Gamma}
	aa := map[*grid.Level][]float64{}
	eb := map[*grid.Level][]float64{}
	setSources := func() {
		for _, b := range hs.AllBoxes() {
			if aa[b] == nil {
				aa[b], eb[b] = make([]float64, b.NPts()), make([]float64, b.NPts())
			}
			a, e := aa[b], eb[b]
			parCells(b, func(p int, x [3]float64) {
				A, ebar, _, _ := bnsCurv(sp, stars, kappa, x)
				var s2 float64
				for i := 0; i < 3; i++ {
					for j := 0; j < 3; j++ {
						s2 += A[i][j] * A[i][j]
					}
				}
				a[p], e[p] = s2/8, 2*math.Pi*ebar
			})
		}
	}
	src := func(b *grid.Level, p int, u float64) (float64, float64) {
		q := 1 / (1 + u)
		q2 := q * q
		q3 := q2 * q
		q7 := q3 * q3 * q
		return -aa[b][p]*q7 - eb[b][p]*q3, 7*aa[b][p]*q7*q + 3*eb[b][p]*q3*q
	}
	// rest mass of each star: ∫ √γ ρ W, √γ = ψ⁶, on the composite grid
	restMass := func() []float64 {
		m0 := make([]float64, len(stars))
		var mu sync.Mutex
		for _, b := range hs.AllBoxes() {
			cs := hs.Children(b)
			loc := make([]float64, len(stars))
			b.ForInterior(func(p int, x [3]float64) {
				i := int(math.Floor((x[0] - b.X0[0]) / b.H)) // cell indices
				j := int(math.Floor((x[1] - b.X0[1]) / b.H))
				k := int(math.Floor((x[2] - b.X0[2]) / b.H))
				for _, c := range cs {
					if i >= c.Off[0] && i < c.Off[0]+c.N[0]/2 && j >= c.Off[1] && j < c.Off[1]+c.N[1]/2 &&
						k >= c.Off[2] && k < c.Off[2]+c.N[2]/2 {
						return
					}
				}
				_, ebar, sbar, si := bnsCurv(sp, stars, kappa, x)
				if si < 0 || ebar <= 0 {
					return
				}
				psi := 1 + b.U[0][p]
				e, sabs := esPhys(ebar, sbar, psi)
				rho, v := fluidFromES(poly, e, sabs)
				loc[si] += math.Pow(psi, 6) * rho / math.Sqrt(1-v*v)
			})
			mu.Lock()
			for si := range m0 {
				m0[si] += loc[si] * b.H * b.H * b.H * hs.Cfg.SymFactor()
			}
			mu.Unlock()
		}
		return m0
	}
	for it := 0; ; it++ {
		setSources()
		if err := hs.SolveElliptic(0, src, amr.EllipticOpts{KeepGuess: true, Log: func(m string) {
			res.Sweeps++
			log(m)
		}}); err != nil {
			return nil, res, err
		}
		m0 := restMass()
		dev := 0.0
		for i := range stars {
			dev = math.Max(dev, math.Abs(m0[i]/t.M0-1))
		}
		log(fmt.Sprintf("rest masses %v (TOV %.6f), scaling of the energy density %v", fmtList(m0), t.M0, fmtList(kappa)))
		res.M0, res.Kappa = m0, append([]float64(nil), kappa...)
		if dev < 1e-6 {
			break
		}
		if it == 20 {
			return nil, res, fmt.Errorf("bns: rest masses do not converge (%v)", m0)
		}
		for i := range kappa {
			kappa[i] *= t.M0 / m0[i]
		}
	}
	// ADM mass from u ~ M/(2r) on level 0
	b0 := hs.Levels[0].Boxes[0]
	var c float64
	var nc int
	lo, hi := b0.Extent(0)
	rr := math.Max(hi, -lo)
	b0.ForInterior(func(p int, x [3]float64) {
		r := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
		if r > 0.8*rr && r < 0.85*rr {
			c += b0.U[0][p] * r
			nc++
		}
	})
	if nc > 0 {
		res.MADM = 2 * c / float64(nc)
	}
	for _, st := range stars {
		res.J[0] += st.C[1]*st.P[2] - st.C[2]*st.P[1]
		res.J[1] += st.C[2]*st.P[0] - st.C[0]*st.P[2]
		res.J[2] += st.C[0]*st.P[1] - st.C[1]*st.P[0]
	}

	// largest fluid speed
	for _, b := range hs.AllBoxes() {
		b.ForInterior(func(p int, x [3]float64) {
			_, ebar, sbar, _ := bnsCurv(sp, stars, kappa, x)
			if ebar > 0 {
				e, sabs := esPhys(ebar, sbar, 1+b.U[0][p])
				_, v := fluidFromES(poly, e, sabs)
				res.VMax = math.Max(res.VMax, v)
			}
		})
	}

	var match sync.Map
	find := func(b *grid.Level) *grid.Level {
		if sb, ok := match.Load(b); ok {
			return sb.(*grid.Level)
		}
		var found *grid.Level
		if b.L < len(hs.Levels) {
			for _, sb := range hs.Levels[b.L].Boxes {
				if sb.N == b.N && sb.X0 == b.X0 && sb.G == b.G {
					found = sb
				}
			}
		}
		match.Store(b, found)
		return found
	}
	nb := bs.NB()
	atm := s.atmosphere()
	init := func(b *grid.Level, p int, x [3]float64, u []float64) {
		var uu float64
		if sb := find(b); sb != nil {
			uu = sb.U[0][p]
		} else {
			fb := hs.FinestBoxAt(x)
			uu = fb.Interp(fb.U[0], x)
		}
		psi := 1 + uu
		A, ebar, sbar, _ := bnsCurv(sp, stars, kappa, x)
		for v := range u {
			u[v] = 0
		}
		chi := math.Pow(psi, -4)
		u[bssn.IChi] = chi
		u[bssn.IGxx], u[bssn.IGxx+3], u[bssn.IGxx+5] = 1, 1, 1
		f := chi / (psi * psi) // Ã_ij = χ K_ij = ψ⁻⁶ Ā_ij
		for i := 0; i < 3; i++ {
			for j := i; j < 3; j++ {
				u[bssn.IAxx+bssn.Sym6[i][j]] = f * A[i][j]
			}
		}
		alpha := 1.0
		for _, st := range stars {
			var r2 float64
			for d := 0; d < 3; d++ {
				r2 += (x[d] - st.C[d]) * (x[d] - st.C[d])
			}
			_, a, _ := t.At(math.Sqrt(r2))
			alpha *= a
		}
		u[bssn.IAlpha] = alpha

		w := atm
		if ebar > 0 {
			e, sabs := esPhys(ebar, sbar, psi)
			rho, _ := fluidFromES(poly, e, sabs)
			if rho > atm.rho {
				w.rho = rho
				w.p, w.eps = poly.Cold(rho)
				Q := e + w.p
				for d := 0; d < 3; d++ {
					// v^i = γ^ij S_j/(e+p), S_j = ψ⁻⁶ S̄^j (flat components)
					w.v[d] = sbar[d] / math.Pow(psi, 10) / Q
				}
			}
		}
		g := admFrom(chi, &[6]float64{1, 0, 0, 1, 0, 1})
		q := eos.cons(&w, &g)
		copy(u[nb:nb+nVar], q[:])
	}
	return init, res, nil
}

// fluidFromES returns ρ and the speed v of a cold polytropic fluid with
// energy density e = ρhW² − p and momentum density |S| = ρhW² v.
func fluidFromES(poly EoS, e, s float64) (rho, v float64) {
	f := func(rho float64) (float64, float64) {
		p, eps := poly.Cold(rho)
		Q := e + p
		v := s / Q
		W2 := 1 / (1 - v*v)
		return rho*(1+eps+p/rho)*W2 - Q, v
	}
	lo, hi := 0.0, e
	for f1, _ := f(hi); f1 < 0; f1, _ = f(hi) {
		hi *= 2
	}
	for it := 0; it < 100; it++ {
		mid := 0.5 * (lo + hi)
		if fm, _ := f(mid); fm > 0 {
			hi = mid
		} else {
			lo = mid
		}
		if hi-lo < 1e-14*hi {
			break
		}
	}
	rho = 0.5 * (lo + hi)
	_, v = f(rho)
	return rho, v
}

// parCells calls fn for every cell of b (including ghosts) in parallel.
func parCells(b *grid.Level, fn func(p int, x [3]float64)) {
	n := b.NT
	grid.ParallelFor(b.NPts(), 4096, func(_, lo, hi int) {
		for p := lo; p < hi; p++ {
			i, j, k := p%n[0]-b.G, (p/n[0])%n[1]-b.G, p/(n[0]*n[1])-b.G
			fn(p, [3]float64{b.Coord(0, i), b.Coord(1, j), b.Coord(2, k)})
		}
	})
}

// esPhys returns the physical energy density E = ψ⁻⁸ Ē and |S| =
// √(γ^ij S_i S_j) with S_i = ψ⁴ S^i = ψ⁻⁶ S̄^i.
func esPhys(ebar float64, sbar [3]float64, psi float64) (float64, float64) {
	p2 := psi * psi
	p4 := p2 * p2
	var s2 float64
	for d := 0; d < 3; d++ {
		s2 += sbar[d] * sbar[d]
	}
	// |S|² = ψ⁻⁴ Σ (ψ⁻⁶ S̄^i)² = ψ⁻¹⁶ Σ S̄^i²
	return ebar / (p4 * p4), math.Sqrt(s2) / (p4 * p4)
}

func fmtList(xs []float64) string {
	s := "["
	for i, x := range xs {
		if i > 0 {
			s += " "
		}
		s += fmt.Sprintf("%.6f", x)
	}
	return s + "]"
}
