package bssn

import (
	"fmt"
	"math"
	"sync"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Bowen-York puncture initial data (Bowen & York 1980, Brandt & Brügmann
// 1997): conformally flat, maximal slicing,
//
//	γ_ij = ψ⁴ δ_ij,  K_ij = ψ⁻² Â_ij,  ψ = 1 + Σ m_i/(2 r_i) + u,
//
// with the Bowen-York extrinsic curvature of punctures with momentum P and
// spin S (flat indices)
//
//	Â^ij = Σ 3/(2r²) [P^i n^j + P^j n^i - (δ^ij - n^i n^j) P·n]
//	     + Σ 3/r³ [(S×n)^i n^j + (S×n)^j n^i],
//
// and the regular correction u from the Hamiltonian constraint
//
//	Δu = -(Â_ij Â^ij / 8) (ψ_BL + u)⁻⁷,    ψ_BL = 1 + Σ m_i/(2 r_i),
//
// solved on the boxes of the evolution grid (amr.SolveElliptic, u ~ 1/r).
// The bare masses m_i are iterated such that the puncture masses
// M_i = m_i (1 + u_i + Σ_{j≠i} m_j/(2 D_ij)) take the wanted values.

// BYPuncture is one puncture of the Bowen-York data.
type BYPuncture struct {
	M       float64    // bare mass (start value; replaced by the iteration)
	MTarget float64    // wanted puncture mass (0: keep the bare mass)
	C       [3]float64 // position
	P, S    [3]float64 // momentum and spin
}

// BYResult describes the solved data.
type BYResult struct {
	Bare, Mpunc []float64 // bare and puncture masses
	MADM        float64   // ADM mass, Σ m_i + 2 lim r u
	J           [3]float64
	Sweeps      int
}

// byScalar is the system of the elliptic solve (one even field u).
type byScalar struct{}

func (byScalar) NVar() int                                     { return 1 }
func (byScalar) NAux() int                                     { return 0 }
func (byScalar) VarName(int) string                            { return "u" }
func (byScalar) AuxName(int) string                            { return "" }
func (byScalar) Parity(int, int) float64                       { return 1 }
func (byScalar) RHS(*grid.Level, grid.State, grid.State, bool) {}
func (byScalar) PostStep(*grid.Level, grid.State)              {}
func (byScalar) Analyse(*grid.Level)                           {}
func (byScalar) Interp(int) amr.InterpKind                     { return amr.Lagrange }

// byCurv returns Â_ij (xx, xy, xz, yy, yz, zz) at x.
func byCurv(ps []BYPuncture, x [3]float64) [6]float64 {
	var A [3][3]float64
	for _, q := range ps {
		var n [3]float64
		var r2 float64
		for d := 0; d < 3; d++ {
			n[d] = x[d] - q.C[d]
			r2 += n[d] * n[d]
		}
		r := math.Sqrt(r2)
		if r == 0 {
			continue
		}
		for d := 0; d < 3; d++ {
			n[d] /= r
		}
		pn := q.P[0]*n[0] + q.P[1]*n[1] + q.P[2]*n[2]
		sxn := [3]float64{q.S[1]*n[2] - q.S[2]*n[1], q.S[2]*n[0] - q.S[0]*n[2], q.S[0]*n[1] - q.S[1]*n[0]}
		cp, cs := 1.5/r2, 3/(r2*r)
		for i := 0; i < 3; i++ {
			for j := 0; j < 3; j++ {
				dl := 0.0
				if i == j {
					dl = 1
				}
				A[i][j] += cp*(q.P[i]*n[j]+q.P[j]*n[i]-(dl-n[i]*n[j])*pn) + cs*(sxn[i]*n[j]+sxn[j]*n[i])
			}
		}
	}
	return [6]float64{A[0][0], A[0][1], A[0][2], A[1][1], A[1][2], A[2][2]}
}

func psiBL(ps []BYPuncture, m []float64, x [3]float64) float64 {
	psi := 1.0
	for i, q := range ps {
		var r2 float64
		for d := 0; d < 3; d++ {
			r2 += (x[d] - q.C[d]) * (x[d] - q.C[d])
		}
		psi += m[i] / (2 * math.Sqrt(r2))
	}
	return psi
}

func cellCoord(b *grid.Level, p int) [3]float64 {
	n := b.NT
	i, j, k := p%n[0]-b.G, (p/n[0])%n[1]-b.G, p/(n[0]*n[1])-b.G
	return [3]float64{b.Coord(0, i), b.Coord(1, j), b.Coord(2, k)}
}

// BowenYork solves for the Bowen-York data on the boxes of cfg (the same
// boxes as the evolution hierarchy built from cfg) and returns the initial
// data for amr.Hierarchy.SetInitialDataBoxes (lapse "one" or "psi2").
func (s *System) BowenYork(cfg amr.Config, ps []BYPuncture, lapse string, log func(string)) (
	func(b *grid.Level, p int, x [3]float64, u []float64), BYResult, error) {
	var res BYResult
	if lapse != "one" && lapse != "psi2" {
		return nil, res, fmt.Errorf("unknown initial lapse %q (one | psi2)", lapse)
	}
	if log == nil {
		log = func(string) {}
	}
	cfg.AdaptTol, cfg.Tracking = 0, false
	hs, err := amr.New(cfg, byScalar{})
	if err != nil {
		return nil, res, err
	}
	hs.SetInitialData(func(_ [3]float64, u []float64) { u[0] = 0 })
	m := make([]float64, len(ps))
	for i, q := range ps {
		m[i] = q.M
		if m[i] <= 0 {
			m[i] = q.MTarget
		}
	}
	// Â_ij Â^ij / 8 and ψ_BL in every cell
	aa := map[*grid.Level][]float64{}
	psi0 := map[*grid.Level][]float64{}
	setPsi := func() {
		for _, b := range hs.AllBoxes() {
			if psi0[b] == nil {
				psi0[b] = make([]float64, b.NPts())
			}
			f := psi0[b]
			forAllPar(b, func(p int, x [3]float64) { f[p] = psiBL(ps, m, x) })
		}
	}
	for _, b := range hs.AllBoxes() {
		a := make([]float64, b.NPts())
		forAllPar(b, func(p int, x [3]float64) {
			A := byCurv(ps, x)
			a[p] = (A[0]*A[0] + A[3]*A[3] + A[5]*A[5] + 2*(A[1]*A[1]+A[2]*A[2]+A[4]*A[4])) / 8
		})
		aa[b] = a
	}
	src := func(b *grid.Level, p int, u float64) (float64, float64) {
		q := 1 / (psi0[b][p] + u)
		q2 := q * q
		q7 := q2 * q2 * q2 * q
		return -aa[b][p] * q7, 7 * aa[b][p] * q7 * q
	}
	uAt := func(x [3]float64) float64 {
		b := hs.FinestBoxAt(x)
		return b.Interp(b.U[0], x)
	}
	punc := func() []float64 {
		M := make([]float64, len(ps))
		for i, q := range ps {
			sum := 1 + uAt(q.C)
			for j, o := range ps {
				if j != i {
					var d2 float64
					for d := 0; d < 3; d++ {
						d2 += (q.C[d] - o.C[d]) * (q.C[d] - o.C[d])
					}
					sum += m[j] / (2 * math.Sqrt(d2))
				}
			}
			M[i] = m[i] * sum
		}
		return M
	}
	iterate := false
	for _, q := range ps {
		iterate = iterate || q.MTarget > 0
	}
	for it := 0; it < 30; it++ {
		setPsi()
		sweeps := 0
		err := hs.SolveElliptic(0, src, amr.EllipticOpts{KeepGuess: it > 0, Log: func(s string) { sweeps++; log("  " + s) }})
		res.Sweeps += sweeps
		if err != nil {
			return nil, res, err
		}
		M := punc()
		dev := 0.0
		for i, q := range ps {
			if q.MTarget > 0 {
				dev = math.Max(dev, math.Abs(M[i]-q.MTarget)/q.MTarget)
			}
		}
		log(fmt.Sprintf("Bowen-York iteration %d: bare masses %v, puncture masses %v", it, fmtF(m), fmtF(M)))
		if !iterate || dev < 1e-7 {
			res.Mpunc = M
			break
		}
		for i, q := range ps {
			if q.MTarget > 0 {
				m[i] *= q.MTarget / M[i]
			}
		}
		if it == 29 {
			return nil, res, fmt.Errorf("bowen-york: bare masses do not converge")
		}
	}
	res.Bare = append([]float64(nil), m...)
	// ADM mass from u ~ c/r on level 0 (outermost cells on the axes)
	b0 := hs.Levels[0].Boxes[0]
	var c float64
	var nc int
	b0.ForInterior(func(p int, x [3]float64) {
		r := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
		lo, hi := b0.Extent(0)
		if r > 0.8*math.Max(hi, -lo) && r < 0.85*math.Max(hi, -lo) {
			c += b0.U[0][p] * r
			nc++
		}
	})
	res.MADM = 0
	for _, x := range m {
		res.MADM += x
	}
	if nc > 0 {
		res.MADM += 2 * c / float64(nc)
	}
	for _, q := range ps {
		res.J[0] += q.C[1]*q.P[2] - q.C[2]*q.P[1] + q.S[0]
		res.J[1] += q.C[2]*q.P[0] - q.C[0]*q.P[2] + q.S[1]
		res.J[2] += q.C[0]*q.P[1] - q.C[1]*q.P[0] + q.S[2]
	}

	// the evolution boxes have the same geometry as the solver boxes
	// (called concurrently)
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
	init := func(b *grid.Level, p int, x [3]float64, u []float64) {
		sb := find(b)
		var uu float64
		if sb != nil {
			uu = sb.U[0][p]
		} else {
			uu = uAt(x)
		}
		psi := psiBL(ps, m, x) + uu
		for v := range u {
			u[v] = 0
		}
		chi := math.Pow(psi, -4)
		u[iChi] = chi
		u[iGxx], u[iGyy], u[iGzz] = 1, 1, 1
		A := byCurv(ps, x)
		f := chi / (psi * psi) // ψ⁻⁶: Ã_ij = χ K_ij = ψ⁻⁶ Â_ij
		u[iAxx], u[iAxy], u[iAxz], u[iAyy], u[iAyz], u[iAzz] = f*A[0], f*A[1], f*A[2], f*A[3], f*A[4], f*A[5]
		u[iAlpha] = 1
		if lapse == "psi2" {
			u[iAlpha] = 1 / (psi * psi)
		}
	}
	return init, res, nil
}

func fmtF(xs []float64) string {
	s := "["
	for i, x := range xs {
		if i > 0 {
			s += " "
		}
		s += fmt.Sprintf("%.6f", x)
	}
	return s + "]"
}

// QuasiCircularMomentum returns the tangential momentum of each body of a
// binary with masses m1, m2 at coordinate separation D on a circular orbit
// of the 2PN ADM Hamiltonian (Damour, Jaranowski & Schäfer 2000; in ADMTT
// coordinates, which agree with the puncture coordinates to this order up
// to small gauge differences): ∂H/∂r = 0 at fixed angular momentum.
func QuasiCircularMomentum(m1, m2, D float64) float64 {
	M := m1 + m2
	mu := m1 * m2 / M
	nu := mu / M
	r := D / M
	// reduced Hamiltonian for p ⊥ n, p² = j²/r²
	H := func(r, j float64) float64 {
		p2 := j * j / (r * r)
		p4 := p2 * p2
		return p2/2 - 1/r +
			(3*nu-1)/8*p4 - (3+nu)*p2/(2*r) + 1/(2*r*r) +
			(1-5*nu+5*nu*nu)/16*p4*p2 + (5-20*nu-3*nu*nu)*p4/(8*r) + (5+8*nu)*p2/(2*r*r) - (1+3*nu)/(4*r*r*r)
	}
	dHdr := func(j float64) float64 {
		e := 1e-6 * r
		return (H(r+e, j) - H(r-e, j)) / (2 * e)
	}
	// dH/dr < 0 for too large j (centrifugal), > 0 for too small j
	lo, hi := 0.5*math.Sqrt(r), 2*math.Sqrt(r)
	for i := 0; i < 200; i++ {
		mid := (lo + hi) / 2
		if dHdr(mid) > 0 {
			lo = mid
		} else {
			hi = mid
		}
	}
	j := (lo + hi) / 2
	return mu * j / r
}

// forAllPar calls f for every cell of b (including ghosts) in parallel.
func forAllPar(b *grid.Level, f func(p int, x [3]float64)) {
	grid.ParallelFor(b.NPts(), 4096, func(_, lo, hi int) {
		for p := lo; p < hi; p++ {
			f(p, cellCoord(b, p))
		}
	})
}
