package bssn

import "github.com/marcusthierfelder/evolve/nr/grid"

// Sources are the matter terms of the Einstein equations on the interior
// of a level (eq. 2.28): ρ = n_μ n_ν T^μν, S_i = -γ_iμ n_ν T^μν and
// S_ij = γ_iμ γ_jν T^μν (lower indices, not densitized).
type Sources struct {
	Rho []float64
	S   [3][]float64
	Sij [6][]float64
}

// NewSources allocates sources for n points.
func NewSources(n int) *Sources {
	s := &Sources{Rho: make([]float64, n)}
	for a := range s.S {
		s.S[a] = make([]float64, n)
	}
	for c := range s.Sij {
		s.Sij[c] = make([]float64, n)
	}
	return s
}

// Matter is a matter model coupled to BSSN. Its evolved fields follow the
// BSSN fields in the state vector; all methods get the BSSN part
// (metric) and the matter part (m, r) separately.
type Matter interface {
	NVar() int
	VarName(v int) string
	Parity(v, d int) float64
	NAux() int
	AuxName(a int) string
	// Prepare computes the primitive variables on all points of the level
	// (and may repair m, e.g. by setting atmosphere values) and returns
	// the sources on the interior.
	Prepare(lv *grid.Level, metric, m grid.State) *Sources
	// RHS adds the right hand side of the matter fields (after Prepare on
	// the same state). outer is true on the coarsest level.
	RHS(lv *grid.Level, metric, m, r grid.State, outer bool)
	// PostStep repairs the matter fields after a (sub)step.
	PostStep(lv *grid.Level, metric, m grid.State)
	// Analyse fills the matter aux fields (primitives) from lv.U.
	Analyse(lv *grid.Level, metric, m, aux grid.State)
}
