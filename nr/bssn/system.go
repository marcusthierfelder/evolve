package bssn

import (
	"fmt"
	"math"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// System is the BSSNOK + moving-puncture gauge system (implements
// amr.System).
type System struct {
	Par Params
	// Matter is the coupled matter model (nil: vacuum).
	Matter Matter
	// Cowling freezes the metric (only the matter is evolved).
	Cowling bool
}

// New returns the system for the given parameters.
func New(par Params) *System { return &System{Par: par} }

// Auxiliary (derived) fields.
const (
	AuxHam = iota // Hamiltonian constraint
	nAux
)

// NB is the number of BSSN fields: 24 with B^i, 21 for the integrated
// Gamma-driver. The matter fields follow.
func (s *System) NB() int {
	if s.Par.BDriver {
		return nVarMax
	}
	return iBetaz + 1
}

func (s *System) NVar() int {
	if s.Matter != nil {
		return s.NB() + s.Matter.NVar()
	}
	return s.NB()
}

func (s *System) NAux() int {
	if s.Matter != nil {
		return nAux + s.Matter.NAux()
	}
	return nAux
}

func (s *System) VarName(v int) string {
	if v >= s.NB() {
		return s.Matter.VarName(v - s.NB())
	}
	return varNames[v]
}

func (s *System) AuxName(a int) string {
	if a >= nAux {
		return s.Matter.AuxName(a - nAux)
	}
	return "ham"
}

func (s *System) Parity(v, d int) float64 {
	if v >= s.NB() {
		return s.Matter.Parity(v-s.NB(), d)
	}
	return parity[v][d]
}

// Interp: Lagrange for the metric, WENO for the matter.
func (s *System) Interp(v int) amr.InterpKind {
	if v >= s.NB() {
		return amr.WENO
	}
	return amr.Lagrange
}

func (s *System) RHS(lv *grid.Level, u, r grid.State, outer bool) {
	nb := s.NB()
	var src *Sources
	if s.Matter != nil {
		src = s.Matter.Prepare(lv, u[:nb], u[nb:])
	}
	if s.Cowling {
		for v := 0; v < nb; v++ {
			clear(r[v])
		}
	} else {
		bssnRHS(lv, &s.Par, u, r, nil, src)
		if outer {
			sommerfeldRHS(lv, u, r, nb)
		}
	}
	if s.Matter != nil {
		s.Matter.RHS(lv, u[:nb], u[nb:], r[nb:], outer)
	}
}

func (s *System) PostStep(lv *grid.Level, u grid.State) {
	nb := s.NB()
	if !s.Cowling {
		enforceAlgebraic(lv, &s.Par, u)
	}
	if s.Matter != nil {
		s.Matter.PostStep(lv, u[:nb], u[nb:])
	}
}

func (s *System) Analyse(lv *grid.Level) {
	nb := s.NB()
	var src *Sources
	if s.Matter != nil {
		src = s.Matter.Prepare(lv, lv.U[:nb], lv.U[nb:])
		s.Matter.Analyse(lv, lv.U[:nb], lv.U[nb:], lv.Aux[nAux:])
	}
	bssnRHS(lv, &s.Par, lv.U, nil, lv.Aux[AuxHam], src)
}

// Var returns the index of a field by name.
func (s *System) Var(name string) int {
	for v := 0; v < s.NVar(); v++ {
		if s.VarName(v) == name {
			return v
		}
	}
	return -1
}

// AuxVar returns the index of a derived field by name.
func (s *System) AuxVar(name string) int {
	for a := 0; a < s.NAux(); a++ {
		if s.AuxName(a) == name {
			return a
		}
	}
	return -1
}

// Puncture returns the initial data of a single puncture of mass m at c
// (see Punctures).
func (s *System) Puncture(m float64, c [3]float64, lapse string) (func(x [3]float64, u []float64), error) {
	return s.Punctures([]float64{m}, [][3]float64{c}, lapse)
}

// Punctures returns Brill-Lindquist initial data of punctures with bare
// masses m[i] at c[i], at rest: ψ = 1 + Σ m_i/(2 r_i), γ_ij = ψ⁴ δ_ij,
// K_ij = 0, β = 0 and α = 1 (lapse "one") or ψ⁻² ("psi2") (Brandt &
// Brügmann 1997); χ = ψ⁻⁴, γ̃ = δ, Ã = Γ̃ = B = 0.
func (s *System) Punctures(m []float64, c [][3]float64, lapse string) (func(x [3]float64, u []float64), error) {
	if lapse != "one" && lapse != "psi2" {
		return nil, fmt.Errorf("unknown initial lapse %q (one | psi2)", lapse)
	}
	return func(x [3]float64, u []float64) {
		psi := 1.0
		for i := range m {
			var r2 float64
			for d := 0; d < 3; d++ {
				r2 += (x[d] - c[i][d]) * (x[d] - c[i][d])
			}
			psi += m[i] / (2 * math.Sqrt(r2))
		}
		for v := range u {
			u[v] = 0
		}
		u[iChi] = math.Pow(psi, -4)
		u[iGxx], u[iGyy], u[iGzz] = 1, 1, 1
		u[iAlpha] = 1
		if lapse == "psi2" {
			u[iAlpha] = math.Pow(psi, -2)
		}
	}, nil
}

// Regrid forwards the movement of a box to the matter model (amr.Regridder).
func (s *System) Regrid(lv *grid.Level, shift [3]int) {
	if r, ok := s.Matter.(amr.Regridder); ok {
		r.Regrid(lv, shift)
	}
}

// DropBox forwards the removal of a box to the matter model.
func (s *System) DropBox(lv *grid.Level) {
	if r, ok := s.Matter.(amr.Regridder); ok {
		r.DropBox(lv)
	}
}

// CheckpointData forwards to the matter model (amr.Checkpointer).
func (s *System) CheckpointData(lv *grid.Level) [][]float64 {
	if c, ok := s.Matter.(amr.Checkpointer); ok {
		return c.CheckpointData(lv)
	}
	return nil
}

// RestoreData forwards to the matter model (amr.Checkpointer).
func (s *System) RestoreData(lv *grid.Level, data [][]float64) {
	if c, ok := s.Matter.(amr.Checkpointer); ok {
		c.RestoreData(lv, data)
	}
}
