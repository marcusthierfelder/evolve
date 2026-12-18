package gw

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

func TestSWSH(t *testing.T) {
	th, ph := 0.7, 1.9
	want := math.Sqrt(5/(64*math.Pi)) * (1 + math.Cos(th)) * (1 + math.Cos(th))
	if z := SWSH(-2, 2, 2, th, ph); cmplx.Abs(z-complex(want, 0)*cmplx.Exp(complex(0, 2*ph))) > 1e-14 {
		t.Errorf("Y22 = %v, want %v", z, want)
	}
	// ₋₂Y_2,−2 = √(5/64π) (1−cos θ)² e^{−2iφ}
	want = math.Sqrt(5/(64*math.Pi)) * (1 - math.Cos(th)) * (1 - math.Cos(th))
	if z := SWSH(-2, 2, -2, th, ph); cmplx.Abs(z-complex(want, 0)*cmplx.Exp(complex(0, -2*ph))) > 1e-14 {
		t.Errorf("Y2-2 = %v, want %v", z, want)
	}
	// orthonormality on the sphere
	s := NewSphere(1, [3]float64{}, 12, 6)
	dphi := 2 * math.Pi / float64(s.nphi)
	var maxErr float64
	for _, a := range s.modes {
		v := make([]complex128, len(s.pts))
		p := 0
		for _, th := range s.theta {
			for j := 0; j < s.nphi; j++ {
				v[p] = SWSH(-2, a.L, a.M, th, float64(j)*dphi)
				p++
			}
		}
		for k, c := range s.Project(v) {
			want := 0.0
			if s.modes[k] == a {
				want = 1
			}
			maxErr = math.Max(maxErr, cmplx.Abs(c-complex(want, 0)))
		}
	}
	if maxErr > 1e-12 {
		t.Errorf("orthonormality error %g", maxErr)
	}
}

type scalar struct{}

func (scalar) NVar() int                                     { return 1 }
func (scalar) NAux() int                                     { return 0 }
func (scalar) VarName(int) string                            { return "u" }
func (scalar) AuxName(int) string                            { return "" }
func (scalar) Parity(int, int) float64                       { return 1 }
func (scalar) RHS(*grid.Level, grid.State, grid.State, bool) {}
func (scalar) PostStep(*grid.Level, grid.State)              {}
func (scalar) Analyse(*grid.Level)                           {}
func (scalar) Interp(int) amr.InterpKind                     { return amr.Lagrange }

// TestExtract: Ψ₄ = Σ c_lm ₋₂Y_lm with ψ_{l,−m} = (−1)^l ψ̄_lm (equatorial
// symmetry: Ψ₄(π−θ, φ) = Ψ̄₄(θ, φ)) on a mesh-refined grid, with and
// without bitant symmetry.
func TestExtract(t *testing.T) {
	coef := map[Mode]complex128{{2, 2}: 0.3 - 0.2i, {3, 3}: 0.05 + 0.1i, {2, 1}: 0.02i, {4, 4}: -0.03}
	for md, c := range coef {
		f := 1.0
		if md.L%2 == 1 {
			f = -1
		}
		coef[Mode{md.L, -md.M}] = complex(f, 0) * cmplx.Conj(c)
	}
	field := func(x [3]float64) complex128 {
		r := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
		th, ph := math.Acos(x[2]/r), math.Atan2(x[1], x[0])
		var z complex128
		for md, c := range coef {
			z += c * SWSH(-2, md.L, md.M, th, ph)
		}
		return z / complex(r, 0) // r·Ψ₄ is independent of r
	}
	// the symmetry the extraction relies on
	if z1, z2 := field([3]float64{0.3, 0.5, 0.7}), field([3]float64{0.3, 0.5, -0.7}); cmplx.Abs(z1-cmplx.Conj(z2)) > 1e-14 {
		t.Fatalf("test field not equatorially symmetric: %v %v", z1, z2)
	}
	for _, bitant := range []bool{false, true} {
		h, err := amr.New(amr.Config{Levels: 3, N: 32, HFine: 0.5, Ghosts: 3, Courant: 0.5, Bitant: bitant}, scalar{})
		if err != nil {
			t.Fatal(err)
		}
		// smooth "fields": the Cartesian components of a vector field
		// v = r̂-independent smooth functions; Value builds Ψ₄ from x
		// directly (tests interpolation, mirroring and projection)
		src := Source{NF: 3,
			Fields: func(b *grid.Level, out [][]float64) {
				for k := 0; k < b.N[2]; k++ {
					for j := 0; j < b.N[1]; j++ {
						for i := 0; i < b.N[0]; i++ {
							p := b.Idx(i, j, k)
							out[0][p], out[1][p], out[2][p] = b.Coord(0, i), b.Coord(1, j), b.Coord(2, k)
						}
					}
				}
			},
			Parity: func(f, d int) float64 {
				if f == d {
					return -1
				}
				return 1
			},
			Value: func(_ [3]float64, v []float64) complex128 { return field([3]float64{v[0], v[1], v[2]}) },
		}
		e, err := NewExtractor(h, []float64{10, 25}, [3]float64{}, 16, 4, src)
		if err != nil {
			t.Fatal(err)
		}
		if _, err := NewExtractor(h, []float64{70}, [3]float64{}, 16, 4, src); err == nil {
			t.Errorf("r=70 outside the grid accepted")
		}
		res := e.Extract()
		for si, s := range e.Spheres {
			var maxErr float64
			for k, md := range s.ModeList() {
				maxErr = math.Max(maxErr, cmplx.Abs(res[si][k]-coef[md]))
			}
			t.Logf("bitant=%v r=%g: max mode error %.2e", bitant, s.R, maxErr)
			if maxErr > 1e-10 {
				t.Errorf("bitant=%v r=%g: mode error %g", bitant, s.R, maxErr)
			}
		}
	}
}
