package amr_test

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/bssn"
)

// TestOctantVsFull evolves a puncture with and without octant symmetry
// through several Berger-Oliger steps and compares the results.
func TestOctantVsFull(t *testing.T) {
	run := func(oct bool) *amr.Hierarchy {
		sys := bssn.New(bssn.DefaultParams())
		cfg := amr.Config{Levels: 3, N: 20, HFine: 0.25, Ghosts: 3, Courant: 0.5, Octant: oct}
		if !oct {
			cfg.N = 40
		}
		h, err := amr.New(cfg, sys)
		if err != nil {
			t.Fatal(err)
		}
		f, _ := sys.Puncture(1, [3]float64{}, "one")
		h.SetInitialData(f)
		for i := 0; i < 3; i++ {
			h.Step()
		}
		return h
	}
	so, sf := run(true), run(false)
	var maxd float64
	for l := range so.Levels {
		lo, lf := so.Levels[l].Boxes[0], sf.Levels[l].Boxes[0]
		off := lf.N[0] / 2
		for v := range lo.U {
			for k := 0; k < lo.N[2]; k++ {
				for j := 0; j < lo.N[1]; j++ {
					for i := 0; i < lo.N[0]; i++ {
						a := lo.U[v][lo.Idx(i, j, k)]
						b := lf.U[v][lf.Idx(i+off, j+off, k+off)]
						maxd = math.Max(maxd, math.Abs(a-b))
					}
				}
			}
		}
	}
	t.Logf("max difference octant/full: %g", maxd)
	if maxd > 1e-10 || so.HasNaN() {
		t.Errorf("octant and full grid differ by %g", maxd)
	}
}

// TestQuadrantVsFull evolves a puncture off the origin on the x axis with
// quadrant symmetry (y,z > 0) and on the full grid and compares them.
func TestQuadrantVsFull(t *testing.T) {
	c := [3]float64{0.5, 0, 0}
	run := func(quad bool) *amr.Hierarchy {
		sys := bssn.New(bssn.DefaultParams())
		cfg := amr.Config{Levels: 3, N: 40, HFine: 0.25, Ghosts: 3, Courant: 0.5, Center: c}
		if quad {
			cfg.N, cfg.Quadrant = 20, true
		}
		h, err := amr.New(cfg, sys)
		if err != nil {
			t.Fatal(err)
		}
		f, _ := sys.Puncture(1, [3]float64{0.37, 0, 0}, "one")
		h.SetInitialData(f)
		for i := 0; i < 3; i++ {
			h.Step()
		}
		return h
	}
	sq, sf := run(true), run(false)
	var maxd float64
	for l := range sq.Levels {
		lq, lf := sq.Levels[l].Boxes[0], sf.Levels[l].Boxes[0]
		if lq.N[0] != lf.N[0] || lq.X0[0] != lf.X0[0] {
			t.Fatalf("level %d: x boxes differ", l)
		}
		off := lf.N[1] / 2
		for v := range lq.U {
			for k := 0; k < lq.N[2]; k++ {
				for j := 0; j < lq.N[1]; j++ {
					for i := 0; i < lq.N[0]; i++ {
						a := lq.U[v][lq.Idx(i, j, k)]
						b := lf.U[v][lf.Idx(i, j+off, k+off)]
						maxd = math.Max(maxd, math.Abs(a-b))
					}
				}
			}
		}
	}
	t.Logf("max difference quadrant/full: %g", maxd)
	if maxd > 1e-10 || sq.HasNaN() {
		t.Errorf("quadrant and full grid differ by %g", maxd)
	}
}
