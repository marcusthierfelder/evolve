package amr

import (
	"math"
	"path/filepath"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// TestCheckpoint evolves du/dt = u with two moving boxes per level
// (bitant symmetry), writes a checkpoint in the middle, continues in a
// fresh hierarchy and compares with the uninterrupted run: the results
// must be bit-identical (also with rk45).
func TestCheckpoint(t *testing.T) {
	for _, integ := range []string{"rk4", "rk45"} {
		cfg := Config{Levels: 4, N: 24, HFine: 0.125, Ghosts: 3, Courant: 0.25, Bitant: true, Integrator: integ,
			Moving: 2, Objects: [][3]float64{{1.5, 0, 0}, {-1.5, 0, 0}}}
		mk := func() *Hierarchy {
			h, err := New(cfg, expo{})
			if err != nil {
				t.Fatal(err)
			}
			// the objects circle and approach each other
			h.Tracker = func(lv *grid.Level, x [3]float64) ([3]float64, bool) {
				s := 1.0
				if x[0]*math.Cos(lv.T)+x[1]*math.Sin(lv.T) < 0 {
					s = -1
				}
				r := 1.5 - 0.3*lv.T
				return [3]float64{s * r * math.Cos(lv.T), s * r * math.Sin(lv.T), 0}, true
			}
			return h
		}
		a := mk()
		a.SetInitialData(func(x [3]float64, u []float64) { u[0] = 1 + 0.1*x[0] })
		for i := 0; i < 6; i++ {
			a.Step()
		}
		path := filepath.Join(t.TempDir(), "ck.bin")
		if err := a.WriteCheckpoint(path, []byte("extra")); err != nil {
			t.Fatal(err)
		}
		b := mk()
		extra, err := b.ReadCheckpoint(path)
		if err != nil {
			t.Fatal(err)
		}
		if string(extra) != "extra" {
			t.Errorf("extra data %q", extra)
		}
		for i := 0; i < 6; i++ {
			a.Step()
			b.Step()
		}
		ab, bb := a.AllBoxes(), b.AllBoxes()
		if len(ab) != len(bb) {
			t.Fatalf("%s: %d vs %d boxes", integ, len(ab), len(bb))
		}
		for i := range ab {
			if ab[i].X0 != bb[i].X0 || ab[i].N != bb[i].N || ab[i].T != bb[i].T {
				t.Fatalf("%s: box %d differs", integ, i)
			}
			for _, st := range [][2]grid.State{{ab[i].U, bb[i].U}, {ab[i].U0, bb[i].U0}, {ab[i].Up, bb[i].Up}} {
				for p := range st[0][0] {
					if st[0][0][p] != st[1][0][p] {
						t.Fatalf("%s: box %d cell %d: %v vs %v", integ, i, p, st[0][0][p], st[1][0][p])
					}
				}
			}
		}
		t.Logf("%s: t=%g, %d boxes, %d moves, %d rebuilds: identical", integ, a.Time(), len(ab), a.Moves, a.Rebuilds)
	}
}
