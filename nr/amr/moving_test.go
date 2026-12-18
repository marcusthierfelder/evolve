package amr

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// checkNesting verifies the geometry invariants of all boxes.
func checkNesting(t *testing.T, h *Hierarchy) {
	t.Helper()
	for l := 1; l < len(h.Levels); l++ {
		for bi, c := range h.Levels[l].Boxes {
			p := c.Parent
			found := false
			for _, q := range h.Levels[l-1].Boxes {
				found = found || q == p
			}
			if !found {
				t.Fatalf("level %d box %d: parent not on level %d", l, bi, l-1)
			}
			for d := 0; d < 3; d++ {
				if x := p.X0[d] + float64(c.Off[d])*p.H; math.Abs(x-c.X0[d]) > 1e-12 {
					t.Fatalf("level %d dir %d: X0 %g, parent+off %g", l, d, c.X0[d], x)
				}
				if c.Sym[d] {
					if c.Off[d] != 0 || !p.Sym[d] {
						t.Fatalf("level %d dir %d: symmetric with off %d", l, d, c.Off[d])
					}
					continue
				}
				lo, hi := limits(p, c.G, d)
				if c.Off[d] < lo || c.Off[d]+c.N[d]/2 > hi {
					t.Fatalf("level %d dir %d: cells [%d,%d) outside [%d,%d)", l, d, c.Off[d], c.Off[d]+c.N[d]/2, lo, hi)
				}
			}
			// boxes of a level do not overlap
			for bj, o := range h.Levels[l].Boxes {
				if bj <= bi {
					continue
				}
				overlap := true
				for d := 0; d < 3; d++ {
					alo, ahi := c.Extent(d)
					blo, bhi := o.Extent(d)
					overlap = overlap && alo < bhi && blo < ahi
				}
				if overlap {
					t.Fatalf("level %d: boxes %d and %d overlap", l, bi, bj)
				}
			}
		}
	}
}

// checkExact verifies that all boxes hold the polynomial.
func checkExact(t *testing.T, h *Hierarchy, poly func([3]float64) float64, what string) {
	t.Helper()
	for _, lv := range h.AllBoxes() {
		for _, st := range []grid.State{lv.U, lv.U0, lv.Up} {
			lv.ForInterior(func(p int, y [3]float64) {
				if d := math.Abs(st[0][p] - poly(y)); d > 1e-12*(1+math.Abs(poly(y))) {
					t.Fatalf("%s level %d: error %g at %v", what, lv.L, d, y)
				}
			})
		}
	}
}

// TestMoveExact moves the boxes of a hierarchy with polynomial data (even
// in the symmetric directions, degree <= 5 per direction) and checks that
// every level still holds the exact values, that the nesting is proper and
// that the finest box follows the point.
func TestMoveExact(t *testing.T) {
	poly := func(x [3]float64) float64 {
		X, Y, Z := x[0], x[1], x[2]
		return 1 + 0.5*X*X - 0.2*Y*Y*Z*Z + 0.01*X*X*X*X*Y*Y
	}
	for _, quad := range []bool{false, true} {
		h, err := New(Config{Levels: 4, N: 24, HFine: 0.125, Ghosts: 3, Courant: 0.5, Octant: !quad, Quadrant: quad,
			Moving: 3, Objects: [][3]float64{{2, 0, 0}}}, scalar{})
		if err != nil {
			t.Fatal(err)
		}
		h.SetInitialData(func(x [3]float64, u []float64) { u[0] = poly(x) })
		checkNesting(t, h)
		xs := []float64{2, 2.3, 3.1, 4.4, 7.5, 9.2, 5, 1.2, 0.6, 0.2, 0, 1.9}
		if quad {
			xs = []float64{2, 2.3, -3.1, -4.4, -7.5, 9.2, 5, 1.2, -0.6, 0.2, 0, 1.9}
		}
		for _, x := range xs {
			h.Objects[0] = [3]float64{x, 0, 0}
			h.regrid(h.FirstMoving())
			checkNesting(t, h)
			checkExact(t, h, poly, "move")
			f := h.Finest().Boxes[0]
			lo, hi := f.Extent(0)
			if !(lo <= x && x <= hi) || !f.Sym[0] && math.Abs((lo+hi)/2-x) > 2*f.H+1e-12 {
				t.Errorf("x=%g: finest box [%g,%g] not centred on the point", x, lo, hi)
			}
			l1 := h.Levels[1].Boxes[0]
			a, b := l1.Extent(0)
			t.Logf("quadrant %v x=%4.1f: finest [%6.3f,%6.3f] sym %v, level 1 [%6.3f,%6.3f]", quad, x, lo, hi, f.Sym[0], a, b)
		}
		if h.Moves == 0 {
			t.Error("no box moved")
		}
	}
}

// TestTwoObjects follows two objects on a shrinking circle in the xy plane
// (bitant symmetry): two boxes per fine level that merge into one box when
// they come close; all data stay exact, every object stays in a box of the
// finest level. Then the refinement around one object is reduced and
// increased again (boxes removed and added).
func TestTwoObjects(t *testing.T) {
	poly := func(x [3]float64) float64 {
		X, Y, Z := x[0], x[1], x[2]
		return 1 + 0.3*X - 0.2*Y + 0.5*X*Y + 0.1*Z*Z + 0.01*X*X*X*Y*Y
	}
	h, err := New(Config{Levels: 5, N: 24, HFine: 0.0625, Ghosts: 3, Courant: 0.5, Bitant: true,
		Moving: 4, Objects: [][3]float64{{3, 0, 0}, {-3, 0, 0}}}, scalar{})
	if err != nil {
		t.Fatal(err)
	}
	var log []string
	h.Log = func(s string) { log = append(log, s) }
	h.SetInitialData(func(x [3]float64, u []float64) { u[0] = poly(x) })
	checkNesting(t, h)
	count := func() []int {
		var n []int
		for _, lev := range h.Levels {
			n = append(n, len(lev.Boxes))
		}
		return n
	}
	t.Logf("start: boxes per level %v", count())
	if n := len(h.Finest().Boxes); n != 2 {
		t.Fatalf("finest level: %d boxes, want 2", n)
	}
	for k := 0; k <= 60; k++ {
		phi := 0.15 * float64(k)
		r := 3 * (1 - float64(k)/62)
		h.Objects[0] = [3]float64{r * math.Cos(phi), r * math.Sin(phi), 0}
		h.Objects[1] = [3]float64{-r * math.Cos(phi), -r * math.Sin(phi), 0}
		h.regrid(h.FirstMoving())
		checkNesting(t, h)
		checkExact(t, h, poly, "orbit")
		for i, o := range h.Objects {
			if h.BoxAt(len(h.Levels)-1, o) == nil {
				t.Fatalf("k=%d: object %d at %v not in a finest box", k, i, o)
			}
		}
		if k%10 == 0 {
			t.Logf("r=%.2f phi=%.2f: boxes per level %v", r, phi, count())
		}
	}
	if n := len(h.Finest().Boxes); n != 1 {
		t.Errorf("finest level: %d boxes at the end, want 1 (merged)", n)
	}
	// less and more refinement around object 0
	h.Objects[0], h.Objects[1] = [3]float64{3, 0, 0}, [3]float64{-3, 0, 0}
	h.regrid(h.FirstMoving())
	h.SetObjectLevel(0, 2)
	h.regrid(h.FirstMoving())
	checkNesting(t, h)
	checkExact(t, h, poly, "remove")
	if n := len(h.Finest().Boxes); n != 1 {
		t.Errorf("after removing: %d finest boxes, want 1", n)
	}
	h.SetObjectLevel(0, 4)
	h.regrid(h.FirstMoving())
	checkNesting(t, h)
	checkExact(t, h, poly, "add")
	if n := len(h.Finest().Boxes); n != 2 {
		t.Errorf("after adding: %d finest boxes, want 2", n)
	}
	t.Logf("%d moves, %d rebuilds, %d log lines, e.g. %q", h.Moves, h.Rebuilds, len(log), log[0])
}

// TestMovingODE integrates du/dt = u while the boxes move with constant
// speed: the cells newly covered by a box get their values (also of the
// older time levels) from the parent by time interpolation, so the
// solution has to stay e^t up to the time-integration error.
func TestMovingODE(t *testing.T) {
	run := func(moving int) (float64, int) {
		h, err := New(Config{Levels: 4, N: 24, HFine: 0.125, Ghosts: 3, Courant: 0.25, Octant: true,
			Moving: moving, Objects: [][3]float64{{2, 0, 0}}}, expo{})
		if err != nil {
			t.Fatal(err)
		}
		if moving > 0 {
			h.Tracker = func(lv *grid.Level, _ [3]float64) ([3]float64, bool) {
				return [3]float64{2 + 1.5*lv.T, 0, 0}, true
			}
		}
		h.SetInitialData(func(_ [3]float64, u []float64) { u[0] = 1 })
		for h.Time() < 2-1e-12 {
			h.Step()
		}
		var e float64
		for _, lv := range h.AllBoxes() {
			lv.ForInterior(func(p int, _ [3]float64) {
				e = math.Max(e, math.Abs(lv.U[0][p]-math.Exp(lv.T)))
			})
		}
		return e, h.Moves
	}
	es, _ := run(0)
	em, moves := run(3)
	t.Logf("static error %.3e, moving error %.3e (%d moves)", es, em, moves)
	if moves < 10 {
		t.Errorf("only %d moves", moves)
	}
	if em > 10*es {
		t.Errorf("moving boxes: error %g vs static %g", em, es)
	}
}
