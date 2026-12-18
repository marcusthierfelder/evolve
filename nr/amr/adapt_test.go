package amr

import (
	"math"
	"strings"
	"testing"
)

// TestAdapt checks the automatic refinement: smooth (polynomial) data need
// no fine boxes, which are removed level by level down to the first moving
// level; a narrow Gaussian needs fine levels, which are added again.
func TestAdapt(t *testing.T) {
	h, err := New(Config{Levels: 5, N: 24, HFine: 0.0625, Ghosts: 3, Courant: 0.5, Bitant: true,
		Moving: 3, Objects: [][3]float64{{3, 0, 0}, {-3, 0, 0}},
		AdaptTol: 1e-6, AdaptVars: []int{0}}, scalar{})
	if err != nil {
		t.Fatal(err)
	}
	var log []string
	h.Log = func(s string) { log = append(log, s) }
	poly := func(x [3]float64, u []float64) { u[0] = 1 + 0.1*x[0]*x[0]*x[1] - 0.05*x[2]*x[2] }
	gauss := func(x [3]float64, u []float64) {
		u[0] = 1
		for _, o := range h.Objects {
			r2 := (x[0]-o[0])*(x[0]-o[0]) + (x[1]-o[1])*(x[1]-o[1]) + x[2]*x[2]
			u[0] -= 0.5 * math.Exp(-r2/(0.35*0.35))
		}
	}
	levels := func() []int {
		var n []int
		for _, lev := range h.Levels {
			n = append(n, len(lev.Boxes))
		}
		return n
	}
	cycle := func(f func([3]float64, []float64), n int) {
		for k := 0; k < n; k++ {
			h.SetInitialData(f)
			h.adapt()
			h.regrid(h.FirstMoving())
			checkNesting(t, h)
		}
		h.SetInitialData(f)
	}
	t.Logf("start: %v", levels())
	cycle(poly, 6)
	t.Logf("smooth data: %v", levels())
	if d := h.Deepest(); d != h.FirstMoving()-1 {
		t.Errorf("smooth data: deepest level %d, want %d", d, h.FirstMoving()-1)
	}
	cycle(gauss, 6)
	t.Logf("Gaussian: %v, d = %.2e", levels(), h.LastDiff)
	if d := h.Deepest(); d < h.FirstMoving()+1 {
		t.Errorf("Gaussian: deepest level %d, want >= %d", d, h.FirstMoving()+1)
	}
	if n := len(h.Levels[h.Deepest()].Boxes); n != 2 {
		t.Errorf("Gaussian: %d boxes on the deepest level, want 2", n)
	}
	for _, s := range log {
		if strings.Contains(s, "object") {
			t.Log(s)
		}
	}
	// a new level is not removed right away
	before := h.Deepest()
	cycle(poly, 2)
	if h.Deepest() != before {
		t.Errorf("new level removed within the hold time")
	}
}
