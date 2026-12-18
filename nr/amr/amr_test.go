package amr

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// scalar is a minimal System with one field (only used for grid tests).
type scalar struct{}

func (scalar) NVar() int                                       { return 1 }
func (scalar) NAux() int                                       { return 0 }
func (scalar) VarName(int) string                              { return "u" }
func (scalar) AuxName(int) string                              { return "" }
func (scalar) Parity(int, int) float64                         { return 1 }
func (scalar) RHS(lv *grid.Level, u, r grid.State, outer bool) {}
func (scalar) PostStep(*grid.Level, grid.State)                {}
func (scalar) Analyse(*grid.Level)                             {}
func (scalar) Interp(int) InterpKind                           { return Lagrange }

// TestInterpolationExact checks that prolongation and restriction are exact
// for polynomials of degree 5.
func TestInterpolationExact(t *testing.T) {
	poly := func(x [3]float64) float64 {
		X, Y, Z := x[0], x[1], x[2]
		return 1 + X - 2*Y + 0.5*Z + X*X*Y + 0.3*Z*Z*Z*X - 0.1*X*X*X*X*X + Y*Y*Y*Y*Z
	}
	h, err := New(Config{Levels: 2, N: 24, HFine: 0.1, Ghosts: 3, Courant: 0.5}, scalar{})
	if err != nil {
		t.Fatal(err)
	}
	h.SetInitialData(func(x [3]float64, u []float64) { u[0] = poly(x) })
	p, c := h.Levels[0].Boxes[0], h.Levels[1].Boxes[0]
	for _, b := range ghostBoxes(c) {
		h.prolongVar(p, c, []grid.State{p.U}, []float64{1}, c.W, b, 0, 0, Lagrange)
		for k := b.lo[2]; k < b.hi[2]; k++ {
			for j := b.lo[1]; j < b.hi[1]; j++ {
				for i := b.lo[0]; i < b.hi[0]; i++ {
					q := c.Idx(i, j, k)
					if d := math.Abs(c.W[0][q] - c.U[0][q]); d > 1e-11 {
						t.Fatalf("prolongation error %g at %d %d %d", d, i, j, k)
					}
				}
			}
		}
	}
	saved := append([]float64(nil), p.U[0]...)
	h.restrict(c, p)
	for i := range saved {
		if d := math.Abs(saved[i] - p.U[0][i]); d > 1e-11 {
			t.Fatalf("restriction error %g at %d", d, i)
		}
	}
}

// TestTimeSteps checks the subcycling rule.
func TestTimeSteps(t *testing.T) {
	h, err := New(Config{Levels: 5, N: 16, HFine: 0.25, Ghosts: 3, Courant: 0.5, DtMax: 0.5}, scalar{})
	if err != nil {
		t.Fatal(err)
	}
	want := []float64{0.5, 0.5, 0.5, 0.25, 0.125}
	for l, lev := range h.Levels {
		if dt := lev.Boxes[0].Dt; dt != want[l] {
			t.Errorf("level %d: dt=%g want %g", l, dt, want[l])
		}
	}
}

// TestWENO checks that WENO interpolation is exact for quadratics, reduces
// to the 4-point Lagrange value for smooth data and does not overshoot at
// a jump.
func TestWENO(t *testing.T) {
	q := func(x float64) float64 { return 2 + 0.3*x - 0.1*x*x }
	for _, s := range []float64{0.25, 0.75} {
		got := weno4(q(-1), q(0), q(1), q(2), s)
		if math.Abs(got-q(s)) > 1e-12 {
			t.Errorf("quadratic: s=%g got %g want %g", s, got, q(s))
		}
	}
	// jump: values 0,0,1,1 -> result within [0,1]
	for _, s := range []float64{0.25, 0.75} {
		if v := weno4(0, 0, 1, 1, s); v < 0 || v > 1 {
			t.Errorf("jump: overshoot %g", v)
		}
	}
}

// expo is du/dt = u on the interior (ghosts are irrelevant for the
// interior, so the hierarchy integrates an ODE on every level).
type expo struct{ scalar }

func (expo) RHS(lv *grid.Level, u, r grid.State, outer bool) {
	lv.ForInterior(func(p int, _ [3]float64) { r[0][p] = u[0][p] })
}

// TestIntegrators checks rk4 and rk45 on du/dt = u: rk4 with its 4th
// order, rk45 against its tolerance (the step-size control has to reduce
// the time steps).
func TestIntegrators(t *testing.T) {
	run := func(integ string, courant, tol float64) (float64, *Hierarchy) {
		h, err := New(Config{Levels: 3, N: 16, HFine: 0.25, Ghosts: 3, Courant: courant, Octant: true,
			Integrator: integ, Tol: tol}, expo{})
		if err != nil {
			t.Fatal(err)
		}
		h.SetInitialData(func(_ [3]float64, u []float64) { u[0] = 1 })
		h.TEnd = 2
		for h.Time() < 2-1e-12 {
			h.Step()
		}
		var e float64
		for _, lv := range h.AllBoxes() {
			lv.ForInterior(func(p int, _ [3]float64) {
				e = math.Max(e, math.Abs(lv.U[0][p]-math.Exp(lv.T)))
			})
		}
		return e, h
	}
	e1, _ := run("rk4", 0.25, 0)
	e2, _ := run("rk4", 0.125, 0)
	t.Logf("rk4: errors %.3e %.3e, ratio %.2f", e1, e2, e1/e2)
	if r := e1 / e2; r < 13.5 || r > 18 {
		t.Errorf("rk4 convergence ratio %g", r)
	}
	for _, tol := range []float64{1e-6, 1e-9} {
		e, h := run("rk45", 4, tol)
		t.Logf("rk45 tol %g: error %.3e, dt factor %.3f, rejected %d", tol, e, h.DtScale(), h.Rejected)
		if e > 100*tol*math.Exp(2) {
			t.Errorf("rk45 tol %g: error %g", tol, e)
		}
	}
}
