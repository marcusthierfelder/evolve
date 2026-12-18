package amr

import (
	"math"
	"testing"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// TestElliptic solves Δu = -3a²/(r²+a²)^{5/2} (solution u = 1/sqrt(r²+a²),
// u ~ 1/r) and a nonlinear variant Δu = u⁵ - u_e⁵ - 3a²/(...) on nested
// boxes in bitant symmetry, with two moving boxes off the centre, and
// checks the error against the exact solution; then all spacings are
// halved (twice the cells per box, same domain) and the error has to drop
// by about 16 (4th order; the Robin condition u ~ 1/r has an error of
// order 1/r³, which is small at the outer boundary r = 51.2).
func TestElliptic(t *testing.T) {
	const a = 1.0
	exact := func(x [3]float64) float64 {
		return 1 / math.Sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]+a*a)
	}
	run := func(levels int, hfine float64, nonlin bool) float64 {
		h, err := New(Config{Levels: levels, N: 2 * int(math.Round(8*0.2/hfine)), HFine: hfine, Ghosts: 3, Courant: 0.5, Bitant: true,
			Moving: 2, Objects: [][3]float64{{1.2, 0.3, 0}, {-1.2, -0.3, 0}}}, scalar{})
		if err != nil {
			t.Fatal(err)
		}
		h.SetInitialData(func(_ [3]float64, u []float64) { u[0] = 0 })
		coord := func(b *grid.Level, p int) [3]float64 {
			n := b.NT
			i, j, k := p%n[0]-b.G, (p/n[0])%n[1]-b.G, p/(n[0]*n[1])-b.G
			return [3]float64{b.Coord(0, i), b.Coord(1, j), b.Coord(2, k)}
		}
		src := func(b *grid.Level, p int, u float64) (float64, float64) {
			x := coord(b, p)
			r2 := x[0]*x[0] + x[1]*x[1] + x[2]*x[2]
			s := -3 * a * a / math.Pow(r2+a*a, 2.5)
			if nonlin {
				ue := exact(x)
				return s + math.Pow(u, 5) - math.Pow(ue, 5), 5 * math.Pow(u, 4)
			}
			return s, 0
		}
		if err := h.SolveElliptic(0, src, EllipticOpts{Tol: 1e-9}); err != nil {
			t.Fatal(err)
		}
		var e float64
		for _, b := range h.Finest().Boxes {
			b.ForInterior(func(p int, x [3]float64) { e = math.Max(e, math.Abs(b.U[0][p]-exact(x))) })
		}
		var e0 float64
		h.Levels[0].Boxes[0].ForInterior(func(p int, x [3]float64) {
			e0 = math.Max(e0, math.Abs(h.Levels[0].Boxes[0].U[0][p]-exact(x)))
		})
		t.Logf("hfine %g nonlinear %v: max error finest %.3e, level 0 %.3e", hfine, nonlin, e, e0)
		return e
	}
	for _, nl := range []bool{false, true} {
		e1, e2 := run(5, 0.2, nl), run(5, 0.1, nl)
		t.Logf("convergence factor %.2f (4th order: 16)", e1/e2)
		if e2 > 1e-4 || e1/e2 < 6 {
			t.Errorf("nonlinear %v: errors %.3e, %.3e", nl, e1, e2)
		}
	}
}
