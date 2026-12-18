package mol

import (
	"math"
	"testing"
)

// order of convergence of the integrators for du/dt = -u
func TestIntegratorOrder(t *testing.T) {
	want := map[string]float64{"euler": 1, "icn": 2, "rk4": 4}
	for m, p := range want {
		var errs []float64
		for _, n := range []int{20, 40} {
			g := MustGrid(nil, nil, nil)
			g.Add("u")
			g.Field("u")[0] = 1
			it, err := NewIntegrator(g, m, []string{"u"}, func(_ float64, u, r [][]float64) { r[0][0] = -u[0][0] })
			if err != nil {
				t.Fatal(err)
			}
			for i := 0; i < n; i++ {
				it.Step(1.0 / float64(n))
			}
			errs = append(errs, math.Abs(g.Field("u")[0]-math.Exp(-1)))
		}
		if q := math.Log2(errs[0] / errs[1]); math.Abs(q-p) > 0.2 {
			t.Errorf("%s: order %.2f, want %g", m, q, p)
		}
	}
}

func TestRK45(t *testing.T) {
	g := MustGrid(nil, nil, nil)
	g.Add("u")
	g.Field("u")[0] = 1
	it, _ := NewIntegrator(g, "rk45", []string{"u"}, func(tt float64, u, r [][]float64) { r[0][0] = math.Cos(tt) })
	it.EpsMin, it.EpsMax = 1e-10, 1e-8
	dt := 0.5
	for g.Time < 3 {
		_, dt = it.Step(math.Min(dt, 3-g.Time))
	}
	if e := math.Abs(g.Field("u")[0] - (1 + math.Sin(3))); e > 1e-6 {
		t.Errorf("rk45 error %g", e)
	}
}

func TestGrid3D(t *testing.T) {
	g := MustGrid([]int{4, 5, 6}, []float64{0, 0, 0}, []float64{1, 1, 1})
	g.Add("f")
	if len(g.Field("f")) != 120 {
		t.Fatalf("3D field has %d points", len(g.Field("f")))
	}
	if z := g.Field("z")[g.Idx(3, 4, 5)]; z != 5 {
		t.Errorf("z = %g", z)
	}
}
