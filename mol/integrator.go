package mol

import (
	"fmt"
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// RHSFunc computes the right hand side r = du/dt of the evolved fields u at
// time t. u and r have one slice per evolved field.
type RHSFunc func(t float64, u, r [][]float64)

// Integrator advances a set of fields of a grid in time.
type Integrator struct {
	Method string // euler | icn | rk4 | rk45

	// RK45 step-size control: the step is repeated with dt/2 while the
	// error estimate exceeds EpsMax, and the next step is proposed with
	// 2dt if it is below EpsMin. At most MaxIter tries per step.
	EpsMin, EpsMax float64
	MaxIter        int

	// Dissipation is the strength σ of the 4th-order Kreiss-Oliger
	// dissipation added to the right hand side (0: off).
	Dissipation float64

	// TimeFilter applies a Robert-Asselin type filter of strength
	// FilterEps over two consecutive RK4 steps (rk4 only).
	TimeFilter bool
	FilterEps  float64

	g   *Grid
	u   [][]float64
	rhs RHSFunc
	tmp [][][]float64
	np  int
}

// NewIntegrator creates an integrator for the named fields.
func NewIntegrator(g *Grid, method string, fields []string, rhs RHSFunc) (*Integrator, error) {
	ntmp := map[string]int{"euler": 1, "icn": 3, "rk4": 3, "rk45": 9}[method]
	if ntmp == 0 {
		return nil, fmt.Errorf("unknown integrator %q (euler | icn | rk4 | rk45)", method)
	}
	for _, f := range fields {
		if !g.Has(f) {
			return nil, fmt.Errorf("field %q does not exist", f)
		}
	}
	it := &Integrator{
		Method: method, EpsMin: 1e-4, EpsMax: 1e-3, MaxIter: 20, FilterEps: 0.1,
		g: g, u: g.Fields(fields...), rhs: rhs, np: g.NTot(),
	}
	it.tmp = make([][][]float64, ntmp+3) // +3 for the time filter
	for i := range it.tmp {
		it.tmp[i] = make([][]float64, len(fields))
		for v := range fields {
			it.tmp[i][v] = make([]float64, it.np)
		}
	}
	return it, nil
}

// Step advances the fields by dt (rk45: by the accepted step) and returns
// the step taken and the step proposed for the next call.
func (it *Integrator) Step(dt float64) (taken, next float64) {
	taken, next = dt, dt
	switch it.Method {
	case "euler":
		it.euler(dt)
	case "icn":
		it.icn(dt)
	case "rk4":
		if it.TimeFilter {
			it.filteredRK4(dt)
		} else {
			it.rk4(it.u, dt)
		}
	case "rk45":
		taken, next = it.rk45(dt)
	}
	it.g.Time += taken
	return
}

// parallel element-wise loops (only worthwhile for larger grids)
func (it *Integrator) each(f func(lo, hi int)) {
	if it.np < 1<<15 {
		f(0, it.np)
		return
	}
	grid.ParallelFor(it.np, 8192, func(_, lo, hi int) { f(lo, hi) })
}

// dst = a*x + b*y
func (it *Integrator) lin(dst [][]float64, a float64, x [][]float64, b float64, y [][]float64) {
	it.each(func(lo, hi int) {
		for v := range dst {
			d, xv, yv := dst[v][lo:hi], x[v][lo:hi], y[v][lo:hi]
			for i := range d {
				d[i] = a*xv[i] + b*yv[i]
			}
		}
	})
}

// dst += c*x
func (it *Integrator) axpy(dst [][]float64, c float64, x [][]float64) {
	it.each(func(lo, hi int) {
		for v := range dst {
			d, xv := dst[v][lo:hi], x[v][lo:hi]
			for i := range d {
				d[i] += c * xv[i]
			}
		}
	})
}

func (it *Integrator) copy(dst, src [][]float64) {
	it.each(func(lo, hi int) {
		for v := range dst {
			copy(dst[v][lo:hi], src[v][lo:hi])
		}
	})
}

func (it *Integrator) eval(t float64, u, r [][]float64) {
	it.rhs(t, u, r)
	if it.Dissipation != 0 {
		dissipation(it.g, it.Dissipation, u, r)
	}
}

func (it *Integrator) euler(dt float64) {
	r := it.tmp[0]
	it.eval(it.g.Time, it.u, r)
	it.axpy(it.u, dt, r)
}

// iterated Crank-Nicolson with two iterations
func (it *Integrator) icn(dt float64) {
	p, r, v := it.tmp[0], it.tmp[1], it.tmp[2]
	t := it.g.Time
	it.copy(p, it.u)
	for i := 0; i < 3; i++ {
		it.lin(v, 0.5, it.u, 0.5, p)
		it.eval(t+0.5*dt, v, r)
		it.lin(it.u, 1, p, dt, r)
	}
}

// classical RK4 on u (u is overwritten)
func (it *Integrator) rk4(u [][]float64, dt float64) {
	p, r, v := it.tmp[0], it.tmp[1], it.tmp[2]
	t := it.g.Time
	it.copy(p, u)
	it.eval(t, u, r)
	it.axpy(u, dt/6, r)
	it.lin(v, 1, p, dt/2, r)
	it.eval(t+dt/2, v, r)
	it.axpy(u, dt/3, r)
	it.lin(v, 1, p, dt/2, r)
	it.eval(t+dt/2, v, r)
	it.axpy(u, dt/3, r)
	it.lin(v, 1, p, dt, r)
	it.eval(t+dt, v, r)
	it.axpy(u, dt/6, r)
}

// two RK4 steps, the result is the filtered middle state
// u1 + eps (u0 - 2 u1 + u2) at t+dt
func (it *Integrator) filteredRK4(dt float64) {
	n := len(it.tmp)
	u0, u1 := it.tmp[n-3], it.tmp[n-2]
	it.copy(u0, it.u)
	it.rk4(it.u, dt)
	it.copy(u1, it.u)
	it.g.Time += dt
	it.rk4(it.u, dt)
	it.g.Time -= dt
	e := it.FilterEps
	it.each(func(lo, hi int) {
		for v := range it.u {
			a, b, c := u0[v], u1[v], it.u[v]
			for i := lo; i < hi; i++ {
				c[i] = b[i] + e*(a[i]-2*b[i]+c[i])
			}
		}
	})
}

// Runge-Kutta-Fehlberg 4(5) with step doubling/halving
func (it *Integrator) rk45(dt float64) (taken, next float64) {
	k := it.tmp[1:7]
	v, rk5 := it.tmp[0], it.tmp[7]
	t := it.g.Time
	a := [6][5]float64{
		{},
		{1. / 4},
		{3. / 32, 9. / 32},
		{1932. / 2197, -7200. / 2197, 7296. / 2197},
		{439. / 216, -8, 3680. / 513, -845. / 4104},
		{-8. / 27, 2, -3544. / 2565, 1859. / 4104, -11. / 40},
	}
	c := [6]float64{0, 1. / 4, 3. / 8, 12. / 13, 1, 1. / 2}
	b4 := [6]float64{25. / 216, 0, 1408. / 2565, 2197. / 4104, -1. / 5, 0}
	b5 := [6]float64{16. / 135, 0, 6656. / 12825, 28561. / 56430, -9. / 50, 2. / 55}

	for iter := 0; ; iter++ {
		for s := 0; s < 6; s++ {
			it.copy(v, it.u)
			for m := 0; m < s; m++ {
				if a[s][m] != 0 {
					it.axpy(v, a[s][m]*dt, k[m])
				}
			}
			it.eval(t+c[s]*dt, v, k[s])
		}
		// error estimate = max |u5 - u4| = dt * max |Σ (b5-b4) k|
		it.copy(rk5, it.u)
		var errEst float64
		for s := 0; s < 6; s++ {
			it.axpy(rk5, b5[s]*dt, k[s])
		}
		for vi := range it.u {
			for i := 0; i < it.np; i++ {
				var e float64
				for s := 0; s < 6; s++ {
					e += (b5[s] - b4[s]) * k[s][vi][i]
				}
				errEst = math.Max(errEst, math.Abs(e*dt))
			}
		}
		if errEst > it.EpsMax && iter+1 < it.MaxIter {
			dt *= 0.5
			continue
		}
		it.copy(it.u, rk5)
		next = dt
		if errEst < it.EpsMin {
			next = 2 * dt
		}
		return dt, next
	}
}
