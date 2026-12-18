package amr

import (
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Dormand-Prince 5(4) tableau. The 5th-order solution is propagated, the
// embedded 4th-order one gives the error estimate.
var (
	dpC = [7]float64{0, 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9, 1, 1}
	dpA = [7][6]float64{
		{},
		{1.0 / 5},
		{3.0 / 40, 9.0 / 40},
		{44.0 / 45, -56.0 / 15, 32.0 / 9},
		{19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729},
		{9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656},
		{35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84},
	}
	dpB  = [7]float64{35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84, 0}
	dpBh = [7]float64{5179.0 / 57600, 0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100, 1.0 / 40}
)

// stepRK45 takes one coarse step with error control: the step is repeated
// with a smaller time-step factor until the largest error estimate of all
// level steps is below the tolerance.
func (h *Hierarchy) stepRK45() {
	for {
		f := h.dtScale
		clipped := false
		if h.TEnd > 0 {
			if rest := (h.TEnd - h.Time()) / h.dtBase[0]; rest > 0 && rest < f {
				f, clipped = rest, true
			}
		}
		for l := range h.Levels {
			h.setDt(l, f*h.dtBase[l])
		}
		h.saveSnapshot()
		h.stepErr = 0
		h.advance(0)
		e := h.stepErr
		// standard controller (Hairer, Nørsett, Wanner II.4)
		fac := 0.9 * math.Pow(math.Max(e, 1e-10), -0.2)
		if e <= 1 && !math.IsNaN(e) {
			next := math.Min(1, f*math.Min(2, math.Max(0.2, fac)))
			if !clipped || next > h.dtScale {
				h.dtScale = next
			}
			return
		}
		h.restoreSnapshot()
		h.Rejected++
		if math.IsNaN(e) {
			fac = 0.2
		}
		h.dtScale = f * math.Max(0.2, math.Min(0.9, fac))
		if h.dtScale < 1e-8 {
			panic("rk45: time step underflow")
		}
	}
}

// DtScale is the current time-step factor of rk45 (1 for rk4).
func (h *Hierarchy) DtScale() float64 { return h.dtScale }

// hierSnap is the state of the hierarchy at the start of a coarse step
// (the boxes may change during the step).
type hierSnap struct {
	boxes   [][]*grid.Level
	data    map[*grid.Level]*boxSnap
	objects [][3]float64
	levelT  []float64
	steps   []int
}

type boxSnap struct {
	u, u0, up grid.State
	t, t0, tp float64
	nsteps    int
	x0        [3]float64
	off       [3]int
	sym       [3]bool
	parent    *grid.Level
}

func (h *Hierarchy) saveSnapshot() {
	if h.snap == nil {
		h.snap = &hierSnap{data: map[*grid.Level]*boxSnap{}}
	}
	sn := h.snap
	sn.boxes = sn.boxes[:0]
	live := map[*grid.Level]bool{}
	for _, lev := range h.Levels {
		sn.boxes = append(sn.boxes, append([]*grid.Level(nil), lev.Boxes...))
		for _, b := range lev.Boxes {
			live[b] = true
			bs := sn.data[b]
			if bs == nil {
				nv, np := len(b.U), b.NPts()
				bs = &boxSnap{u: grid.NewState(nv, np), u0: grid.NewState(nv, np), up: grid.NewState(nv, np)}
				sn.data[b] = bs
			}
			grid.Copy(bs.u, b.U)
			grid.Copy(bs.u0, b.U0)
			grid.Copy(bs.up, b.Up)
			bs.t, bs.t0, bs.tp, bs.nsteps = b.T, b.T0, b.Tp, b.NSteps
			bs.x0, bs.off, bs.sym, bs.parent = b.X0, b.Off, b.Sym, b.Parent
		}
	}
	for b := range sn.data {
		if !live[b] {
			delete(sn.data, b)
		}
	}
	sn.objects = append(sn.objects[:0], h.Objects...)
	sn.levelT = append(sn.levelT[:0], h.levelT...)
	sn.steps = append(sn.steps[:0], h.levelSteps...)
}

func (h *Hierarchy) restoreSnapshot() {
	sn := h.snap
	for l, lev := range h.Levels {
		lev.Boxes = append(lev.Boxes[:0:0], sn.boxes[l]...)
		for _, b := range lev.Boxes {
			bs := sn.data[b]
			grid.Copy(b.U, bs.u)
			grid.Copy(b.U0, bs.u0)
			grid.Copy(b.Up, bs.up)
			b.T, b.T0, b.Tp, b.NSteps = bs.t, bs.t0, bs.tp, bs.nsteps
			b.X0, b.Off, b.Sym, b.Parent = bs.x0, bs.off, bs.sym, bs.parent
		}
	}
	h.Objects = append(h.Objects[:0], sn.objects...)
	copy(h.levelT, sn.levelT)
	copy(h.levelSteps, sn.steps)
}

// stepBoxRK45 advances box lv by one Dormand-Prince step and updates the
// error estimate of the coarse step.
func (s *Hierarchy) stepBoxRK45(lv *grid.Level) {
	if s.stages == nil {
		s.stages = map[*grid.Level][]grid.State{}
	}
	if s.stages[lv] == nil {
		for i := 0; i < 7; i++ {
			s.stages[lv] = append(s.stages[lv], grid.NewState(len(lv.U), lv.NPts()))
		}
	}
	K := s.stages[lv]
	lv.Up, lv.U0 = lv.U0, lv.Up
	lv.Tp, lv.T0 = lv.T0, lv.T
	grid.Copy(lv.U0, lv.U)
	t0, dt := lv.T, lv.Dt
	np := lv.NPts()
	nv := len(lv.U)

	for i := 0; i < 7; i++ {
		y := lv.U0
		if i > 0 {
			a := dpA[i]
			grid.ParallelFor(np, 8192, func(_, lo, hi int) {
				for v := 0; v < nv; v++ {
					w, u0 := lv.W[v][lo:hi], lv.U0[v][lo:hi]
					copy(w, u0)
					for j := 0; j < i; j++ {
						if a[j] == 0 {
							continue
						}
						c, k := dt*a[j], K[j][v][lo:hi]
						for q := range w {
							w[q] += c * k[q]
						}
					}
				}
			})
			s.Sys.PostStep(lv, lv.W)
			y = lv.W
		}
		s.fillGhosts(lv, y, t0+dpC[i]*dt)
		s.rhs(lv, y, K[i])
	}

	// U = U0 + dt Σ b K on all cells (the outer boundary is evolved)
	grid.ParallelFor(np, 8192, func(_, lo, hi int) {
		for v := 0; v < nv; v++ {
			u, u0 := lv.U[v][lo:hi], lv.U0[v][lo:hi]
			copy(u, u0)
			for j := 0; j < 7; j++ {
				if dpB[j] == 0 {
					continue
				}
				c, k := dt*dpB[j], K[j][v][lo:hi]
				for q := range u {
					u[q] += c * k[q]
				}
			}
		}
	})
	// error E = dt Σ (b - b̂) K, scaled by tol (1 + max(|U0|,|U|)) and
	// RMS-averaged over the interior
	tol := s.Cfg.Tol
	n := lv.N
	nw := grid.Workers()
	sums := make([]float64, nw*8)
	grid.ParallelFor(n[1]*n[2], 1, func(w, lo, hi int) {
		var sum float64
		for line := lo; line < hi; line++ {
			p0 := lv.Idx(0, line%n[1], line/n[1])
			for v := 0; v < nv; v++ {
				u, u0 := lv.U[v][p0:p0+n[0]], lv.U0[v][p0:p0+n[0]]
				for q := range u {
					var e float64
					for j := 0; j < 7; j++ {
						e += (dpB[j] - dpBh[j]) * K[j][v][p0+q]
					}
					sc := tol * (1 + math.Max(math.Abs(u[q]), math.Abs(u0[q])))
					r := dt * e / sc
					sum += r * r
				}
			}
		}
		sums[w*8] += sum
	})
	var sum float64
	for w := 0; w < nw; w++ {
		sum += sums[w*8]
	}
	err := math.Sqrt(sum / float64(nv*n[0]*n[1]*n[2]))
	if err > s.stepErr || math.IsNaN(err) {
		s.stepErr = err
	}

	s.Sys.PostStep(lv, lv.U)
	lv.T = t0 + dt
	lv.NSteps++
	s.symFill(lv, lv.U)
}
