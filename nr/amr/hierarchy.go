// Package amr implements a Berger-Oliger mesh-refinement hierarchy of
// cell-centred boxes (thesis sec. 4.4) for an arbitrary evolution system
// integrated with RK4 (method of lines). Every level consists of one or
// more boxes; the boxes of the finer levels can follow moving objects.
package amr

import (
	"fmt"
	"math"
	"strings"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// System is an evolution system that can be integrated on the hierarchy.
type System interface {
	// NVar is the number of evolved fields, NAux of derived fields.
	NVar() int
	NAux() int
	// VarName returns the output name of evolved field v.
	VarName(v int) string
	// AuxName returns the output name of derived field a.
	AuxName(a int) string
	// Parity is the sign of field v under the reflection x_d -> -x_d.
	Parity(v, d int) float64
	// RHS evaluates the right hand side of u into r on the interior of lv
	// and, if outer is true, on the outer-boundary ghost cells.
	RHS(lv *grid.Level, u, r grid.State, outer bool)
	// PostStep is applied to every new (stage) state, e.g. to enforce
	// algebraic constraints.
	PostStep(lv *grid.Level, u grid.State)
	// Analyse computes the derived fields lv.Aux from lv.U (ghosts are set).
	Analyse(lv *grid.Level)
	// Interp selects the inter-level interpolation of field v.
	Interp(v int) InterpKind
}

// Config describes a hierarchy of boxes nested around the origin.
type Config struct {
	Levels int     // number of levels (0..Levels-1)
	N      int     // interior cells per direction of every box
	HFine  float64 // grid spacing of the finest level
	Ghosts int     // ghost width
	Octant bool    // evolve x,y,z > 0 only, reflection symmetry at the planes
	// Quadrant: evolve y,z > 0 only (reflection symmetry at y=0 and z=0,
	// e.g. a head-on collision of unequal objects along x).
	Quadrant bool
	// Bitant: evolve z > 0 only (reflection symmetry at z=0, e.g. an orbit
	// in the xy plane).
	// With quadrant or bitant symmetry the boxes have 2N cells in the
	// directions without symmetry, so that they cover [-N h, N h] there
	// and [0, N h] in the symmetric ones.
	Bitant bool

	Courant  float64 // dt/h on the finest level
	DtMax    float64 // coarse levels stop subcycling where dt would exceed this (0: no limit)
	Center   [3]float64
	Tracking bool // integrate dx/dt = -β for the objects (punctures, needs "betax")

	// Moving is the number of finest levels whose boxes follow the objects
	// (moving boxes, see moving.go); 0: all boxes fixed. Objects are the
	// initial positions of the tracked points (punctures or stars).
	Moving  int
	Objects [][3]float64

	// Automatic refinement (adapt.go): every AdaptEvery coarse steps the
	// truncation error of the deepest level around each object is
	// estimated from the fields AdaptVars; a level is added when it
	// exceeds AdaptTol and removed when it is not needed. 0: off.
	AdaptTol   float64
	AdaptEvery int
	AdaptVars  []int

	// Integrator: "rk4" (default) or "rk45" (Dormand-Prince 5(4) with
	// step-size control: the time steps of all levels are scaled by a
	// factor <= 1 such that the embedded error estimate stays below Tol;
	// the Courant factor remains the upper limit).
	Integrator string
	Tol        float64
}

// Level is one refinement level: one or more boxes of the same grid
// spacing and time step (time stamps and steps are stored in every box
// and are the same for all boxes of a level).
type Level struct {
	L     int
	H     float64
	Boxes []*grid.Level
}

// Hierarchy is the mesh-refinement hierarchy with its data.
type Hierarchy struct {
	Cfg    Config
	Sys    System
	Levels []*Level

	// Objects are the tracked points (punctures or stars), moved with
	// dx/dt = -β or located by Tracker after every step of the finest
	// level.
	Objects [][3]float64
	betax   int
	// Tracker locates an object near x in the box lv of the finest level
	// containing it (e.g. LocateExtremum); nil: shift tracking if
	// Cfg.Tracking.
	Tracker func(lv *grid.Level, x [3]float64) ([3]float64, bool)
	// Moves counts the box movements, Rebuilds the regrids with new boxes
	// (merging, resizing).
	Moves, Rebuilds int
	moveBuf         map[*grid.Level]grid.State
	baseN           [3]int // cells of a box around one object
	levelDt         []float64
	levelSub        []int
	levelT          []float64 // current time of every level (also without boxes)
	levelSteps      []int     // steps taken by every level
	// ObjectLevels[i] is the finest level refined around object i (default
	// all levels; see SetObjectLevel).
	ObjectLevels []int
	// LastDiff[i] is the last difference d_l (adapt.go) at object i.
	LastDiff    []float64
	coarseSteps int
	checks      int
	ellWork     map[*grid.Level][][]float64 // elliptic solver work space
	ellMask     map[*grid.Level][]bool
	ellIdx      map[*grid.Level][]int
	addedAt     map[int]int // check at which an object got its deepest level
	// Log receives a line for every change of the box structure (boxes
	// added, removed, merged, resized); nil: no messages.
	Log func(msg string)

	bufs [][3][]float64

	// rk45 state
	dtBase   []float64                    // Courant-limited time steps
	dtScale  float64                      // current factor (<= 1)
	stepErr  float64                      // max error estimate of the current coarse step
	stages   map[*grid.Level][]grid.State // per box stage right hand sides
	snap     *hierSnap
	Rejected int // number of rejected coarse steps
	// TEnd limits the last step (rk45 only; 0: no limit).
	TEnd float64
}

// New builds the hierarchy; the initial data have to be set by the caller
// (see SetInitialData).
func New(cfg Config, sys System) (*Hierarchy, error) {
	if cfg.Levels < 1 {
		return nil, fmt.Errorf("need at least one level")
	}
	if cfg.Ghosts < 3 {
		return nil, fmt.Errorf("ghost width must be >= 3")
	}
	nsym := 0
	for _, b := range []bool{cfg.Octant, cfg.Quadrant, cfg.Bitant} {
		if b {
			nsym++
		}
	}
	if nsym > 1 {
		return nil, fmt.Errorf("only one of octant, quadrant and bitant symmetry")
	}
	symd := cfg.SymDims()
	if nsym > 0 && cfg.N%2 != 0 || nsym == 0 && cfg.N%4 != 0 {
		return nil, fmt.Errorf("n must be a multiple of 2 (with symmetry) or 4 (full grid)")
	}
	if cfg.N < 4*cfg.Ghosts+4 {
		return nil, fmt.Errorf("n=%d too small for proper nesting", cfg.N)
	}
	objs := cfg.Objects
	if len(objs) == 0 {
		objs = [][3]float64{cfg.Center}
	}
	for d := 0; d < 3; d++ {
		if symd[d] && cfg.Center[d] != 0 {
			return nil, fmt.Errorf("symmetry plane x_%d = 0: the centre must be on it", d)
		}
		for _, o := range objs {
			if symd[d] && o[d] < 0 {
				return nil, fmt.Errorf("symmetry plane x_%d = 0: objects must have x_%d >= 0", d, d)
			}
		}
	}
	h := &Hierarchy{Cfg: cfg, Sys: sys, betax: -1, moveBuf: map[*grid.Level]grid.State{}}
	h.Objects = append([][3]float64(nil), objs...)
	for v := 0; v < sys.NVar(); v++ {
		if sys.VarName(v) == "betax" {
			h.betax = v
		}
	}
	if cfg.Tracking && h.betax < 0 {
		return nil, fmt.Errorf("tracking needs a field betax")
	}
	nL := cfg.Levels
	for d := 0; d < 3; d++ {
		h.baseN[d] = cfg.N
		if nsym > 0 && !symd[d] {
			h.baseN[d] = 2 * cfg.N
		}
	}
	for l := 0; l < nL; l++ {
		hl := cfg.HFine * math.Pow(2, float64(nL-1-l))
		var x0 [3]float64
		var sym [3]bool
		var off [3]int
		n := h.baseN
		for d := 0; d < 3; d++ {
			if symd[d] {
				sym[d] = true
			} else {
				// boxes centred on Center, which is a cell corner on all levels
				x0[d] = cfg.Center[d] - float64(n[d])*hl/2
				if l > 0 {
					off[d] = n[d] / 4
				}
			}
		}
		lev := &Level{L: l, H: hl}
		if l < nL-cfg.Moving || l == 0 {
			b := grid.NewLevel(l, sys.NVar(), sys.NAux(), n, cfg.Ghosts, hl, x0, sym)
			b.Off = off
			if l > 0 {
				b.Parent = h.Levels[l-1].Boxes[0]
			}
			lev.Boxes = []*grid.Level{b}
		}
		h.Levels = append(h.Levels, lev)
	}
	if err := h.checkMoving(); err != nil {
		return nil, err
	}
	switch h.Cfg.Integrator {
	case "":
		h.Cfg.Integrator = "rk4"
	case "rk4", "rk45":
	default:
		return nil, fmt.Errorf("unknown integrator %q (rk4 | rk45)", cfg.Integrator)
	}
	if h.Cfg.Tol <= 0 {
		h.Cfg.Tol = 1e-6
	}
	h.bufs = make([][3][]float64, grid.Workers())
	h.setTimeSteps()
	// the moving levels: boxes around the objects (no data yet)
	for l := h.FirstMoving(); l < nL; l++ {
		h.Levels[l].Boxes = nil
		h.applySpecs(l, h.computeSpecs(l), false)
	}
	h.dtBase = make([]float64, nL)
	for l := range h.Levels {
		h.dtBase[l] = h.dt(l)
	}
	h.dtScale = 1
	return h, nil
}

// dt and sub of a level are kept in its boxes; levelDt/levelSub hold the
// values for boxes created later.
func (h *Hierarchy) dt(l int) float64 { return h.levelDt[l] }

// setTimeSteps chooses dt = Courant*h on the finest level and doubles it
// for coarser levels (Berger-Oliger subcycling) as long as dt <= DtMax;
// coarser levels then take the same step as their child (thesis sec. 4.4,
// needed for the stability of the Gamma-driver damping, Schnetter 2010).
func (h *Hierarchy) setTimeSteps() {
	nL := len(h.Levels)
	h.levelDt = make([]float64, nL)
	h.levelSub = make([]int, nL)
	if h.levelT == nil {
		h.levelT = make([]float64, nL)
		h.levelSteps = make([]int, nL)
	}
	h.levelDt[nL-1] = h.Cfg.Courant * h.Levels[nL-1].H
	for l := nL - 2; l >= 0; l-- {
		cand := 2 * h.levelDt[l+1]
		if h.Cfg.DtMax <= 0 || cand <= h.Cfg.DtMax*(1+1e-12) {
			h.levelDt[l] = cand
			h.levelSub[l+1] = 2
		} else {
			h.levelDt[l] = h.levelDt[l+1]
			h.levelSub[l+1] = 1
		}
	}
	h.levelSub[0] = 1
	for l, lev := range h.Levels {
		for _, b := range lev.Boxes {
			b.Dt, b.Sub = h.levelDt[l], h.levelSub[l]
		}
	}
}

// setDt sets the time step of level l (all boxes; rk45).
func (h *Hierarchy) setDt(l int, dt float64) {
	h.levelDt[l] = dt
	for _, b := range h.Levels[l].Boxes {
		b.Dt = dt
	}
}

// SetInitialData sets all fields on all cells (including ghosts) of every
// box from f(x, u) where u has NVar entries.
func (h *Hierarchy) SetInitialData(f func(x [3]float64, u []float64)) {
	h.SetInitialDataBoxes(func(_ *grid.Level, _ int, x [3]float64, u []float64) { f(x, u) })
}

// SetInitialDataBoxes is SetInitialData with the box and the storage index
// of the cell (e.g. to take data from a solution on the same boxes).
func (h *Hierarchy) SetInitialDataBoxes(f func(b *grid.Level, p int, x [3]float64, u []float64)) {
	nv := h.Sys.NVar()
	for _, lv := range h.AllBoxes() {
		lv := lv
		g := lv.G
		nk := lv.N[2] + 2*g
		grid.ParallelFor(nk, 1, func(_, k0, k1 int) {
			u := make([]float64, nv)
			for kk := k0; kk < k1; kk++ {
				k := kk - g
				z := lv.Coord(2, k)
				for j := -g; j < lv.N[1]+g; j++ {
					y := lv.Coord(1, j)
					for i := -g; i < lv.N[0]+g; i++ {
						p := lv.Idx(i, j, k)
						f(lv, p, [3]float64{lv.Coord(0, i), y, z}, u)
						for v := 0; v < nv; v++ {
							lv.U[v][p] = u[v]
						}
					}
				}
			}
		})
		grid.Copy(lv.U0, lv.U)
		grid.Copy(lv.Up, lv.U)
	}
}

// AllBoxes returns the boxes of all levels, coarse to fine.
func (h *Hierarchy) AllBoxes() []*grid.Level {
	var bs []*grid.Level
	for _, lev := range h.Levels {
		bs = append(bs, lev.Boxes...)
	}
	return bs
}

// Time is the current time (all levels are synchronised between Steps).
func (h *Hierarchy) Time() float64 { return h.Levels[0].Boxes[0].T }

// CoarseDt is the time advanced by one call of Step.
func (h *Hierarchy) CoarseDt() float64 { return h.Levels[0].Boxes[0].Dt }

// Finest returns the finest level.
func (h *Hierarchy) Finest() *Level { return h.Levels[len(h.Levels)-1] }

// BoxAt returns the box of level l containing x (nil if none).
func (h *Hierarchy) BoxAt(l int, x [3]float64) *grid.Level {
	for _, b := range h.Levels[l].Boxes {
		if b.Contains(x) {
			return b
		}
	}
	return nil
}

// FinestBoxAt returns the box of the finest level containing x.
func (h *Hierarchy) FinestBoxAt(x [3]float64) *grid.Level {
	for l := len(h.Levels) - 1; l >= 0; l-- {
		if b := h.BoxAt(l, x); b != nil {
			return b
		}
	}
	return h.Levels[0].Boxes[0]
}

// Step advances the whole hierarchy by one coarse time step.
func (h *Hierarchy) Step() {
	if h.Cfg.Integrator != "rk45" {
		h.advance(0)
	} else {
		h.stepRK45()
	}
	h.coarseSteps++
	if h.Cfg.AdaptTol > 0 && h.coarseSteps%max(h.Cfg.AdaptEvery, 1) == 0 {
		h.adapt()
	}
}

// Analyse fills the ghosts of the current states and computes the derived
// fields on all boxes.
func (h *Hierarchy) Analyse() {
	for _, b := range h.AllBoxes() {
		h.fillGhosts(b, b.U, b.T)
		h.Sys.Analyse(b)
	}
}

// Describe returns a summary of the grid.
func (h *Hierarchy) Describe() string {
	var b strings.Builder
	sym := "full grid"
	switch {
	case h.Cfg.Octant:
		sym = "octant symmetry"
	case h.Cfg.Quadrant:
		sym = "quadrant symmetry (y,z > 0)"
	case h.Cfg.Bitant:
		sym = "bitant symmetry (z > 0)"
	}
	integ := h.Cfg.Integrator
	if integ == "rk45" {
		integ = fmt.Sprintf("rk45 (Dormand-Prince, tol %g)", h.Cfg.Tol)
	}
	n := h.baseN
	fmt.Fprintf(&b, "%d levels, %dx%dx%d cells per box (+%d ghosts), %s, Courant %g, %s, %d workers\n",
		len(h.Levels), n[0], n[1], n[2], h.Cfg.Ghosts, sym, h.Cfg.Courant, integ, grid.Workers())
	if h.Cfg.Moving > 0 {
		fmt.Fprintf(&b, "moving boxes: levels %d-%d follow the objects %v\n", h.FirstMoving(), len(h.Levels)-1, h.Objects)
	}
	fmt.Fprintf(&b, "  lev          h         dt  sub  boxes (x-extent)\n")
	for _, lev := range h.Levels {
		mv := ""
		if lev.L >= h.FirstMoving() {
			mv = "  moving"
		}
		var ext []string
		for _, bx := range lev.Boxes {
			lo, hi := bx.Extent(0)
			ext = append(ext, fmt.Sprintf("[%9.4f, %9.4f]", lo, hi))
		}
		fmt.Fprintf(&b, "  %3d %10.6f %10.6f %4d  %s%s\n", lev.L, lev.H, h.levelDt[lev.L], h.levelSub[lev.L],
			strings.Join(ext, " "), mv)
	}
	return b.String()
}

// Norm returns the L2 norm and the maximum of |f| over the interior of
// the boxes of level l, excluding r < rmin around the objects.
func (h *Hierarchy) Norm(l int, f func(b *grid.Level) []float64, rmin float64) (l2, linf float64) {
	var sum float64
	var cnt int
	for _, b := range h.Levels[l].Boxes {
		fb := f(b)
		b.ForInterior(func(p int, x [3]float64) {
			for _, o := range h.Objects {
				var r2 float64
				for d := 0; d < 3; d++ {
					r2 += (x[d] - o[d]) * (x[d] - o[d])
				}
				if r2 < rmin*rmin {
					return
				}
			}
			sum += fb[p] * fb[p]
			cnt++
			linf = math.Max(linf, math.Abs(fb[p]))
		})
	}
	if cnt > 0 {
		l2 = math.Sqrt(sum / float64(cnt))
	}
	return
}

// Min returns the minimum of f over the interior of the boxes of level l.
func (h *Hierarchy) Min(l int, f func(b *grid.Level) []float64) float64 {
	m := math.Inf(1)
	for _, b := range h.Levels[l].Boxes {
		fb := f(b)
		b.ForInterior(func(p int, _ [3]float64) { m = math.Min(m, fb[p]) })
	}
	return m
}

// Max returns the maximum of f over the interior of the boxes of level l.
func (h *Hierarchy) Max(l int, f func(b *grid.Level) []float64) float64 {
	m := math.Inf(-1)
	for _, b := range h.Levels[l].Boxes {
		fb := f(b)
		b.ForInterior(func(p int, _ [3]float64) { m = math.Max(m, fb[p]) })
	}
	return m
}

// HasNaN reports whether any evolved field contains NaN or Inf.
func (h *Hierarchy) HasNaN() bool {
	for _, b := range h.AllBoxes() {
		for _, f := range b.U {
			for _, x := range f {
				if math.IsNaN(x) || math.IsInf(x, 0) {
					return true
				}
			}
		}
	}
	return false
}

// Children returns the boxes of level l+1 inside box b.
func (h *Hierarchy) Children(b *grid.Level) []*grid.Level {
	if b.L+1 >= len(h.Levels) {
		return nil
	}
	var cs []*grid.Level
	for _, c := range h.Levels[b.L+1].Boxes {
		if c.Parent == b {
			cs = append(cs, c)
		}
	}
	return cs
}

// SymDims reports the directions with a reflection symmetry at x_d = 0.
func (c Config) SymDims() [3]bool {
	switch {
	case c.Octant:
		return [3]bool{true, true, true}
	case c.Quadrant:
		return [3]bool{false, true, true}
	case c.Bitant:
		return [3]bool{false, false, true}
	}
	return [3]bool{}
}

// SymFactor is the ratio of the full volume to the evolved one.
func (c Config) SymFactor() float64 {
	f := 1.0
	for _, s := range c.SymDims() {
		if s {
			f *= 2
		}
	}
	return f
}

// Deepest is the finest level that has boxes.
func (h *Hierarchy) Deepest() int {
	for l := len(h.Levels) - 1; l > 0; l-- {
		if len(h.Levels[l].Boxes) > 0 {
			return l
		}
	}
	return 0
}
