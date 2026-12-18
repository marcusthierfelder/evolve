package amr

import (
	"fmt"
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Automatic refinement around the objects (Cfg.AdaptTol > 0).
//
// Every Cfg.AdaptEvery coarse steps the deepest box l around every object
// is compared with the interpolation of its parent (6th-order Lagrange,
// the same operator as for the refinement boundaries) on the cells within
// a quarter box width of the object:
//
//	d_l = max |u_l - P u_{l-1}|   over the fields Cfg.AdaptVars.
//
// d_l is the error with which grid spacing h_{l-1} represents the
// solution; the error of level l itself is estimated as e_l = d_l/64
// (6th order). An object gets one more level when e_l > AdaptTol (up to
// the number of levels of the configuration); its deepest level is removed
// when d_l < AdaptTol/4, i.e. when level l-1 alone would represent the
// solution to the tolerance with a margin of 4 (hysteresis: after removing
// level l the estimate of l-1 is about d_l < AdaptTol/4 and does not ask
// for level l again). Only moving levels are added or removed, at most one
// per object and check. A newly added level starts with the interpolated
// parent data (d = 0) and needs some time to develop its own fine
// structure: it is not removed within adaptHold checks after it was
// added. Every decision is reported through Log.

// adaptOrder is the factor between the representation errors of two
// levels (2^6 for 6th-order interpolation).
const adaptOrder = 64

// adaptHold is the number of checks a new level is kept at least.
const adaptHold = 8

// adapt updates ObjectLevels from the error estimates.
func (h *Hierarchy) adapt() {
	if h.Cfg.AdaptTol <= 0 || len(h.Cfg.AdaptVars) == 0 {
		return
	}
	nL := len(h.Levels)
	lmin := max(h.FirstMoving()-1, 1)
	h.checks++
	if h.addedAt == nil {
		h.addedAt = map[int]int{}
	}
	for i, x := range h.Objects {
		cur := min(h.objectLevel(i), nL-1)
		var b *grid.Level
		for ; cur >= 1; cur-- { // the deepest box around the object
			if b = h.BoxAt(cur, x); b != nil {
				break
			}
		}
		if b == nil || b.Parent == nil {
			continue
		}
		d := h.levelDiff(b, x)
		for len(h.LastDiff) <= i {
			h.LastDiff = append(h.LastDiff, 0)
		}
		h.LastDiff[i] = d
		e := d / adaptOrder
		switch {
		case e > h.Cfg.AdaptTol && cur < nL-1:
			h.SetObjectLevel(i, cur+1)
			h.addedAt[i] = h.checks
			h.logf("t=%.4f object %d at (%.3f,%.3f,%.3f): level %d not sufficient (error ~%.2e > tol %.2e) -> adding level %d",
				h.Time(), i, x[0], x[1], x[2], cur, e, h.Cfg.AdaptTol, cur+1)
		case d < h.Cfg.AdaptTol/4 && cur > lmin && h.held(i):
			h.SetObjectLevel(i, cur-1)
			h.logf("t=%.4f object %d at (%.3f,%.3f,%.3f): level %d not needed (level %d alone: error ~%.2e < tol/4) -> removing level %d",
				h.Time(), i, x[0], x[1], x[2], cur, cur-1, d, cur)
		default:
			h.SetObjectLevel(i, cur)
		}
	}
}

func (h *Hierarchy) logf(format string, a ...any) {
	if h.Log != nil {
		h.Log(fmt.Sprintf(format, a...))
	}
}

// levelDiff returns max |u - P u_parent| of the adapt fields over the
// cells of b within a quarter box width of x.
func (h *Hierarchy) levelDiff(b *grid.Level, x [3]float64) float64 {
	r := math.Inf(1)
	for d := 0; d < 3; d++ {
		r = math.Min(r, float64(h.baseN[d])*b.H/4)
	}
	var reg box
	for d := 0; d < 3; d++ {
		reg.lo[d] = max(0, int(math.Floor((x[d]-r-b.X0[d])/b.H)))
		reg.hi[d] = min(b.N[d], int(math.Ceil((x[d]+r-b.X0[d])/b.H)))
	}
	if reg.empty() {
		return 0
	}
	p := b.Parent
	srcs, ts := p.TimeLevels()
	tmp := make(grid.State, len(b.U))
	var dmax float64
	for _, v := range h.Cfg.AdaptVars {
		if tmp[v] == nil {
			tmp[v] = make([]float64, b.NPts())
		}
		tw := grid.LagrangeWeights(ts, b.T)
		h.prolongVar(p, b, srcs, tw, tmp, reg, v, 0, h.Sys.Interp(v))
		for k := reg.lo[2]; k < reg.hi[2]; k++ {
			for j := reg.lo[1]; j < reg.hi[1]; j++ {
				for i := reg.lo[0]; i < reg.hi[0]; i++ {
					y := [3]float64{b.Coord(0, i), b.Coord(1, j), b.Coord(2, k)}
					var r2 float64
					for d := 0; d < 3; d++ {
						r2 += (y[d] - x[d]) * (y[d] - x[d])
					}
					if r2 > r*r {
						continue
					}
					q := b.Idx(i, j, k)
					dmax = math.Max(dmax, math.Abs(b.U[v][q]-tmp[v][q]))
				}
			}
		}
	}
	return dmax
}

// held reports whether the deepest level of object i may be removed (not
// added within the last adaptHold checks).
func (h *Hierarchy) held(i int) bool {
	at, ok := h.addedAt[i]
	return !ok || h.checks-at >= adaptHold
}
