package amr

import (
	"fmt"
	"math"
	"sort"
	"strings"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Moving boxes (thesis sec. 4.4). The boxes of the Cfg.Moving finest
// levels are derived from the tracked objects h.Objects:
//
//   - every object i with ObjectLevels[i] >= l asks for a box of level l
//     centred on it (h.baseN cells), aligned with the cells of the parent
//     box containing it and clamped such that all prolongation stencils of
//     its ghosts lie in the parent interior (or the parent's symmetry
//     ghosts); at a symmetry plane of the parent the box sticks to the
//     plane once it would come too close (an object and its mirror image
//     then share one box),
//   - boxes of one parent that come closer than a few cells are merged
//     into one box: the bounding box of their boxes (a rectangle, not a
//     cube: for an orbit in the xy-plane it is only as high as one box)
//     plus a margin, so that a rotating pair does not need a new box at
//     every step; a merged box is kept as long as it still contains the
//     boxes of its objects and is not much too large,
//   - a level is regridded after each of its steps, when it and all finer
//     levels are synchronised: a box of the same size is shifted (data
//     copied, the newly covered cells prolonged from the parent, time
//     interpolated to the time of each stored state); new boxes (added,
//     merged, resized) are filled from the parent and the old boxes,
//   - the finer levels are placed again relative to the new boxes.
//
// A level without objects that need it has no boxes: changing
// ObjectLevels (SetObjectLevel) adds or removes refinement during the
// evolution. Every change of the box structure is reported through h.Log.

// Regridder is implemented by systems that keep per-box data between
// steps (e.g. initial guesses).
type Regridder interface {
	// Regrid is called after the box lv moved by shift cells: the new cell
	// i is the old cell i+shift.
	Regrid(lv *grid.Level, shift [3]int)
	// DropBox is called for a box that was removed.
	DropBox(lv *grid.Level)
}

// spec describes a box of a level: parent cells [lo,hi) of the parent box.
type spec struct {
	parent *grid.Level
	lo, hi [3]int
	sym    [3]bool
	objs   []int
}

func (s *spec) n() [3]int {
	return [3]int{2 * (s.hi[0] - s.lo[0]), 2 * (s.hi[1] - s.lo[1]), 2 * (s.hi[2] - s.lo[2])}
}

func (s *spec) volume() float64 {
	n := s.n()
	return float64(n[0]) * float64(n[1]) * float64(n[2])
}

// limits returns the allowed range of parent cells [lo, hi) of a child
// box with ghost width g in direction d: all prolongation stencils of the
// child's ghosts (6 parent cells) must lie in the parent interior, or in
// the parent's lower symmetry ghosts.
func limits(p *grid.Level, g, d int) (lo, hi int) {
	minP := 0
	if p.Sym[d] {
		minP = -p.G
	}
	// lowest ghost -g: parent cell lo + floor(-g/2), stencil from -3
	lo = minP + 3 + (g+1)/2
	// highest ghost: parent cell hi + floor((g-1)/2), stencil to +3
	hi = p.N[d] - 4 - (g-1)/2
	return
}

// clamp moves (keepSize) or cuts the box into the allowed range of its
// parent; at a symmetry plane the box sticks to the plane when it comes
// close.
func clamp(sp *spec, g int, keepSize bool) {
	p := sp.parent
	for d := 0; d < 3; d++ {
		lo, hi := limits(p, g, d)
		size := sp.hi[d] - sp.lo[d]
		sp.sym[d] = false
		switch {
		case p.Sym[d] && (sp.lo[d] <= 0 || sp.lo[d] < lo && sp.lo[d] < lo-sp.lo[d]):
			sp.lo[d], sp.sym[d] = 0, true
			if keepSize {
				sp.hi[d] = size
			}
		case sp.lo[d] < lo:
			if keepSize {
				sp.hi[d] += lo - sp.lo[d]
			}
			sp.lo[d] = lo
		}
		if sp.hi[d] > hi {
			if keepSize && !sp.sym[d] {
				sp.lo[d] = max(sp.lo[d]-(sp.hi[d]-hi), lo)
			}
			sp.hi[d] = hi
		}
	}
}

// boxSpec returns the box of level l around the point x (nil if the
// parent level has no box).
func (h *Hierarchy) boxSpec(l int, x [3]float64) *spec {
	pl := h.Levels[l-1]
	if len(pl.Boxes) == 0 {
		return nil
	}
	p := h.BoxAt(l-1, x)
	if p == nil { // the nearest parent box
		best := math.Inf(1)
		for _, b := range pl.Boxes {
			var d2 float64
			for d := 0; d < 3; d++ {
				lo, hi := b.Extent(d)
				e := math.Max(0, math.Max(lo-x[d], x[d]-hi))
				d2 += e * e
			}
			if d2 < best {
				best, p = d2, b
			}
		}
	}
	return h.singleSpec(l, p, x)
}

// singleSpec is the box of level l around x in the parent box p.
func (h *Hierarchy) singleSpec(l int, p *grid.Level, x [3]float64) *spec {
	hc := h.Levels[l].H
	sp := &spec{parent: p}
	for d := 0; d < 3; d++ {
		sp.lo[d] = int(math.Round((x[d] - float64(h.baseN[d])*hc/2 - p.X0[d]) / p.H))
		sp.hi[d] = sp.lo[d] + h.baseN[d]/2
	}
	clamp(sp, h.Cfg.Ghosts, true)
	return sp
}

// close reports whether two boxes of the same parent overlap or are closer
// than the ghost width (parent cells) in all directions.
func (h *Hierarchy) close(a, b *spec) bool {
	if a.parent != b.parent {
		return false
	}
	for d := 0; d < 3; d++ {
		if max(a.lo[d], b.lo[d])-min(a.hi[d], b.hi[d]) >= h.Cfg.Ghosts {
			return false
		}
	}
	return true
}

func contains(a, b *spec) bool {
	if a.parent != b.parent {
		return false
	}
	for d := 0; d < 3; d++ {
		if b.lo[d] < a.lo[d] || b.hi[d] > a.hi[d] {
			return false
		}
	}
	return true
}

// specOf describes an existing box.
func specOf(b *grid.Level) *spec {
	sp := &spec{parent: b.Parent, sym: b.Sym}
	for d := 0; d < 3; d++ {
		sp.lo[d] = int(math.Round((b.X0[d] - b.Parent.X0[d]) / b.Parent.H))
		sp.hi[d] = sp.lo[d] + b.N[d]/2
	}
	return sp
}

// computeSpecs returns the boxes level l (a moving level) should have.
func (h *Hierarchy) computeSpecs(l int) []*spec {
	var single []*spec
	for i, x := range h.Objects {
		if h.objectLevel(i) < l {
			continue
		}
		if sp := h.boxSpec(l, x); sp != nil {
			sp.objs = []int{i}
			single = append(single, sp)
		}
	}
	// groups of objects whose boxes are close (transitively)
	specs := append([]*spec(nil), single...)
	for changed := true; changed; {
		changed = false
		for i := 0; i < len(specs) && !changed; i++ {
			for j := i + 1; j < len(specs); j++ {
				if h.close(specs[i], specs[j]) {
					objs := append(append([]int(nil), specs[i].objs...), specs[j].objs...)
					specs[i] = h.mergedSpec(l, specs[i].parent, objs)
					specs = append(specs[:j], specs[j+1:]...)
					changed = true
					break
				}
			}
		}
	}
	// keep an existing merged box while it is still good
	for i, sp := range specs {
		if len(sp.objs) < 2 {
			continue
		}
		for _, b := range h.Levels[l].Boxes {
			if b.Parent != sp.parent {
				continue
			}
			ob := specOf(b)
			ok := ob.volume() <= 1.5*sp.volume()
			for _, s1 := range single {
				if containsInt(sp.objs, s1.objs[0]) {
					ok = ok && contains(ob, s1)
				}
			}
			if ok {
				ob.objs = sp.objs
				specs[i] = ob
				break
			}
		}
	}
	sort.Slice(specs, func(i, j int) bool { return specs[i].objs[0] < specs[j].objs[0] })
	return specs
}

func containsInt(s []int, x int) bool {
	for _, y := range s {
		if y == x {
			return true
		}
	}
	return false
}

// mergedFrac is the margin of a merged box, as a fraction of the largest
// distance of its objects from their centroid.
const mergedFrac = 0.25

// mergedSpec is the box around the objects objs: the bounding box of
// their single boxes plus a margin of mergedFrac times their largest
// distance from the centroid (the margin lets a rotating pair stay inside
// for a while; none across a symmetry plane the objects lie on).
func (h *Hierarchy) mergedSpec(l int, p *grid.Level, objs []int) *spec {
	var c [3]float64
	for _, i := range objs {
		for d := 0; d < 3; d++ {
			c[d] += h.Objects[i][d] / float64(len(objs))
		}
	}
	var r float64
	sp := &spec{parent: p, objs: objs}
	onPlane := [3]bool{true, true, true}
	for k, i := range objs {
		x := h.Objects[i]
		var r2 float64
		for d := 0; d < 3; d++ {
			r2 += (x[d] - c[d]) * (x[d] - c[d])
			onPlane[d] = onPlane[d] && math.Abs(x[d]) < h.Levels[l].H
		}
		r = math.Max(r, math.Sqrt(r2))
		s1 := h.singleSpec(l, p, x)
		for d := 0; d < 3; d++ {
			if k == 0 || s1.lo[d] < sp.lo[d] {
				sp.lo[d] = s1.lo[d]
			}
			if k == 0 || s1.hi[d] > sp.hi[d] {
				sp.hi[d] = s1.hi[d]
			}
		}
	}
	m := int(math.Ceil(mergedFrac * r / p.H))
	for d := 0; d < 3; d++ {
		if p.Sym[d] && onPlane[d] {
			continue // objects on a symmetry plane stay there
		}
		sp.lo[d] -= m
		sp.hi[d] += m
	}
	clamp(sp, h.Cfg.Ghosts, false)
	return sp
}

// objectLevel is the finest level object i wants (all levels by default).
func (h *Hierarchy) objectLevel(i int) int {
	if i < len(h.ObjectLevels) {
		return h.ObjectLevels[i]
	}
	return len(h.Levels) - 1
}

// SetObjectLevel sets the finest level refined around object i; the boxes
// are added or removed at the next regrid of the levels concerned.
func (h *Hierarchy) SetObjectLevel(i, l int) {
	for len(h.ObjectLevels) < len(h.Objects) {
		h.ObjectLevels = append(h.ObjectLevels, len(h.Levels)-1)
	}
	h.ObjectLevels[i] = l
}

// checkMoving validates the moving-box configuration.
func (h *Hierarchy) checkMoving() error {
	m := h.Cfg.Moving
	if m == 0 {
		return nil
	}
	if m < 0 || m >= len(h.Levels) {
		return fmt.Errorf("moving levels must be in 0..%d (level 0 is fixed)", len(h.Levels)-1)
	}
	b0 := h.Levels[0].Boxes[0]
	for d := 0; d < 3; d++ {
		lo, hi := limits(b0, h.Cfg.Ghosts, d)
		if hi-lo < h.baseN[d]/2 && !b0.Sym[d] {
			return fmt.Errorf("n=%d too small for moving boxes", h.Cfg.N)
		}
	}
	return nil
}

// FirstMoving is the coarsest moving level (len(Levels) if none moves).
func (h *Hierarchy) FirstMoving() int { return len(h.Levels) - h.Cfg.Moving }

// regrid adapts the boxes of level l and of all finer levels to the
// objects. All levels >= l must be at the same time.
func (h *Hierarchy) regrid(l int) {
	if l < h.FirstMoving() || l == 0 {
		return
	}
	for ; l < len(h.Levels); l++ {
		h.applySpecs(l, h.computeSpecs(l), true)
	}
}

// applySpecs makes the boxes of level l those of specs; withData: fill
// them (shift, prolong, copy) — false only before the initial data.
func (h *Hierarchy) applySpecs(l int, specs []*spec, withData bool) {
	lev := h.Levels[l]
	old := lev.Boxes
	used := make([]bool, len(old))
	reuse := make([]int, len(specs))
	for i, sp := range specs {
		reuse[i] = -1
		n := sp.n()
		x := h.Objects[sp.objs[0]]
		for j, b := range old {
			if !used[j] && b.N == n && (b.Contains(x) || len(old) == len(specs) && i == j) {
				reuse[i], used[j] = j, true
				break
			}
		}
	}
	changed := len(old) != len(specs)
	for i := range specs {
		changed = changed || reuse[i] < 0
	}

	// new boxes, filled from the parent and the old boxes
	nb := make([]*grid.Level, len(specs))
	for i, sp := range specs {
		if reuse[i] >= 0 {
			continue
		}
		b := h.newBox(l, sp)
		if withData {
			h.fillNewBox(b, old)
		}
		nb[i] = b
	}
	// shifted (or unchanged) boxes
	for i, sp := range specs {
		if reuse[i] < 0 {
			continue
		}
		b := old[reuse[i]]
		if withData {
			h.shiftBox(b, sp)
		} else {
			h.setGeometry(b, sp)
		}
		nb[i] = b
	}
	r, _ := h.Sys.(Regridder)
	for j, b := range old {
		if !used[j] {
			delete(h.moveBuf, b)
			delete(h.stages, b)
			if r != nil {
				r.DropBox(b)
			}
		}
	}
	lev.Boxes = nb
	if changed && withData {
		h.Rebuilds++
		if h.Log != nil {
			var ext []string
			for _, b := range nb {
				lo, hi := b.Extent(0)
				ylo, yhi := b.Extent(1)
				ext = append(ext, fmt.Sprintf("x[%.4g,%.4g] y[%.4g,%.4g] (%dx%dx%d)", lo, hi, ylo, yhi, b.N[0], b.N[1], b.N[2]))
			}
			h.Log(fmt.Sprintf("t=%.4f regrid level %d: %d -> %d boxes %s", h.levelT[l], l, len(old), len(nb), strings.Join(ext, " ")))
		}
	}
}

func (h *Hierarchy) setGeometry(b *grid.Level, sp *spec) {
	p := sp.parent
	b.Parent, b.Off, b.Sym = p, sp.lo, sp.sym
	for d := 0; d < 3; d++ {
		b.X0[d] = p.X0[d] + float64(sp.lo[d])*p.H
	}
}

// newBox allocates a box for sp with the time stamps of level l.
func (h *Hierarchy) newBox(l int, sp *spec) *grid.Level {
	var x0 [3]float64
	for d := 0; d < 3; d++ {
		x0[d] = sp.parent.X0[d] + float64(sp.lo[d])*sp.parent.H
	}
	b := grid.NewLevel(l, h.Sys.NVar(), h.Sys.NAux(), sp.n(), h.Cfg.Ghosts, h.Levels[l].H, x0, sp.sym)
	b.Parent, b.Off = sp.parent, sp.lo
	b.Dt, b.Sub = h.levelDt[l], h.levelSub[l]
	b.T = h.levelT[l]
	b.T0, b.Tp = b.T-b.Dt, b.T-2*b.Dt
	b.NSteps = min(h.levelSteps[l], 2)
	return b
}

// fillNewBox fills U, U0 and Up of a new box from its parent and copies
// the overlap with the old boxes of the level.
func (h *Hierarchy) fillNewBox(b *grid.Level, old []*grid.Level) {
	p := b.Parent
	srcs, ts := p.TimeLevels()
	all := []box{{hi: b.N}}
	states := func(x *grid.Level) []grid.State { return []grid.State{x.U, x.U0, x.Up} }
	times := []float64{b.T, b.T0, b.Tp}
	for si, st := range states(b) {
		h.prolong(p, b, srcs, ts, times[si], st, all)
	}
	for _, o := range old {
		var shift [3]int // new cell i = old cell i+shift
		var in box
		for d := 0; d < 3; d++ {
			shift[d] = int(math.Round((b.X0[d] - o.X0[d]) / b.H))
			in.lo[d] = max(0, -shift[d])
			in.hi[d] = min(b.N[d], o.N[d]-shift[d])
		}
		if in.empty() {
			continue
		}
		os := states(o)
		for si, st := range states(b) {
			copyBox(st, b, os[si], o, in, shift)
		}
	}
	for _, st := range states(b) {
		h.symFill(b, st)
	}
}

// copyBox copies the cells in (indices of db) from sb (cell i+shift).
func copyBox(dst grid.State, db *grid.Level, src grid.State, sb *grid.Level, in box, shift [3]int) {
	nv := len(dst)
	n := in.size(0)
	grid.ParallelFor(in.size(2), 1, func(_, k0, k1 int) {
		for k := in.lo[2] + k0; k < in.lo[2]+k1; k++ {
			for j := in.lo[1]; j < in.hi[1]; j++ {
				q := db.Idx(in.lo[0], j, k)
				o := sb.Idx(in.lo[0]+shift[0], j+shift[1], k+shift[2])
				for v := 0; v < nv; v++ {
					copy(dst[v][q:q+n], src[v][o:o+n])
				}
			}
		}
	})
}

// shiftBox moves box b to sp (same size): the data are shifted and the
// newly covered cells prolonged from the (new) parent.
func (h *Hierarchy) shiftBox(b *grid.Level, sp *spec) {
	p := sp.parent
	var shift [3]int
	moved := sp.sym != b.Sym
	for d := 0; d < 3; d++ {
		x0 := p.X0[d] + float64(sp.lo[d])*p.H
		shift[d] = int(math.Round((x0 - b.X0[d]) / b.H))
		moved = moved || shift[d] != 0
	}
	h.setGeometry(b, sp)
	if !moved {
		return
	}
	h.Moves++

	// new interior cells not covered by the old interior: up to 3 slabs
	var regions []box
	var in box // already covered part of earlier directions
	for d := 0; d < 3; d++ {
		in.lo[d], in.hi[d] = 0, b.N[d]
	}
	for d := 0; d < 3; d++ {
		olo, ohi := max(-shift[d], 0), min(b.N[d]-shift[d], b.N[d]) // old interior in new indices
		r := in
		if olo >= ohi { // no overlap
			r.lo[d], r.hi[d] = 0, b.N[d]
			regions = append(regions, r)
			in.hi[d] = in.lo[d]
			break
		}
		if olo > 0 {
			r.lo[d], r.hi[d] = 0, olo
			regions = append(regions, r)
		}
		if ohi < b.N[d] {
			r.lo[d], r.hi[d] = ohi, b.N[d]
			regions = append(regions, r)
		}
		in.lo[d], in.hi[d] = olo, ohi
	}

	tmp := h.moveBuf[b]
	if tmp == nil {
		tmp = grid.NewState(len(b.U), b.NPts())
	}
	srcs, ts := p.TimeLevels()
	states := []*grid.State{&b.U, &b.U0, &b.Up}
	times := []float64{b.T, b.T0, b.Tp}
	for si, st := range states {
		old := *st
		if !in.empty() {
			copyBox(tmp, b, old, b, in, shift)
		}
		*st, tmp = tmp, old
		if len(regions) > 0 {
			h.prolong(p, b, srcs, ts, times[si], *st, regions)
		}
		h.symFill(b, *st)
	}
	h.moveBuf[b] = tmp
	if r, ok := h.Sys.(Regridder); ok {
		r.Regrid(b, shift)
	}
}

// trackPoints updates the objects after a step of the deepest level: with
// the Tracker if set, else by integrating dx/dt = -β(x).
func (h *Hierarchy) trackPoints(dt float64) {
	symd := h.Cfg.SymDims()
	for i, x := range h.Objects {
		b := h.FinestBoxAt(x)
		if h.Tracker != nil {
			if y, ok := h.Tracker(b, x); ok {
				h.Objects[i] = y
			}
			continue
		}
		if !h.Cfg.Tracking || h.Cfg.Moving == 0 && h.Cfg.SymFactor() > 1 {
			continue
		}
		var beta [3]float64
		for d := 0; d < 3; d++ {
			beta[d] = b.Interp(b.U[h.betax+d], x)
		}
		for d := 0; d < 3; d++ {
			if symd[d] && x[d] == 0 {
				continue // on a symmetry plane, β^d = 0 there
			}
			h.Objects[i][d] -= beta[d] * dt
		}
	}
}

// LocateExtremum returns a tracker that finds the maximum (sign = 1) or
// minimum (sign = -1) of field v in the box, within radius of the previous
// position (radius 0: whole box), refined by a parabola through the
// neighbours in each direction; points on a symmetry plane stay there.
func LocateExtremum(v int, sign, radius float64) func(lv *grid.Level, x0 [3]float64) ([3]float64, bool) {
	return func(lv *grid.Level, x0 [3]float64) ([3]float64, bool) {
		f := lv.U[v]
		best, bi := math.Inf(-1), [3]int{}
		for k := 0; k < lv.N[2]; k++ {
			for j := 0; j < lv.N[1]; j++ {
				for i := 0; i < lv.N[0]; i++ {
					if radius > 0 {
						y := [3]float64{lv.Coord(0, i), lv.Coord(1, j), lv.Coord(2, k)}
						var r2 float64
						for d := 0; d < 3; d++ {
							r2 += (y[d] - x0[d]) * (y[d] - x0[d])
						}
						if r2 > radius*radius {
							continue
						}
					}
					if x := sign * f[lv.Idx(i, j, k)]; x > best {
						best, bi = x, [3]int{i, j, k}
					}
				}
			}
		}
		if math.IsInf(best, -1) || math.IsNaN(best) {
			return x0, false
		}
		var x [3]float64
		st := lv.Stride()
		p := lv.Idx(bi[0], bi[1], bi[2])
		for d := 0; d < 3; d++ {
			x[d] = lv.Coord(d, bi[d])
			a, b, c := f[p-st[d]], f[p], f[p+st[d]]
			if den := a - 2*b + c; den != 0 {
				s := 0.5 * (a - c) / den
				x[d] += math.Max(-0.5, math.Min(0.5, s)) * lv.H
			}
			if lv.Sym[d] && bi[d] == 0 && x[d] < lv.X0[d]+0.5*lv.H {
				x[d] = lv.X0[d] // symmetric maximum: on the plane
			}
		}
		return x, true
	}
}
