package amr

import (
	"fmt"
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Elliptic solver on the boxes of the hierarchy (initial data, e.g. the
// Hamiltonian constraint of Bowen-York punctures, Brandt & Brügmann 1997).
//
// SolveElliptic solves the nonlinear equation
//
//	Δu = S(x, u)        with dS/du >= 0
//
// for field v (even under all reflections) of every box, with the 4th-order
// flat Laplacian, u ~ c/r at the outer boundary (Robin condition on level
// 0) and the composite-grid coupling of the levels:
//
//   - a sweep goes from the coarsest to the finest level; every box gets
//     its refinement ghosts from its parent (6th-order prolongation, as in
//     the evolution) and is solved by Newton's method with conjugate
//     gradients for the linear steps (the operator -Δ + dS/du is symmetric
//     positive definite with Dirichlet ghosts and reflection ghosts at
//     symmetry planes),
//   - then the fine solution is restricted to the parents and, on the
//     restricted cells, the coarse equation gets the defect correction
//     τ = L_c(R u_f) - S(R u_f) (full approximation scheme): the coarse
//     solution then reproduces the fine one where both exist and the
//     coarse levels feel the fine solution everywhere,
//   - sweeps are repeated until u changes by less than Tol (max norm).

var debugElliptic = false

// ellipticMargin: see restrictVar.
var ellipticMargin = 3

// Source returns S and dS/du at cell p of box b for the value u.
type Source func(b *grid.Level, p int, u float64) (s, ds float64)

// EllipticOpts controls SolveElliptic.
type EllipticOpts struct {
	Tol       float64 // max change of u per sweep at convergence (default 1e-9)
	MaxSweeps int     // default 60
	// KeepGuess: start from the given u on all boxes (default: the
	// boxes of the finer levels start from the parent's solution)
	KeepGuess bool
	Log       func(string)
}

// lap4 are the 4th-order second-derivative weights for offsets -2..2.
var lap4 = [5]float64{-1.0 / 12, 16.0 / 12, -30.0 / 12, 16.0 / 12, -1.0 / 12}

// SolveElliptic solves Δu = S(x,u) for field v (see above); u holds the
// initial guess and receives the solution including all ghost cells.
func (h *Hierarchy) SolveElliptic(v int, src Source, opt EllipticOpts) error {
	if opt.Tol <= 0 {
		opt.Tol = 1e-9
	}
	if opt.MaxSweeps <= 0 {
		opt.MaxSweeps = 60
	}
	boxes := h.AllBoxes()
	masks := map[*grid.Level][]bool{}
	taus := map[*grid.Level][]float64{}
	old := map[*grid.Level][]float64{}
	for _, b := range boxes {
		masks[b] = make([]bool, b.NPts())
		taus[b] = make([]float64, b.NPts())
		old[b] = make([]float64, b.NPts())
	}
	for sweep := 1; sweep <= opt.MaxSweeps; sweep++ {
		for _, b := range boxes {
			copy(old[b], b.U[v])
		}
		var newton, cg int
		for _, b := range boxes {
			if sweep == 1 && b.Parent != nil && !opt.KeepGuess {
				// start from the parent's solution
				h.prolongVar(b.Parent, b, []grid.State{b.Parent.U}, []float64{1}, b.U, box{hi: b.N}, v, 0, h.Sys.Interp(v))
			}
			h.ellipticGhosts(b, v)
			nn, nc, err := h.solveBox(b, v, src, taus[b])
			if err != nil {
				return fmt.Errorf("sweep %d, level %d: %w", sweep, b.L, err)
			}
			newton += nn
			cg += nc
		}
		// fine to coarse, the restricted cells are fixed afterwards
		for l := len(h.Levels) - 1; l >= 1; l-- {
			for _, c := range h.Levels[l].Boxes {
				h.restrictVar(c, c.Parent, v, masks[c.Parent])
			}
			for _, p := range h.Levels[l-1].Boxes {
				h.ellipticGhosts(p, v)
				h.defect(p, v, src, masks[p], taus[p])
			}
		}
		var change, umax float64
		for _, b := range boxes {
			u, o := b.U[v], old[b]
			b.ForInterior(func(p int, _ [3]float64) {
				change = math.Max(change, math.Abs(u[p]-o[p]))
				umax = math.Max(umax, math.Abs(u[p]))
			})
		}
		if opt.Log != nil {
			opt.Log(fmt.Sprintf("elliptic sweep %2d: max change %.3e (max |u| %.4e), %d Newton steps, %d CG iterations",
				sweep, change, umax, newton, cg))
		}
		if change < opt.Tol && sweep > 1 {
			for _, b := range boxes {
				h.ellipticGhosts(b, v)
			}
			return nil
		}
	}
	return fmt.Errorf("elliptic solver: no convergence after %d sweeps", opt.MaxSweeps)
}

// ellipticGhosts sets the ghosts of field v of box b: from the parent, or
// u ~ 1/r at the outer boundary of level 0, and reflection ghosts.
func (h *Hierarchy) ellipticGhosts(b *grid.Level, v int) {
	if p := b.Parent; p != nil {
		for _, r := range ghostBoxes(b) {
			h.prolongVar(p, b, []grid.State{p.U}, []float64{1}, b.U, r, v, 0, h.Sys.Interp(v))
		}
	} else {
		symFillField(b, b.U[v], 1)
		robinGhosts(b, b.U[v])
	}
	symFillField(b, b.U[v], 1)
}

// symFillField sets the reflection ghosts of one field with parity par.
func symFillField(b *grid.Level, f []float64, par float64) {
	g := b.G
	for d := 0; d < 3; d++ {
		if !b.Sym[d] {
			continue
		}
		var lo, hi [3]int
		for e := 0; e < 3; e++ {
			lo[e], hi[e] = -g, b.N[e]+g
		}
		hi[d] = 0
		var ijk [3]int
		for ijk[2] = lo[2]; ijk[2] < hi[2]; ijk[2]++ {
			for ijk[1] = lo[1]; ijk[1] < hi[1]; ijk[1]++ {
				for ijk[0] = lo[0]; ijk[0] < hi[0]; ijk[0]++ {
					m := ijk
					m[d] = -1 - ijk[d]
					f[b.Idx(ijk[0], ijk[1], ijk[2])] = par * f[b.Idx(m[0], m[1], m[2])]
				}
			}
		}
	}
}

// restrictVar restricts field v of child c into its parent p (as restrict)
// and marks the written parent cells in mask.
func (h *Hierarchy) restrictVar(c, p *grid.Level, v int, mask []bool) {
	save := make([][]float64, len(p.U))
	for w := range p.U {
		if w != v {
			save[w] = append([]float64(nil), p.U[w]...)
		}
	}
	h.restrict(c, p)
	for w := range p.U {
		if w != v {
			copy(p.U[w], save[w])
		}
	}
	// the τ region: restricted cells (see restrict) at least ellipticMargin
	// parent cells away from the child's refinement boundary, so that the
	// prolongation stencils of the child's ghosts do not feed the fine
	// solution back to itself
	var lo, hi [3]int
	for d := 0; d < 3; d++ {
		lo[d] = 1 + ellipticMargin
		if c.Sym[d] {
			lo[d] = 0
		}
		hi[d] = c.N[d]/2 - 2 - ellipticMargin
	}
	for k := lo[2]; k <= hi[2]; k++ {
		for j := lo[1]; j <= hi[1]; j++ {
			for i := lo[0]; i <= hi[0]; i++ {
				mask[p.Idx(c.Off[0]+i, c.Off[1]+j, c.Off[2]+k)] = true
			}
		}
	}
}

// defect sets tau = Δu - S(u) on the masked cells of b (0 elsewhere).
func (h *Hierarchy) defect(b *grid.Level, v int, src Source, mask []bool, tau []float64) {
	u := b.U[v]
	h2 := 1 / (b.H * b.H)
	st := b.Stride()
	b.ForInterior(func(p int, _ [3]float64) {
		tau[p] = 0
		if !mask[p] {
			return
		}
		var lap float64
		for d := 0; d < 3; d++ {
			s := st[d]
			lap += lap4[0]*u[p-2*s] + lap4[1]*u[p-s] + lap4[2]*u[p] + lap4[3]*u[p+s] + lap4[4]*u[p+2*s]
		}
		sv, _ := src(b, p, u[p])
		tau[p] = lap*h2 - sv
	})
}

// solveBox solves Δu = S(u) + τ on the interior cells of b by Newton's
// method; the ghosts are fixed.
func (h *Hierarchy) solveBox(b *grid.Level, v int, src Source, tau []float64) (newton, cgIt int, err error) {
	u := b.U[v]
	np := b.NPts()
	mask := h.noMask(b)
	res := make([]float64, np)
	c := make([]float64, np)
	du := make([]float64, np)
	ws := [4][]float64{make([]float64, np), make([]float64, np), make([]float64, np), make([]float64, np)}
	var r0 float64
	for it := 0; it < 30; it++ {
		// residual R = Δu - S(u), c = dS/du
		var rmax float64
		h2 := 1 / (b.H * b.H)
		st := b.Stride()
		grid.ParallelFor(b.N[2], 1, func(_, k0, k1 int) {
			for k := k0; k < k1; k++ {
				for j := 0; j < b.N[1]; j++ {
					for i := 0; i < b.N[0]; i++ {
						p := b.Idx(i, j, k)
						var lap float64
						for d := 0; d < 3; d++ {
							s := st[d]
							lap += lap4[0]*u[p-2*s] + lap4[1]*u[p-s] + lap4[2]*u[p] + lap4[3]*u[p+s] + lap4[4]*u[p+2*s]
						}
						s, ds := src(b, p, u[p])
						res[p] = lap*h2 - s - tau[p]
						c[p] = ds
					}
				}
			}
		})
		b.ForInterior(func(p int, _ [3]float64) { rmax = math.Max(rmax, math.Abs(res[p])) })
		if it == 0 {
			r0 = rmax
		}
		if rmax == 0 || rmax < 1e-13 || it > 0 && rmax < 1e-7*r0 {
			return newton, cgIt, nil
		}
		if math.IsNaN(rmax) {
			return newton, cgIt, fmt.Errorf("NaN in the residual")
		}
		n := h.cg(b, mask, c, res, du, ws, 1e-4)
		cgIt += n
		newton++
		b.ForInterior(func(p int, _ [3]float64) { u[p] += du[p] })
		symFillField(b, u, 1)
		if b.Parent == nil {
			robinGhosts(b, u)
			symFillField(b, u, 1)
		}
		if debugElliptic {
			fmt.Printf("  level %d newton %d: |R| %.3e, %d iterations\n", b.L, it, rmax, n)
		}
		if rmax < 1e-11 {
			break
		}
	}
	return newton, cgIt, nil
}

// robinGhosts sets the outer ghosts of f on a box without parent:
// f(ghost) = f(nearest interior cell) * r_interior/r_ghost (u ~ 1/r).
func robinGhosts(b *grid.Level, f []float64) {
	for _, r := range ghostBoxes(b) {
		for k := r.lo[2]; k < r.hi[2]; k++ {
			for j := r.lo[1]; j < r.hi[1]; j++ {
				for i := r.lo[0]; i < r.hi[0]; i++ {
					ijk := [3]int{i, j, k}
					var c [3]int
					var rg, rc float64
					for d := 0; d < 3; d++ {
						c[d] = min(max(ijk[d], 0), b.N[d]-1)
						xg, xc := b.Coord(d, ijk[d]), b.Coord(d, c[d])
						rg += xg * xg
						rc += xc * xc
					}
					f[b.Idx(i, j, k)] = f[b.Idx(c[0], c[1], c[2])] * math.Sqrt(rc/rg)
				}
			}
		}
	}
}

// cg solves (-Δ + c) x = r on the free interior cells to relative accuracy
// tol with BiCGSTAB (the ghosts of x are zero, reflections at symmetry
// planes, and on level 0 the Robin condition, which makes the operator
// slightly unsymmetric); returns the iterations.
func (h *Hierarchy) cg(b *grid.Level, mask []bool, c, r, x []float64, ws [4][]float64, tol float64) int {
	np := b.NPts()
	if h.ellWork == nil {
		h.ellWork = map[*grid.Level][][]float64{}
	}
	wk := h.ellWork[b]
	if wk == nil {
		for i := 0; i < 6; i++ {
			wk = append(wk, make([]float64, np))
		}
		h.ellWork[b] = wk
	}
	res, rh, pp, vv, ss, tt := wk[0], wk[1], wk[2], wk[3], wk[4], wk[5]
	for i := 0; i < np; i++ {
		x[i], res[i], rh[i], pp[i], vv[i], ss[i], tt[i] = 0, 0, 0, 0, 0, 0, 0
	}
	robin := b.Parent == nil
	h2 := 1 / (b.H * b.H)
	st := b.Stride()
	apply := func(d, q []float64) {
		symFillField(b, d, 1)
		if robin {
			robinGhosts(b, d)
			symFillField(b, d, 1)
		}
		grid.ParallelFor(b.N[2], 1, func(_, k0, k1 int) {
			for k := k0; k < k1; k++ {
				for j := 0; j < b.N[1]; j++ {
					for i := 0; i < b.N[0]; i++ {
						p := b.Idx(i, j, k)
						if mask[p] {
							q[p] = 0
							continue
						}
						var lap float64
						for dd := 0; dd < 3; dd++ {
							s := st[dd]
							lap += lap4[0]*d[p-2*s] + lap4[1]*d[p-s] + lap4[2]*d[p] + lap4[3]*d[p+s] + lap4[4]*d[p+2*s]
						}
						q[p] = -lap*h2 + c[p]*d[p]
					}
				}
			}
		})
	}
	idx := h.interiorIdx(b)
	part := make([]float64, grid.Workers())
	dot := func(a, bb []float64) float64 {
		for i := range part {
			part[i] = 0
		}
		grid.ParallelFor(len(idx), 8192, func(w, lo, hi int) {
			var s float64
			for _, p := range idx[lo:hi] {
				s += a[p] * bb[p]
			}
			part[w] += s
		})
		var s float64
		for _, x := range part {
			s += x
		}
		return s
	}
	each := func(f func(p int)) {
		grid.ParallelFor(len(idx), 8192, func(_, lo, hi int) {
			for _, p := range idx[lo:hi] {
				f(p)
			}
		})
	}
	for _, p := range idx {
		res[p], rh[p] = r[p], r[p]
	}
	rr0 := dot(res, res)
	if rr0 == 0 {
		return 0
	}
	rho, alpha, omega := 1.0, 1.0, 1.0
	maxIt := 2000
	it := 0
	for ; it < maxIt; it++ {
		rhoNew := dot(rh, res)
		if rhoNew == 0 {
			break
		}
		beta := rhoNew / rho * alpha / omega
		rho = rhoNew
		each(func(p int) { pp[p] = res[p] + beta*(pp[p]-omega*vv[p]) })
		apply(pp, vv)
		alpha = rho / dot(rh, vv)
		each(func(p int) { ss[p] = res[p] - alpha*vv[p] })
		if dot(ss, ss) < tol*tol*rr0 {
			for _, p := range idx {
				x[p] += alpha * pp[p]
			}
			it++
			break
		}
		apply(ss, tt)
		omega = dot(tt, ss) / dot(tt, tt)
		each(func(p int) {
			x[p] += alpha*pp[p] + omega*ss[p]
			res[p] = ss[p] - omega*tt[p]
		})
		if dot(res, res) < tol*tol*rr0 {
			it++
			break
		}
	}
	return it
}

// noMask returns an all-false mask for b (kept per box).
func (h *Hierarchy) noMask(b *grid.Level) []bool {
	if h.ellMask == nil {
		h.ellMask = map[*grid.Level][]bool{}
	}
	m := h.ellMask[b]
	if m == nil {
		m = make([]bool, b.NPts())
		h.ellMask[b] = m
	}
	return m
}

// interiorIdx returns the storage indices of the interior cells of b.
func (h *Hierarchy) interiorIdx(b *grid.Level) []int {
	if h.ellIdx == nil {
		h.ellIdx = map[*grid.Level][]int{}
	}
	if idx := h.ellIdx[b]; idx != nil {
		return idx
	}
	idx := make([]int, 0, b.N[0]*b.N[1]*b.N[2])
	for k := 0; k < b.N[2]; k++ {
		for j := 0; j < b.N[1]; j++ {
			p := b.Idx(0, j, k)
			for i := 0; i < b.N[0]; i++ {
				idx = append(idx, p+i)
			}
		}
	}
	h.ellIdx[b] = idx
	return idx
}
