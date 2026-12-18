package amr

import (
	"fmt"
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// 1D interpolation weights for the cell-centred 2:1 refinement.
var (
	// prolongation: fine cell at parent centre -1/4 (even fine index) uses
	// parent cells P-3..P+2, at +1/4 (odd fine index) P-2..P+3
	wProEven = grid.LagrangeWeights([]float64{-3, -2, -1, 0, 1, 2}, -0.25)
	wProOdd  = grid.LagrangeWeights([]float64{-2, -1, 0, 1, 2, 3}, 0.25)
	// restriction: parent centre is the midpoint of fine cells 2i and 2i+1;
	// stencil 2i-2..2i+3
	wResLagrange = grid.LagrangeWeights([]float64{-2, -1, 0, 1, 2, 3}, 0.5)
	// conservative restriction: average of the two fine cells
	wResAverage = []float64{0, 0, 0.5, 0.5, 0, 0}
)

const stencilHalf = 3 // half width of the 6-point stencils

// InterpKind selects how a field is transferred between levels.
type InterpKind int

const (
	// Lagrange: 6th-order Lagrange prolongation and restriction, quadratic
	// time interpolation (smooth fields, e.g. the metric).
	Lagrange InterpKind = iota
	// WENO: 4th-order WENO prolongation with monotonicity fix (thesis eqs.
	// 4.23-4.29), conservative averaging for the restriction and linear time
	// interpolation (non-smooth fields, e.g. hydrodynamics).
	WENO
)

// interp6 interpolates from the 6-point window x of parent values to the
// fine cell at parent centre -1/4 (odd=false, window P-3..P+2) or +1/4
// (odd=true, window P-2..P+3).
func interp6(kind InterpKind, x *[6]float64, odd bool) float64 {
	if kind == WENO {
		// 4-point stencil i-1..i+2 around the interval [x_i, x_i+1]
		if odd {
			return weno4(x[1], x[2], x[3], x[4], 0.25)
		}
		return weno4(x[1], x[2], x[3], x[4], 0.75)
	}
	w := wProEven
	if odd {
		w = wProOdd
	}
	return w[0]*x[0] + w[1]*x[1] + w[2]*x[2] + w[3]*x[3] + w[4]*x[4] + w[5]*x[5]
}

// weno4 interpolates at x_i + s*h from f(x_{i-1..i+2}) = a,b,c,d
// (thesis eqs. 4.23-4.29, with the monotonicity modification).
func weno4(a, b, c, d, s float64) float64 {
	const eps = 1e-6
	p1 := b + 0.5*(c-a)*s + 0.5*(c-2*b+a)*s*s
	p2 := b + 0.5*(-d+4*c-3*b)*s + 0.5*(d-2*c+b)*s*s
	is1 := (25*c*c + 64*b*b + 13*a*a + 26*c*a - 52*b*a - 76*c*b) / 12
	is2 := (25*b*b + 64*c*c + 13*d*d + 26*d*b - 52*d*c - 76*c*b) / 12
	a1 := (2 - s) / 3 / ((eps + is1) * (eps + is1))
	a2 := (1 + s) / 3 / ((eps + is2) * (eps + is2))
	lo := math.Min(math.Min(a, b), math.Min(c, d))
	hi := math.Max(math.Max(a, b), math.Max(c, d))
	if p1 > hi || p1 < lo {
		a1 = 0
	}
	if p2 > hi || p2 < lo {
		a2 = 0
	}
	if a1+a2 == 0 {
		return b + s*(c-b)
	}
	return (a1*p1 + a2*p2) / (a1 + a2)
}

// box is a half-open index range [lo,hi) in three dimensions.
type box struct{ lo, hi [3]int }

func (b box) size(d int) int { return b.hi[d] - b.lo[d] }
func (b box) empty() bool {
	return b.hi[0] <= b.lo[0] || b.hi[1] <= b.lo[1] || b.hi[2] <= b.lo[2]
}

// workBuf returns a per-worker scratch buffer of at least n elements.
func (s *Hierarchy) workBuf(w, which, n int) []float64 {
	b := s.bufs[w][which]
	if cap(b) < n {
		b = make([]float64, n)
		s.bufs[w][which] = b
	}
	return b[:n]
}

// ghostBoxes returns the refinement-boundary ghost regions of a level
// (all ghost cells which are not filled by symmetry).
func ghostBoxes(lv *grid.Level) []box {
	g := lv.G
	n := lv.N
	var lo [3]int
	for d := 0; d < 3; d++ {
		lo[d] = -g
		if lv.Sym[d] {
			lo[d] = 0
		}
	}
	var bs []box
	for d := 0; d < 3; d++ {
		var b box
		for e := 0; e < 3; e++ {
			switch {
			case e < d:
				b.lo[e], b.hi[e] = 0, n[e]
			case e > d:
				b.lo[e], b.hi[e] = lo[e], n[e]+g
			}
		}
		if !lv.Sym[d] {
			b.lo[d], b.hi[d] = -g, 0
			bs = append(bs, b)
		}
		b.lo[d], b.hi[d] = n[d], n[d]+g
		bs = append(bs, b)
	}
	return bs
}

// prolong fills the fine cells of the regions of dst (on level c) by
// 6th-order Lagrange interpolation in space from the parent p, after
// interpolating the parent time levels srcs with the weights tw.
func (s *Hierarchy) prolong(p, c *grid.Level, srcs []grid.State, ts []float64, t float64, dst grid.State, regions []box) {
	nv := len(dst)
	ntask := nv * len(regions)
	tw := grid.LagrangeWeights(ts, t)
	// linear time interpolation for WENO fields
	srcsLin, twLin := srcs, tw
	if len(srcs) == 3 {
		srcsLin = srcs[:2]
		twLin = grid.LagrangeWeights(ts[:2], t)
	}
	grid.ParallelFor(ntask, 1, func(w, lo, hi int) {
		for task := lo; task < hi; task++ {
			v := task % nv
			kind := s.Sys.Interp(v)
			if kind == WENO {
				s.prolongVar(p, c, srcsLin, twLin, dst, regions[task/nv], v, w, kind)
			} else {
				s.prolongVar(p, c, srcs, tw, dst, regions[task/nv], v, w, kind)
			}
		}
	})
}

func (s *Hierarchy) prolongVar(p, c *grid.Level, srcs []grid.State, tw []float64, dst grid.State, fb box, v, w int, kind InterpKind) {
	if fb.empty() {
		return
	}
	// parent range needed
	var pa, np, nf [3]int
	for d := 0; d < 3; d++ {
		pa[d] = c.Off[d] + (fb.lo[d] >> 1) - stencilHalf
		pb := c.Off[d] + ((fb.hi[d] - 1) >> 1) + stencilHalf
		np[d] = pb - pa[d] + 1
		nf[d] = fb.size(d)
		if pa[d] < -p.G || pb >= p.N[d]+p.G {
			panic(fmt.Sprintf("prolong: level %d dir %d needs parent cells %d..%d outside of [%d,%d)",
				c.L, d, pa[d], pb, -p.G, p.N[d]+p.G))
		}
	}

	// time interpolation into a
	a := s.workBuf(w, 0, np[0]*np[1]*np[2])
	{
		q := 0
		for k := 0; k < np[2]; k++ {
			for j := 0; j < np[1]; j++ {
				ps := p.Idx(pa[0], pa[1]+j, pa[2]+k)
				switch len(srcs) {
				case 1:
					copy(a[q:q+np[0]], srcs[0][v][ps:ps+np[0]])
				case 2:
					f0, f1 := srcs[0][v][ps:ps+np[0]], srcs[1][v][ps:ps+np[0]]
					w0, w1 := tw[0], tw[1]
					for i := range f0 {
						a[q+i] = w0*f0[i] + w1*f1[i]
					}
				default:
					f0, f1, f2 := srcs[0][v][ps:ps+np[0]], srcs[1][v][ps:ps+np[0]], srcs[2][v][ps:ps+np[0]]
					w0, w1, w2 := tw[0], tw[1], tw[2]
					for i := range f0 {
						a[q+i] = w0*f0[i] + w1*f1[i] + w2*f2[i]
					}
				}
				q += np[0]
			}
		}
	}

	// first stencil point (relative to pa) of the 6-point window for fine
	// index f in direction d, and whether f is at parent centre +1/4
	stencil := func(d, f int) (int, bool) {
		P := c.Off[d] + (f >> 1)
		if f&1 == 0 {
			return P - 3 - pa[d], false
		}
		return P - 2 - pa[d], true
	}
	var x [6]float64

	// x sweep: a (np0,np1,np2) -> b (nf0,np1,np2)
	b := s.workBuf(w, 1, nf[0]*np[1]*np[2])
	for jk := 0; jk < np[1]*np[2]; jk++ {
		src := a[jk*np[0] : (jk+1)*np[0]]
		out := b[jk*nf[0] : (jk+1)*nf[0]]
		for i := 0; i < nf[0]; i++ {
			s0, odd := stencil(0, fb.lo[0]+i)
			copy(x[:], src[s0:s0+6])
			out[i] = interp6(kind, &x, odd)
		}
	}
	// y sweep: b (nf0,np1,np2) -> e (nf0,nf1,np2)
	e := s.workBuf(w, 2, nf[0]*nf[1]*np[2])
	for k := 0; k < np[2]; k++ {
		for j := 0; j < nf[1]; j++ {
			s0, odd := stencil(1, fb.lo[1]+j)
			out := e[(j+nf[1]*k)*nf[0] : (j+1+nf[1]*k)*nf[0]]
			for i := range out {
				for m := 0; m < 6; m++ {
					x[m] = b[i+nf[0]*(s0+m+np[1]*k)]
				}
				out[i] = interp6(kind, &x, odd)
			}
		}
	}
	// z sweep: e (nf0,nf1,np2) -> dst
	plane := nf[0] * nf[1]
	dv := dst[v]
	for k := 0; k < nf[2]; k++ {
		s0, odd := stencil(2, fb.lo[2]+k)
		for j := 0; j < nf[1]; j++ {
			q := c.Idx(fb.lo[0], fb.lo[1]+j, fb.lo[2]+k)
			base := j * nf[0]
			for i := 0; i < nf[0]; i++ {
				for m := 0; m < 6; m++ {
					x[m] = e[base+i+plane*(s0+m)]
				}
				dv[q+i] = interp6(kind, &x, odd)
			}
		}
	}
}

// restrict replaces the parent data under the child (level c) by
// interpolated fine data. Parent cells whose stencil would need fine
// refinement-ghost cells are left untouched.
func (s *Hierarchy) restrict(c, p *grid.Level) {
	var lo, hi [3]int // parent cells relative to c.Off, inclusive range
	for d := 0; d < 3; d++ {
		lo[d] = 1
		if c.Sym[d] {
			lo[d] = 0
		}
		hi[d] = c.N[d]/2 - 2
	}
	var nc, nf [3]int
	for d := 0; d < 3; d++ {
		nc[d] = hi[d] - lo[d] + 1
		nf[d] = 2*nc[d] + 4 // fine cells 2lo-2 .. 2hi+3
	}
	nv := len(c.U)
	grid.ParallelFor(nv, 1, func(w, v0, v1 int) {
		for v := v0; v < v1; v++ {
			src := c.U[v]
			wRes := wResLagrange
			if s.Sys.Interp(v) == WENO {
				wRes = wResAverage
			}
			// x sweep: fine (nf0) -> coarse (nc0), for all fine y,z
			a := s.workBuf(w, 0, nc[0]*nf[1]*nf[2])
			for k := 0; k < nf[2]; k++ {
				for j := 0; j < nf[1]; j++ {
					q := c.Idx(2*lo[0]-2, 2*lo[1]-2+j, 2*lo[2]-2+k)
					out := a[(j+nf[1]*k)*nc[0] : (j+1+nf[1]*k)*nc[0]]
					for i := range out {
						x := src[q+2*i : q+2*i+6]
						out[i] = wRes[0]*x[0] + wRes[1]*x[1] + wRes[2]*x[2] + wRes[3]*x[3] + wRes[4]*x[4] + wRes[5]*x[5]
					}
				}
			}
			// y sweep -> (nc0, nc1, nf2)
			b := s.workBuf(w, 1, nc[0]*nc[1]*nf[2])
			for k := 0; k < nf[2]; k++ {
				for j := 0; j < nc[1]; j++ {
					out := b[(j+nc[1]*k)*nc[0] : (j+1+nc[1]*k)*nc[0]]
					for i := range out {
						var sum float64
						for m := 0; m < 6; m++ {
							sum += wRes[m] * a[i+nc[0]*(2*j+m+nf[1]*k)]
						}
						out[i] = sum
					}
				}
			}
			// z sweep -> parent
			dv := p.U[v]
			plane := nc[0] * nc[1]
			for k := 0; k < nc[2]; k++ {
				for j := 0; j < nc[1]; j++ {
					q := p.Idx(c.Off[0]+lo[0], c.Off[1]+lo[1]+j, c.Off[2]+lo[2]+k)
					for i := 0; i < nc[0]; i++ {
						var sum float64
						for m := 0; m < 6; m++ {
							sum += wRes[m] * b[i+j*nc[0]+plane*(2*k+m)]
						}
						dv[q+i] = sum
					}
				}
			}
		}
	})
}

// symFill sets the ghost cells at symmetry planes by reflection.
func (s *Hierarchy) symFill(lv *grid.Level, u grid.State) {
	g := lv.G
	nv := len(u)
	for d := 0; d < 3; d++ {
		if !lv.Sym[d] {
			continue
		}
		d := d
		grid.ParallelFor(nv, 1, func(_, v0, v1 int) {
			for v := v0; v < v1; v++ {
				f := u[v]
				par := s.Sys.Parity(v, d)
				var lo, hi [3]int
				for e := 0; e < 3; e++ {
					lo[e], hi[e] = -g, lv.N[e]+g
				}
				hi[d] = 0
				var ijk [3]int
				for ijk[2] = lo[2]; ijk[2] < hi[2]; ijk[2]++ {
					for ijk[1] = lo[1]; ijk[1] < hi[1]; ijk[1]++ {
						for ijk[0] = lo[0]; ijk[0] < hi[0]; ijk[0]++ {
							m := ijk
							m[d] = -1 - ijk[d]
							f[lv.Idx(ijk[0], ijk[1], ijk[2])] = par * f[lv.Idx(m[0], m[1], m[2])]
						}
					}
				}
			}
		})
	}
}

// fillGhosts sets all ghost cells of state u of box lv at time t which are
// not evolved: refinement boundaries by interpolation from the parent box,
// and symmetry ghosts.
func (s *Hierarchy) fillGhosts(lv *grid.Level, u grid.State, t float64) {
	if p := lv.Parent; p != nil {
		srcs, ts := p.TimeLevels()
		// avoid needless work when t coincides with a stored time level
		for i := range ts {
			if math.Abs(ts[i]-t) < 1e-12*math.Max(1, math.Abs(t)) {
				srcs, ts, t = []grid.State{srcs[i]}, []float64{ts[i]}, ts[i]
				break
			}
		}
		s.prolong(p, lv, srcs, ts, t, u, ghostBoxes(lv))
	}
	s.symFill(lv, u)
}

// rhs evaluates the right hand side of box lv for state u into r.
func (s *Hierarchy) rhs(lv *grid.Level, u, r grid.State) {
	s.Sys.RHS(lv, u, r, lv.L == 0)
}

// RK4 coefficients (thesis eq. 4.18)
var (
	rkC = [4]float64{0, 0.5, 0.5, 1}
	rkA = [4]float64{0.5, 0.5, 1, 0}
	rkB = [4]float64{1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6}
)

// stepLevel advances all boxes of level l by one step of size dt.
func (s *Hierarchy) stepLevel(l int) {
	for _, b := range s.Levels[l].Boxes {
		if s.Cfg.Integrator == "rk45" {
			s.stepBoxRK45(b)
		} else {
			s.stepBox(b)
		}
	}
}

// stepBox advances box lv by one RK4 step of size lv.Dt.
func (s *Hierarchy) stepBox(lv *grid.Level) {
	lv.Up, lv.U0 = lv.U0, lv.Up
	lv.Tp, lv.T0 = lv.T0, lv.T
	grid.Copy(lv.U0, lv.U)
	t0, dt := lv.T, lv.Dt
	np := lv.NPts()
	nv := len(lv.U)
	x := lv.U0
	for st := 0; st < 4; st++ {
		s.fillGhosts(lv, x, t0+rkC[st]*dt)
		s.rhs(lv, x, lv.K)
		bdt, adt := rkB[st]*dt, rkA[st]*dt
		last := st == 3
		grid.ParallelFor(np, 8192, func(_, lo, hi int) {
			for v := 0; v < nv; v++ {
				u, u0, k, wv := lv.U[v][lo:hi], lv.U0[v][lo:hi], lv.K[v][lo:hi], lv.W[v][lo:hi]
				if last {
					for i := range u {
						u[i] += bdt * k[i]
					}
				} else {
					for i := range u {
						u[i] += bdt * k[i]
						wv[i] = u0[i] + adt*k[i]
					}
				}
			}
		})
		if !last {
			s.Sys.PostStep(lv, lv.W)
			x = lv.W
		}
	}
	s.Sys.PostStep(lv, lv.U)
	lv.T = t0 + dt
	lv.NSteps++
	s.symFill(lv, lv.U)
}

// advance performs one step of level l followed by the (sub)steps of all
// finer levels (Berger-Oliger recursion, thesis sec. 4.4) and the regrid
// of level l.
func (s *Hierarchy) advance(l int) {
	s.stepLevel(l)
	s.levelT[l] += s.levelDt[l]
	s.levelSteps[l]++
	if l == len(s.Levels)-1 || len(s.Levels[l+1].Boxes) == 0 {
		// deepest level with boxes: the finer (empty) levels just follow
		for k := l + 1; k < len(s.Levels); k++ {
			s.levelT[k] = s.levelT[l]
		}
		s.trackPoints(s.levelDt[l])
		// (also the empty moving levels below a fixed deepest level, which
		// may get boxes again)
		s.regrid(max(l, s.FirstMoving()))
		return
	}
	for i := 0; i < s.levelSub[l+1]; i++ {
		s.advance(l + 1)
	}
	for _, c := range s.Levels[l+1].Boxes {
		s.restrict(c, c.Parent)
	}
	for _, b := range s.Levels[l].Boxes {
		s.symFill(b, b.U)
	}
	s.regrid(l)
}
