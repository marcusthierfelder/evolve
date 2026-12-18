// Package grid provides cell-centred boxes with ghost zones, the storage of
// the evolved fields and parallel loops over them.
package grid

import "math"

// State holds one copy of all fields of a box: State[v][ijk].
type State [][]float64

// NewState allocates nv fields of npts values.
func NewState(nv, npts int) State {
	s := make(State, nv)
	for v := range s {
		s[v] = make([]float64, npts)
	}
	return s
}

// Copy copies src into dst (in parallel).
func Copy(dst, src State) {
	nv := len(dst)
	np := len(dst[0])
	ParallelFor(np, 16384, func(_, lo, hi int) {
		for v := 0; v < nv; v++ {
			copy(dst[v][lo:hi], src[v][lo:hi])
		}
	})
}

// Level is one cell-centred box of a refinement level (a level of the
// amr hierarchy consists of one or more boxes).
//
// Interior cells have indices 0..N-1 in every direction, ghost cells -G..-1
// and N..N+G-1. Cell i has its centre at X0 + (i+1/2)H. The lower face of
// the box is aligned with a face of the parent box: X0 = parent.X0 +
// Off*parent.H.
type Level struct {
	L   int     // level number, 0 = coarsest
	N   [3]int  // interior cells
	G   int     // ghost width
	NT  [3]int  // total cells including ghosts
	H   float64 // grid spacing
	X0  [3]float64
	Off [3]int // offset of lower face in parent cells (of the box Parent)
	// Parent is the box of the next coarser level containing this box
	// (nil on level 0).
	Parent *Level
	Sym    [3]bool // reflection symmetry at the lower face (plane x_d = 0)

	T   float64 // current time of U
	T0  float64 // time of U0
	Tp  float64 // time of Up
	Dt  float64 // time step
	Sub int     // number of steps per parent step (1 or 2)

	NSteps int // steps taken (number of valid past time levels)

	// U: current state, U0: state at T0 (start of the last step),
	// Up: at Tp (start of the step before), W: RK stage state, K: right
	// hand side.
	U, U0, Up, W, K State

	// Aux holds derived (diagnostic) fields, e.g. constraints.
	Aux State
}

// NewLevel allocates a level with nv evolved and naux auxiliary fields.
func NewLevel(l, nv, naux int, n [3]int, g int, h float64, x0 [3]float64, sym [3]bool) *Level {
	lv := &Level{L: l, N: n, G: g, H: h, X0: x0, Sym: sym}
	for d := 0; d < 3; d++ {
		lv.NT[d] = n[d] + 2*g
	}
	np := lv.NPts()
	lv.U = NewState(nv, np)
	lv.U0 = NewState(nv, np)
	lv.Up = NewState(nv, np)
	lv.W = NewState(nv, np)
	lv.K = NewState(nv, np)
	lv.Aux = NewState(naux, np)
	return lv
}

// NPts is the total number of cells including ghosts.
func (lv *Level) NPts() int { return lv.NT[0] * lv.NT[1] * lv.NT[2] }

// Idx returns the storage index of cell (i,j,k); ghosts have negative
// indices or indices >= N.
func (lv *Level) Idx(i, j, k int) int {
	g := lv.G
	return (i + g) + lv.NT[0]*((j+g)+lv.NT[1]*(k+g))
}

// Stride returns the storage offsets of neighbours in x, y and z.
func (lv *Level) Stride() [3]int { return [3]int{1, lv.NT[0], lv.NT[0] * lv.NT[1]} }

// Coord returns the coordinate of the centre of cell i in direction d.
func (lv *Level) Coord(d, i int) float64 {
	return lv.X0[d] + (float64(i)+0.5)*lv.H
}

// Extent returns the coordinate range covered by the interior.
func (lv *Level) Extent(d int) (float64, float64) {
	return lv.X0[d], lv.X0[d] + float64(lv.N[d])*lv.H
}

// TimeLevels returns the stored time levels (newest first) and their
// times, used for time interpolation when this level acts as a parent.
func (lv *Level) TimeLevels() ([]State, []float64) {
	switch {
	case lv.NSteps >= 2:
		return []State{lv.U, lv.U0, lv.Up}, []float64{lv.T, lv.T0, lv.Tp}
	case lv.NSteps == 1:
		return []State{lv.U, lv.U0}, []float64{lv.T, lv.T0}
	default:
		return []State{lv.U}, []float64{lv.T}
	}
}

// ForInterior calls f for every interior cell with its coordinates.
func (lv *Level) ForInterior(f func(p int, x [3]float64)) {
	for k := 0; k < lv.N[2]; k++ {
		z := lv.Coord(2, k)
		for j := 0; j < lv.N[1]; j++ {
			y := lv.Coord(1, j)
			p := lv.Idx(0, j, k)
			for i := 0; i < lv.N[0]; i++ {
				f(p+i, [3]float64{lv.Coord(0, i), y, z})
			}
		}
	}
}

// ForAll calls f for every cell including ghosts.
func (lv *Level) ForAll(f func(p int, x [3]float64)) {
	g := lv.G
	for k := -g; k < lv.N[2]+g; k++ {
		z := lv.Coord(2, k)
		for j := -g; j < lv.N[1]+g; j++ {
			y := lv.Coord(1, j)
			for i := -g; i < lv.N[0]+g; i++ {
				f(lv.Idx(i, j, k), [3]float64{lv.Coord(0, i), y, z})
			}
		}
	}
}

// Interp interpolates field f of this level at point x (4-point Lagrange
// per direction).
func (lv *Level) Interp(f []float64, x [3]float64) float64 {
	var i0 [3]int
	var w [3][]float64
	for d := 0; d < 3; d++ {
		q := (x[d]-lv.X0[d])/lv.H - 0.5
		fl := math.Floor(q)
		i0[d] = int(fl) - 1
		w[d] = LagrangeWeights([]float64{-1, 0, 1, 2}, q-fl)
	}
	var sum float64
	for c := 0; c < 4; c++ {
		for b := 0; b < 4; b++ {
			for a := 0; a < 4; a++ {
				sum += w[0][a] * w[1][b] * w[2][c] * f[lv.Idx(i0[0]+a, i0[1]+b, i0[2]+c)]
			}
		}
	}
	return sum
}

// LagrangeWeights returns the weights of the Lagrange polynomial through
// the nodes xs evaluated at x.
func LagrangeWeights(xs []float64, x float64) []float64 {
	w := make([]float64, len(xs))
	for i := range xs {
		p := 1.0
		for j := range xs {
			if j != i {
				p *= (x - xs[j]) / (xs[i] - xs[j])
			}
		}
		w[i] = p
	}
	return w
}

// Contains reports whether x lies in the interior region of the box (at a
// symmetry plane also its mirror image does).
func (lv *Level) Contains(x [3]float64) bool {
	for d := 0; d < 3; d++ {
		lo, hi := lv.Extent(d)
		if x[d] < lo || x[d] >= hi {
			return false
		}
	}
	return true
}
