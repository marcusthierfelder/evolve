// Package gw extracts gravitational waves: Ψ₄ on coordinate spheres,
// decomposed into spin-weighted spherical harmonics of spin weight −2,
//
//	Ψ₄(t, θ, φ) = Σ_lm ψ_lm(t) ₋₂Y_lm(θ, φ),   ψ_lm = ∮ Ψ₄ ₋₂Ȳ_lm dΩ,
//
// and computes strain, radiated energy, angular momentum and linear
// momentum from the modes (fixed-frequency integration, see ffi.go).
package gw

import (
	"fmt"
	"math"
	"math/cmplx"
	"sort"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// SWSH is the spin-weighted spherical harmonic _sY_lm(θ, φ)
// (Goldberg et al. 1967; ₋₂Y_22 = √(5/64π) (1+cos θ)² e^{2iφ}).
func SWSH(s, l, m int, theta, phi float64) complex128 {
	if l < abs(s) || abs(m) > l {
		return 0
	}
	// _sY_lm = (−1)^s √((2l+1)/4π) d^l_{m,−s}(θ) e^{imφ}
	v := math.Sqrt(float64(2*l+1)/(4*math.Pi)) * wignerD(l, m, -s, theta)
	if s%2 != 0 {
		v = -v
	}
	return complex(v, 0) * cmplx.Exp(complex(0, float64(m)*phi))
}

// wignerD is the Wigner small-d function d^l_{m,s}(θ).
func wignerD(l, m, s int, theta float64) float64 {
	c, sn := math.Cos(theta/2), math.Sin(theta/2)
	f := func(n int) float64 { v, _ := math.Lgamma(float64(n + 1)); return v }
	pre := 0.5 * (f(l+m) + f(l-m) + f(l+s) + f(l-s))
	var sum float64
	for k := max(0, m-s); k <= min(l+m, l-s); k++ {
		lg := pre - f(l+m-k) - f(l-s-k) - f(k) - f(k+s-m)
		term := math.Exp(lg) * math.Pow(c, float64(2*l+m-s-2*k)) * math.Pow(sn, float64(2*k+s-m))
		if k%2 != 0 {
			term = -term
		}
		sum += term
	}
	return sum
}

func abs(i int) int {
	if i < 0 {
		return -i
	}
	return i
}

// GaussLegendre returns the n nodes in [−1, 1] and weights.
func GaussLegendre(n int) (x, w []float64) {
	x, w = make([]float64, n), make([]float64, n)
	for i := 0; i < (n+1)/2; i++ {
		z := math.Cos(math.Pi * (float64(i) + 0.75) / (float64(n) + 0.5))
		var dp float64
		for it := 0; it < 100; it++ {
			p0, p1 := 1.0, z
			for k := 2; k <= n; k++ {
				p0, p1 = p1, (float64(2*k-1)*z*p1-float64(k-1)*p0)/float64(k)
			}
			if n == 1 {
				p0, p1 = 1, z
			}
			dp = float64(n) * (z*p1 - p0) / (z*z - 1)
			dz := p1 / dp
			z -= dz
			if math.Abs(dz) < 1e-15 {
				break
			}
		}
		x[i], x[n-1-i] = -z, z
		w[i] = 2 / ((1 - z*z) * dp * dp)
		w[n-1-i] = w[i]
	}
	return x, w
}

// Mode is one (l, m) of a decomposition.
type Mode struct{ L, M int }

// Modes lists l = 2..lmax, m = −l..l.
func Modes(lmax int) []Mode {
	var ms []Mode
	for l := 2; l <= lmax; l++ {
		for m := -l; m <= l; m++ {
			ms = append(ms, Mode{l, m})
		}
	}
	return ms
}

// Sphere is a coordinate sphere with Gauss-Legendre points in cos θ and
// 2·NTheta equidistant points in φ: modes up to l < NTheta are integrated
// exactly.
type Sphere struct {
	R      float64
	Center [3]float64
	theta  []float64
	wt     []float64
	nphi   int
	ylm    [][]complex128 // [mode][point] conj(₋₂Y_lm) · weight
	modes  []Mode
	pts    [][3]float64
}

// NewSphere sets up the sphere of radius r with ntheta points in θ for
// the modes up to lmax.
func NewSphere(r float64, center [3]float64, ntheta, lmax int) *Sphere {
	s := &Sphere{R: r, Center: center, nphi: 2 * ntheta, modes: Modes(lmax)}
	x, w := GaussLegendre(ntheta)
	for i := range x {
		s.theta = append(s.theta, math.Acos(x[i]))
		s.wt = append(s.wt, w[i])
	}
	dphi := 2 * math.Pi / float64(s.nphi)
	for i, th := range s.theta {
		for j := 0; j < s.nphi; j++ {
			ph := float64(j) * dphi
			s.pts = append(s.pts, [3]float64{
				center[0] + r*math.Sin(th)*math.Cos(ph),
				center[1] + r*math.Sin(th)*math.Sin(ph),
				center[2] + r*math.Cos(th)})
			_ = i
		}
	}
	s.ylm = make([][]complex128, len(s.modes))
	for k, md := range s.modes {
		s.ylm[k] = make([]complex128, len(s.pts))
		p := 0
		for i, th := range s.theta {
			for j := 0; j < s.nphi; j++ {
				s.ylm[k][p] = cmplx.Conj(SWSH(-2, md.L, md.M, th, float64(j)*dphi)) * complex(s.wt[i]*dphi, 0)
				p++
			}
		}
	}
	return s
}

// Points are the points of the sphere.
func (s *Sphere) Points() [][3]float64 { return s.pts }

// ModeList returns the modes in the order of Project.
func (s *Sphere) ModeList() []Mode { return s.modes }

// Project returns ψ_lm from the values at the points.
func (s *Sphere) Project(v []complex128) []complex128 {
	out := make([]complex128, len(s.modes))
	grid.ParallelFor(len(s.modes), 1, func(_, lo, hi int) {
		for k := lo; k < hi; k++ {
			var sum complex128
			for p, y := range s.ylm[k] {
				sum += v[p] * y
			}
			out[k] = sum
		}
	})
	return out
}

// Source describes how Ψ₄ is obtained from grid fields: NF smooth fields
// are computed on the boxes (Fields, ghosts of the box filled), interpolated
// to a sphere point and turned into Ψ₄ there (Value, x relative to the
// centre). Parity(f, d) is the sign of field f under the reflection of
// axis d (for symmetric grids).
type Source struct {
	NF     int
	Fields func(lv *grid.Level, out [][]float64)
	Parity func(f, d int) float64
	Value  func(x [3]float64, v []float64) complex128
}

// Extractor evaluates Ψ₄ on spheres of a hierarchy.
type Extractor struct {
	Spheres []*Sphere
	Src     Source

	h    *amr.Hierarchy
	bufs map[*grid.Level][][]float64
}

// NewExtractor sets up spheres of the given radii around center (on the
// symmetry planes of a symmetric grid); every sphere point has to lie
// inside the grid (or its mirror image).
func NewExtractor(h *amr.Hierarchy, radii []float64, center [3]float64, ntheta, lmax int, src Source) (*Extractor, error) {
	if lmax < 2 || ntheta <= lmax {
		return nil, fmt.Errorf("gw: need 2 <= lmax < ntheta (lmax %d, ntheta %d)", lmax, ntheta)
	}
	sym := h.Levels[0].Boxes[0].Sym
	for d := 0; d < 3; d++ {
		if sym[d] && center[d] != 0 {
			return nil, fmt.Errorf("gw: the centre has to lie on the symmetry planes")
		}
	}
	e := &Extractor{Src: src, h: h, bufs: map[*grid.Level][][]float64{}}
	radii = append([]float64(nil), radii...)
	sort.Float64s(radii)
	for _, r := range radii {
		s := NewSphere(r, center, ntheta, lmax)
		for _, x := range s.pts {
			if b, _ := e.locate(x); b == nil {
				lo, hi := h.Levels[0].Boxes[0].Extent(0)
				return nil, fmt.Errorf("gw: sphere r=%g does not fit into the grid (level 0: x in [%g, %g])", r, lo, hi)
			}
		}
		e.Spheres = append(e.Spheres, s)
	}
	return e, nil
}

// locate returns the finest box whose interior (plus mirror cells at a
// symmetry plane) holds the 4x4x4 interpolation stencil around x, and the
// mirror signs of x (−1 per reflected direction).
func (e *Extractor) locate(x [3]float64) (*grid.Level, [3]float64) {
	sym := e.h.Levels[0].Boxes[0].Sym
	for d := 0; d < 3; d++ {
		if sym[d] && x[d] < 0 {
			x[d] = -x[d]
		}
	}
	for l := len(e.h.Levels) - 1; l >= 0; l-- {
		for _, b := range e.h.Levels[l].Boxes {
			if fits(b, x) {
				return b, x
			}
		}
	}
	return nil, x
}

// stencil returns the first cell of the 4-point stencil in direction d.
func stencil(b *grid.Level, x float64, d int) int {
	return int(math.Floor((x-b.X0[d])/b.H-0.5)) - 1
}

func fits(b *grid.Level, x [3]float64) bool {
	for d := 0; d < 3; d++ {
		i0 := stencil(b, x[d], d)
		lo := 0
		if b.Sym[d] {
			lo = -2 // mirrored cells
		}
		if i0 < lo || i0+3 >= b.N[d] {
			return false
		}
	}
	return true
}

// Extract returns r·ψ_lm for every sphere (in the order of ModeList).
// The ghosts of all boxes have to be filled (h.Analyse).
func (e *Extractor) Extract() [][]complex128 {
	for b := range e.bufs { // boxes may have changed
		delete(e.bufs, b)
	}
	nf := e.Src.NF
	var out [][]complex128
	for _, s := range e.Spheres {
		boxes := make([]*grid.Level, len(s.pts))
		xs := make([][3]float64, len(s.pts))
		for p, x := range s.pts {
			b, xm := e.locate(x)
			boxes[p], xs[p] = b, xm
			if _, ok := e.bufs[b]; !ok && b != nil {
				f := make([][]float64, nf)
				for i := range f {
					f[i] = make([]float64, len(b.U[0]))
				}
				e.Src.Fields(b, f)
				e.bufs[b] = f
			}
		}
		v := make([]complex128, len(s.pts))
		grid.ParallelFor(len(s.pts), 64, func(_, lo, hi int) {
			vals := make([]float64, nf)
			for p := lo; p < hi; p++ {
				b := boxes[p]
				if b == nil {
					v[p] = cmplx.NaN()
					continue
				}
				e.interp(b, e.bufs[b], xs[p], vals)
				// back to the point itself
				x := s.pts[p]
				for d := 0; d < 3; d++ {
					if xs[p][d] != x[d] {
						for f := range vals {
							vals[f] *= e.Src.Parity(f, d)
						}
					}
				}
				v[p] = e.Src.Value([3]float64{x[0] - s.Center[0], x[1] - s.Center[1], x[2] - s.Center[2]}, vals)
			}
		})
		modes := s.Project(v)
		for k := range modes {
			modes[k] *= complex(s.R, 0)
		}
		out = append(out, modes)
	}
	return out
}

// interp: 4-point Lagrange interpolation of all fields in each direction;
// cells below 0 at a symmetry plane are the mirror cells (with parity).
func (e *Extractor) interp(b *grid.Level, f [][]float64, x [3]float64, out []float64) {
	var i0 [3]int
	var w [3][4]float64
	for d := 0; d < 3; d++ {
		i0[d] = stencil(b, x[d], d)
		s := (x[d]-b.X0[d])/b.H - 0.5 - float64(i0[d])
		for k := 0; k < 4; k++ {
			v := 1.0
			for m := 0; m < 4; m++ {
				if m != k {
					v *= (s - float64(m)) / float64(k-m)
				}
			}
			w[d][k] = v
		}
	}
	for i := range out {
		out[i] = 0
	}
	for c := 0; c < 4; c++ {
		for bb := 0; bb < 4; bb++ {
			for a := 0; a < 4; a++ {
				idx := [3]int{i0[0] + a, i0[1] + bb, i0[2] + c}
				var refl [3]bool
				for d := 0; d < 3; d++ {
					if idx[d] < 0 {
						idx[d], refl[d] = -1-idx[d], true
					}
				}
				p := b.Idx(idx[0], idx[1], idx[2])
				wt := w[0][a] * w[1][bb] * w[2][c]
				for fi, fld := range f {
					v := wt * fld[p]
					for d := 0; d < 3; d++ {
						if refl[d] {
							v *= e.Src.Parity(fi, d)
						}
					}
					out[fi] += v
				}
			}
		}
	}
}
