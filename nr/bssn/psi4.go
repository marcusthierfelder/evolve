package bssn

import (
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Gravitational waves: the Weyl scalar Ψ₄ from the 3+1 variables,
//
//	Ψ₄ = −(E_ij − i B_ij) m̄^i m̄^j,
//	E_ij = R_ij − K_ik K^k_j + K K_ij       (electric part, vacuum),
//	B_ij = ε_(i^kl D_k K_l)j                 (magnetic part),
//
// with the triad e_r, e_θ, e_φ built by Gram-Schmidt from the coordinate
// vectors (x,y,z), (−y,x,0) and e_θ = e_φ × e_r, and m̄ = (e_θ − i e_φ)/√2.
// The sign is chosen such that Ψ₄ = ḧ₊ − i ḧ× far away (h₊, h× with
// respect to e_θ, e_φ), see TestPsi4PlaneWave. Matter terms are left out
// (they vanish at the extraction radii).

// psi4Out collects Ψ₄ of a box (re, im, coordinates relative to the
// centre c) or, if eb != nil, the fields E_ij, B_ij, γ_ij (see EBFields).
type psi4Out struct {
	re, im []float64
	c      [3]float64
	eb     [][]float64
}

// NEB is the number of fields of EBFields: E_ij, B_ij, γ_ij (6 each, in
// the order xx, xy, xz, yy, yz, zz).
const NEB = 18

// EBFields computes the electric and magnetic part of the Weyl tensor and
// the physical metric in the interior of the box lv (ghosts filled), for
// interpolation to extraction spheres (smooth, unlike Ψ₄ itself, whose
// tetrad is singular on the z-axis). out has NEB fields.
func (s *System) EBFields(lv *grid.Level, out [][]float64) {
	bssnRHSw(lv, &s.Par, lv.U, nil, nil, nil, &psi4Out{eb: out})
}

// EBParity is the sign of field f of EBFields under the reflection of
// axis d: tensors pick up a sign per index d, B_ij (a pseudo-tensor) one
// more.
func EBParity(f, d int) float64 {
	ij := [6][2]int{{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}}[f%6]
	s := 1.0
	if ij[0] == d {
		s = -s
	}
	if ij[1] == d {
		s = -s
	}
	if f/6 == 1 {
		s = -s
	}
	return s
}

// Psi4At returns Ψ₄ at x (relative to the centre of the tetrad) from the
// NEB values of EBFields at that point.
func Psi4At(x [3]float64, v []float64) (float64, float64) {
	var E, B, g [3][3]float64
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			c := sym6[a][b]
			E[a][b], B[a][b], g[a][b] = v[c], v[6+c], v[12+c]
		}
	}
	return psi4Tetrad(x, &g, &E, &B)
}

func (w *psi4Out) coord(lv *grid.Level, p int) [3]float64 {
	i := p%lv.NT[0] - lv.G
	j := (p/lv.NT[0])%lv.NT[1] - lv.G
	k := p/(lv.NT[0]*lv.NT[1]) - lv.G
	return [3]float64{lv.Coord(0, i) - w.c[0], lv.Coord(1, j) - w.c[1], lv.Coord(2, k) - w.c[2]}
}

// Psi4 computes Re Ψ₄ and Im Ψ₄ in the interior of the box lv (storage
// like the fields of lv), for the tetrad centred at c. The ghosts of lv
// have to be filled.
func (s *System) Psi4(lv *grid.Level, c [3]float64, re, im []float64) {
	bssnRHSw(lv, &s.Par, lv.U, nil, nil, nil, &psi4Out{re: re, im: im, c: c})
}

// ebPoint returns the physical metric and E_ij, B_ij at a point from the
// BSSN variables and their derivatives.
func ebPoint(chi, K float64, gd, Ad, gu, R *[3][3]float64,
	dchi, dK *[3]float64, dg, dA, cu *[3][3][3]float64) (g, E, B [3][3]float64) {
	// physical metric, its inverse, extrinsic curvature
	var gi, Kd [3][3]float64
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			g[a][b] = gd[a][b] / chi
			gi[a][b] = chi * gu[a][b]
			Kd[a][b] = (Ad[a][b] + gd[a][b]*K/3) / chi
		}
	}
	// ∂_k K_ij
	var dKd [3][3][3]float64
	for k := 0; k < 3; k++ {
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				dKd[k][a][b] = (dA[k][a][b]+dg[k][a][b]*K/3+gd[a][b]*dK[k]/3)/chi - Kd[a][b]*dchi[k]/chi
			}
		}
	}
	// physical Christoffel symbols Γ^m_kj
	var gdchi [3]float64 // γ̃^mn ∂_n χ
	for m := 0; m < 3; m++ {
		gdchi[m] = gu[m][0]*dchi[0] + gu[m][1]*dchi[1] + gu[m][2]*dchi[2]
	}
	var G [3][3][3]float64
	for m := 0; m < 3; m++ {
		for k := 0; k < 3; k++ {
			for j := 0; j < 3; j++ {
				v := -gd[k][j] * gdchi[m]
				if m == k {
					v += dchi[j]
				}
				if m == j {
					v += dchi[k]
				}
				G[m][k][j] = cu[m][k][j] - v/(2*chi)
			}
		}
	}
	// D_k K_lj (the term Γ^m_kl K_mj drops out of B: symmetric in k,l)
	var DK [3][3][3]float64
	for k := 0; k < 3; k++ {
		for l := 0; l < 3; l++ {
			for j := 0; j < 3; j++ {
				v := dKd[k][l][j]
				for m := 0; m < 3; m++ {
					v -= G[m][k][l]*Kd[m][j] + G[m][k][j]*Kd[l][m]
				}
				DK[k][l][j] = v
			}
		}
	}
	// E_ij
	var Kud [3][3]float64 // K^i_j
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			Kud[a][b] = gi[a][0]*Kd[0][b] + gi[a][1]*Kd[1][b] + gi[a][2]*Kd[2][b]
		}
	}
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			E[a][b] = R[a][b] - (Kd[a][0]*Kud[0][b] + Kd[a][1]*Kud[1][b] + Kd[a][2]*Kud[2][b]) + K*Kd[a][b]
		}
	}
	// B_ij = ε_i^kl D_k K_lj, symmetrised; ε_iab = √γ [iab]
	detg := g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[2][1]) - g[0][1]*(g[1][0]*g[2][2]-g[1][2]*g[2][0]) +
		g[0][2]*(g[1][0]*g[2][1]-g[1][1]*g[2][0])
	sq := math.Sqrt(detg)
	eps := func(i, a, b int) float64 { return sq * levi(i, a, b) }
	// ε_i^kl = γ^ka γ^lb ε_iab
	var epu [3][3][3]float64
	for i := 0; i < 3; i++ {
		for k := 0; k < 3; k++ {
			for l := 0; l < 3; l++ {
				var v float64
				for a := 0; a < 3; a++ {
					for b := 0; b < 3; b++ {
						if a != b && a != i && b != i {
							v += gi[k][a] * gi[l][b] * eps(i, a, b)
						}
					}
				}
				epu[i][k][l] = v
			}
		}
	}
	var B0 [3][3]float64
	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			var v float64
			for k := 0; k < 3; k++ {
				for l := 0; l < 3; l++ {
					v += epu[i][k][l] * DK[k][l][j]
				}
			}
			B0[i][j] = v
		}
	}
	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			B[i][j] = 0.5 * (B0[i][j] + B0[j][i])
		}
	}
	return g, E, B
}

// psi4Tetrad contracts E and B with the tetrad at x (metric g).
func psi4Tetrad(x [3]float64, g, E, B *[3][3]float64) (float64, float64) {
	gi := invMetric(g)
	detg := g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[2][1]) - g[0][1]*(g[1][0]*g[2][2]-g[1][2]*g[2][0]) +
		g[0][2]*(g[1][0]*g[2][1]-g[1][1]*g[2][0])
	sq := math.Sqrt(detg)

	// triad
	dot := func(a, b [3]float64) float64 {
		var s float64
		for i := 0; i < 3; i++ {
			for j := 0; j < 3; j++ {
				s += g[i][j] * a[i] * b[j]
			}
		}
		return s
	}
	norm := func(a [3]float64) [3]float64 {
		n := math.Sqrt(dot(a, a))
		return [3]float64{a[0] / n, a[1] / n, a[2] / n}
	}
	sub := func(a, b [3]float64, f float64) [3]float64 {
		return [3]float64{a[0] - f*b[0], a[1] - f*b[1], a[2] - f*b[2]}
	}
	er := norm(x)
	ph := [3]float64{-x[1], x[0], 0}
	if x[0]*x[0]+x[1]*x[1] < 1e-20*(x[2]*x[2]+1e-300) { // on the z-axis
		ph = [3]float64{0, 1, 0}
	}
	ep := norm(sub(ph, er, dot(ph, er)))
	var et [3]float64 // e_θ^a = γ^ad ε_dbc e_φ^b e_r^c
	for a := 0; a < 3; a++ {
		for d := 0; d < 3; d++ {
			for b := 0; b < 3; b++ {
				for c := 0; c < 3; c++ {
					if lc := levi(d, b, c); lc != 0 {
						et[a] += gi[a][d] * sq * lc * ep[b] * er[c]
					}
				}
			}
		}
	}
	et = sub(et, er, dot(et, er))
	et = norm(sub(et, ep, dot(et, ep)))

	c2 := func(T *[3][3]float64, a, b [3]float64) float64 {
		var s float64
		for i := 0; i < 3; i++ {
			for j := 0; j < 3; j++ {
				s += T[i][j] * a[i] * b[j]
			}
		}
		return s
	}
	Ett, Epp, Etp := c2(E, et, et), c2(E, ep, ep), c2(E, et, ep)
	Btt, Bpp, Btp := c2(B, et, et), c2(B, ep, ep), c2(B, et, ep)
	return -0.5*(Ett-Epp) + Btp, Etp + 0.5*(Btt-Bpp)
}

// levi is the Levi-Civita symbol [iab].
func levi(i, a, b int) float64 {
	switch {
	case i == a || a == b || i == b:
		return 0
	case (i+1)%3 == a:
		return 1
	}
	return -1
}

func invMetric(g *[3][3]float64) [3][3]float64 {
	det := g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[2][1]) - g[0][1]*(g[1][0]*g[2][2]-g[1][2]*g[2][0]) +
		g[0][2]*(g[1][0]*g[2][1]-g[1][1]*g[2][0])
	var r [3][3]float64
	r[0][0] = (g[1][1]*g[2][2] - g[1][2]*g[2][1]) / det
	r[0][1] = (g[0][2]*g[2][1] - g[0][1]*g[2][2]) / det
	r[0][2] = (g[0][1]*g[1][2] - g[0][2]*g[1][1]) / det
	r[1][0] = (g[1][2]*g[2][0] - g[1][0]*g[2][2]) / det
	r[1][1] = (g[0][0]*g[2][2] - g[0][2]*g[2][0]) / det
	r[1][2] = (g[0][2]*g[1][0] - g[0][0]*g[1][2]) / det
	r[2][0] = (g[1][0]*g[2][1] - g[1][1]*g[2][0]) / det
	r[2][1] = (g[0][1]*g[2][0] - g[0][0]*g[2][1]) / det
	r[2][2] = (g[0][0]*g[1][1] - g[0][1]*g[1][0]) / det
	return r
}
