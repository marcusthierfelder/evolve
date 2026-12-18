package bssn

import (
	"math"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Params are the parameters of the evolution equations.
type Params struct {
	MuS      float64 // Gamma-driver coefficient μ_S (eq. 2.14/2.15)
	Eta      float64 // Gamma-driver damping η
	BDriver  bool    // true: eq. 2.14 with B^i, false: integrated eq. 2.15
	Diss     float64 // Kreiss-Oliger dissipation strength σ
	ChiFloor float64 // lower bound for χ
	ShiftAdv bool    // advection terms β^j∂_j in the shift equations
	LapseAdv bool    // advection term in the 1+log condition
	Order    int     // finite-difference order: 4 or 6
}

// DefaultParams returns the standard moving-puncture setup.
func DefaultParams() Params {
	return Params{
		MuS:      0.75,
		Eta:      2.0,
		BDriver:  true,
		Diss:     0.3,
		ChiFloor: 1e-6,
		ShiftAdv: true,
		LapseAdv: true,
		Order:    4,
	}
}

// fd holds the finite-difference stencils of order 4 or 6, including the
// 1/h factors and the dissipation strength.
type fd struct {
	six        bool
	a1, a2, a3 float64 // first derivative
	b0, b1     float64 // second derivative
	b2, b3     float64
	adv        [7]float64 // lopsided derivative for b >= 0, offsets alo..
	alo, anum  int
	ko         float64 // Kreiss-Oliger factor
}

// newFD returns the stencils of the given order for spacing h and
// Kreiss-Oliger strength sigma.
func newFD(order int, h, sigma float64) *fd {
	o := &fd{}
	if order == 6 {
		o.six = true
		o.a1, o.a2, o.a3 = 45/(60*h), -9/(60*h), 1/(60*h)
		h2 := 180 * h * h
		o.b0, o.b1, o.b2, o.b3 = -490/h2, 270/h2, -27/h2, 2/h2
		// offsets -2..4
		o.alo, o.anum = -2, 7
		for k, c := range []float64{2, -24, -35, 80, -30, 8, -1} {
			o.adv[k] = c / (60 * h)
		}
		// r = 4: -σ/(256 h) δ^8
		o.ko = -sigma / (256 * h)
		return o
	}
	o.a1, o.a2 = 8/(12*h), -1/(12*h)
	h2 := 12 * h * h
	o.b0, o.b1, o.b2 = -30/h2, 16/h2, -1/h2
	// offsets -1..3
	o.alo, o.anum = -1, 5
	for k, c := range []float64{-3, -10, 18, -6, 1} {
		o.adv[k] = c / (12 * h)
	}
	// r = 3: σ/(64 h) δ^6
	o.ko = sigma / (64 * h)
	return o
}

// Ghosts returns the number of ghost cells the stencils of order need.
func Ghosts(order int) int {
	if order == 6 {
		return 4
	}
	return 3
}

// d1: centred first derivative.
func (o *fd) d1(f []float64, p, s int) float64 {
	v := o.a1*(f[p+s]-f[p-s]) + o.a2*(f[p+2*s]-f[p-2*s])
	if o.six {
		v += o.a3 * (f[p+3*s] - f[p-3*s])
	}
	return v
}

// d2: centred second derivative.
func (o *fd) d2(f []float64, p, s int) float64 {
	v := o.b0*f[p] + o.b1*(f[p+s]+f[p-s]) + o.b2*(f[p+2*s]+f[p-2*s])
	if o.six {
		v += o.b3 * (f[p+3*s] + f[p-3*s])
	}
	return v
}

// dm: mixed second derivative ∂_s ∂_t.
func (o *fd) dm(f []float64, p, s, t int) float64 {
	v := o.a1*(o.d1(f, p+t, s)-o.d1(f, p-t, s)) + o.a2*(o.d1(f, p+2*t, s)-o.d1(f, p-2*t, s))
	if o.six {
		v += o.a3 * (o.d1(f, p+3*t, s) - o.d1(f, p-3*t, s))
	}
	return v
}

// advect: lopsided (upwind) first derivative times b.
func (o *fd) advect(f []float64, p, s int, b float64) float64 {
	var v float64
	if b >= 0 {
		q := p + o.alo*s
		for k := 0; k < o.anum; k++ {
			v += o.adv[k] * f[q+k*s]
		}
		return b * v
	}
	q := p - o.alo*s
	for k := 0; k < o.anum; k++ {
		v -= o.adv[k] * f[q-k*s]
	}
	return b * v
}

// diss: Kreiss-Oliger dissipation in one direction.
func (o *fd) diss(f []float64, p, s int) float64 {
	if o.six {
		return o.ko * (f[p-4*s] - 8*f[p-3*s] + 28*f[p-2*s] - 56*f[p-s] + 70*f[p] -
			56*f[p+s] + 28*f[p+2*s] - 8*f[p+3*s] + f[p+4*s])
	}
	return o.ko * (f[p-3*s] - 6*f[p-2*s] + 15*f[p-s] - 20*f[p] + 15*f[p+s] - 6*f[p+2*s] + f[p+3*s])
}

// bssnRHS evaluates the right hand side of the BSSN variables in the
// interior of the level. If ham != nil, the Hamiltonian constraint is
// computed there instead (r is then ignored). src are the matter sources
// (nil in vacuum).
func bssnRHS(lv *grid.Level, par *Params, u, r grid.State, ham []float64, src *Sources) {
	bssnRHSw(lv, par, u, r, ham, src, nil)
}

// bssnRHSw: with w != nil, Ψ₄ is computed instead (r and ham are ignored).
func bssnRHSw(lv *grid.Level, par *Params, u, r grid.State, ham []float64, src *Sources, w *psi4Out) {
	n0, n1, n2 := lv.N[0], lv.N[1], lv.N[2]
	nlines := n1 * n2
	grid.ParallelFor(nlines, 1, func(_, lo, hi int) {
		for line := lo; line < hi; line++ {
			j := line % n1
			k := line / n1
			p0 := lv.Idx(0, j, k)
			bssnLine(lv, par, u, r, ham, src, w, p0, n0)
		}
	})
}

// bssnLine evaluates the right hand side along one x-line of n points
// starting at storage index p0.
func bssnLine(lv *grid.Level, par *Params, u, r grid.State, ham []float64, src *Sources, w *psi4Out, p0, n int) {
	h := lv.H
	st := [3]int{1, lv.NT[0], lv.NT[0] * lv.NT[1]}
	o := newFD(par.Order, h, par.Diss)
	nv := iBetaz + 1 // BSSN variables (matter variables follow)
	if par.BDriver {
		nv = nVarMax
	}

	uchi := u[iChi]
	uK := u[iK]
	ua := u[iAlpha]
	var ug, uA [6][]float64
	for c := 0; c < 6; c++ {
		ug[c] = u[iGxx+c]
		uA[c] = u[iAxx+c]
	}
	var ub, uG, uB [3][]float64
	for c := 0; c < 3; c++ {
		ub[c] = u[iBetax+c]
		uG[c] = u[iGamx+c]
		if par.BDriver {
			uB[c] = u[iBx+c]
		}
	}

	// pairs (k,l) of the 6 independent second derivatives
	pk := [6][2]int{{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}}

	// second derivatives of a field in all 6 combinations
	second := func(f []float64, p int, out *[3][3]float64) {
		for _, kl := range pk {
			k, l := kl[0], kl[1]
			var v float64
			if k == l {
				v = o.d2(f, p, st[k])
			} else {
				v = o.dm(f, p, st[k], st[l])
			}
			out[k][l] = v
			out[l][k] = v
		}
	}

	for i := 0; i < n; i++ {
		p := p0 + i

		// ------------------------------------------------------------
		// load variables
		chi := uchi[p]
		chiD := math.Max(chi, par.ChiFloor)
		K := uK[p]
		alpha := ua[p]
		var gd, Ad [3][3]float64
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				c := sym6[a][b]
				gd[a][b] = ug[c][p]
				gd[b][a] = gd[a][b]
				Ad[a][b] = uA[c][p]
				Ad[b][a] = Ad[a][b]
			}
		}
		var beta, Gam [3]float64
		for a := 0; a < 3; a++ {
			beta[a] = ub[a][p]
			Gam[a] = uG[a][p]
		}
		// matter: ρ_ADM, S_i, S_ij (physical, lower indices), eq. 2.28
		var mRho float64
		var mS [3]float64
		var mSij [3][3]float64
		if src != nil {
			mRho = src.Rho[p]
			for a := 0; a < 3; a++ {
				mS[a] = src.S[a][p]
				for b := a; b < 3; b++ {
					mSij[a][b] = src.Sij[sym6[a][b]][p]
					mSij[b][a] = mSij[a][b]
				}
			}
		}

		// ------------------------------------------------------------
		// derivatives
		var dchi, dalpha, dK [3]float64
		var ddchi, ddalpha [3][3]float64
		var dg [3][3][3]float64     // dg[k][i][j] = ∂_k γ̃_ij
		var ddg [3][3][3][3]float64 // ddg[i][j][k][l] = ∂_k∂_l γ̃_ij
		var db [3][3]float64        // db[k][i] = ∂_k β^i
		var ddb [3][3][3]float64    // ddb[i][k][l] = ∂_k∂_l β^i
		var dG [3][3]float64        // dG[k][i] = ∂_k Γ̃^i
		for k := 0; k < 3; k++ {
			s := st[k]
			dchi[k] = o.d1(uchi, p, s)
			dalpha[k] = o.d1(ua, p, s)
			dK[k] = o.d1(uK, p, s)
			for a := 0; a < 3; a++ {
				db[k][a] = o.d1(ub[a], p, s)
				dG[k][a] = o.d1(uG[a], p, s)
			}
			for c := 0; c < 6; c++ {
				a, b := pk[c][0], pk[c][1]
				v := o.d1(ug[c], p, s)
				dg[k][a][b] = v
				dg[k][b][a] = v
			}
		}
		second(uchi, p, &ddchi)
		second(ua, p, &ddalpha)
		for a := 0; a < 3; a++ {
			second(ub[a], p, &ddb[a])
		}
		for c := 0; c < 6; c++ {
			a, b := pk[c][0], pk[c][1]
			second(ug[c], p, &ddg[a][b])
			ddg[b][a] = ddg[a][b]
		}

		// ------------------------------------------------------------
		// inverse conformal metric
		det := gd[0][0]*(gd[1][1]*gd[2][2]-gd[1][2]*gd[1][2]) -
			gd[0][1]*(gd[0][1]*gd[2][2]-gd[1][2]*gd[0][2]) +
			gd[0][2]*(gd[0][1]*gd[1][2]-gd[1][1]*gd[0][2])
		idet := 1 / det
		var gu [3][3]float64
		gu[0][0] = (gd[1][1]*gd[2][2] - gd[1][2]*gd[1][2]) * idet
		gu[0][1] = (gd[0][2]*gd[1][2] - gd[0][1]*gd[2][2]) * idet
		gu[0][2] = (gd[0][1]*gd[1][2] - gd[0][2]*gd[1][1]) * idet
		gu[1][1] = (gd[0][0]*gd[2][2] - gd[0][2]*gd[0][2]) * idet
		gu[1][2] = (gd[0][1]*gd[0][2] - gd[0][0]*gd[1][2]) * idet
		gu[2][2] = (gd[0][0]*gd[1][1] - gd[0][1]*gd[0][1]) * idet
		gu[1][0], gu[2][0], gu[2][1] = gu[0][1], gu[0][2], gu[1][2]

		// Christoffel symbols: cl[l][i][j] = Γ̃_lij, cu[m][i][j] = Γ̃^m_ij
		var cl, cu [3][3][3]float64
		for l := 0; l < 3; l++ {
			for a := 0; a < 3; a++ {
				for b := a; b < 3; b++ {
					v := 0.5 * (dg[a][l][b] + dg[b][l][a] - dg[l][a][b])
					cl[l][a][b] = v
					cl[l][b][a] = v
				}
			}
		}
		for m := 0; m < 3; m++ {
			for a := 0; a < 3; a++ {
				for b := a; b < 3; b++ {
					v := gu[m][0]*cl[0][a][b] + gu[m][1]*cl[1][a][b] + gu[m][2]*cl[2][a][b]
					cu[m][a][b] = v
					cu[m][b][a] = v
				}
			}
		}
		// Γ̃^i computed from the metric (used where Γ̃ is not differentiated)
		var Gd [3]float64
		for m := 0; m < 3; m++ {
			var s float64
			for a := 0; a < 3; a++ {
				for b := 0; b < 3; b++ {
					s += gu[a][b] * cu[m][a][b]
				}
			}
			Gd[m] = s
		}

		// ------------------------------------------------------------
		// Ricci tensor R_ij = R̃_ij + R^χ_ij
		var cdchi [3][3]float64 // D̃_iD̃_jχ
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				v := ddchi[a][b] - cu[0][a][b]*dchi[0] - cu[1][a][b]*dchi[1] - cu[2][a][b]*dchi[2]
				cdchi[a][b] = v
				cdchi[b][a] = v
			}
		}
		var lapchi, dchi2 float64
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				lapchi += gu[a][b] * cdchi[a][b]
				dchi2 += gu[a][b] * dchi[a] * dchi[b]
			}
		}
		oo2chi := 0.5 / chiD
		oo4chi2 := 0.25 / (chiD * chiD)

		var R [3][3]float64
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				var r1, r2, r3, r4 float64
				for l := 0; l < 3; l++ {
					for m := 0; m < 3; m++ {
						r1 += gu[l][m] * ddg[a][b][l][m]
					}
				}
				for k := 0; k < 3; k++ {
					r2 += gd[k][a]*dG[b][k] + gd[k][b]*dG[a][k]
					r3 += Gd[k] * (cl[a][b][k] + cl[b][a][k])
				}
				for l := 0; l < 3; l++ {
					for m := 0; m < 3; m++ {
						var s float64
						for k := 0; k < 3; k++ {
							s += cu[k][l][a]*cl[b][k][m] + cu[k][l][b]*cl[a][k][m] + cu[k][a][m]*cl[k][l][b]
						}
						r4 += gu[l][m] * s
					}
				}
				rt := -0.5*r1 + 0.5*r2 + 0.5*r3 + r4
				rchi := oo2chi*(cdchi[a][b]+gd[a][b]*lapchi) -
					oo4chi2*(dchi[a]*dchi[b]+3*gd[a][b]*dchi2)
				R[a][b] = rt + rchi
				R[b][a] = R[a][b]
			}
		}

		// ------------------------------------------------------------
		// A_ij with raised indices
		var Aud, Au [3][3]float64 // Aud[i][j] = A^i_j, Au = A^ij
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				Aud[a][b] = gu[a][0]*Ad[0][b] + gu[a][1]*Ad[1][b] + gu[a][2]*Ad[2][b]
			}
		}
		var AA float64
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				v := Aud[a][0]*gu[0][b] + Aud[a][1]*gu[1][b] + Aud[a][2]*gu[2][b]
				Au[a][b] = v
				Au[b][a] = v
			}
		}
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				AA += Ad[a][b] * Au[a][b]
			}
		}

		if w != nil {
			var dA [3][3][3]float64 // dA[k][i][j] = ∂_k Ã_ij
			for k := 0; k < 3; k++ {
				for c := 0; c < 6; c++ {
					a, b := pk[c][0], pk[c][1]
					v := o.d1(uA[c], p, st[k])
					dA[k][a][b] = v
					dA[k][b][a] = v
				}
			}
			g, E, B := ebPoint(chi, K, &gd, &Ad, &gu, &R, &dchi, &dK, &dg, &dA, &cu)
			if w.eb != nil {
				for c := 0; c < 6; c++ {
					a, b := pk[c][0], pk[c][1]
					w.eb[c][p], w.eb[6+c][p], w.eb[12+c][p] = E[a][b], B[a][b], g[a][b]
				}
			} else {
				w.re[p], w.im[p] = psi4Tetrad(w.coord(lv, p), &g, &E, &B)
			}
			continue
		}
		if ham != nil {
			var trR float64
			for a := 0; a < 3; a++ {
				for b := 0; b < 3; b++ {
					trR += gu[a][b] * R[a][b]
				}
			}
			ham[p] = chi*trR + 2.0/3.0*K*K - AA - 16*math.Pi*mRho
			continue
		}

		// ------------------------------------------------------------
		// D_iD_jα with the physical metric
		var dadchi float64
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				dadchi += gu[a][b] * dalpha[a] * dchi[b]
			}
		}
		var DDa [3][3]float64
		var trDDa float64
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				v := ddalpha[a][b] - cu[0][a][b]*dalpha[0] - cu[1][a][b]*dalpha[1] - cu[2][a][b]*dalpha[2] +
					oo2chi*(dalpha[a]*dchi[b]+dalpha[b]*dchi[a]-gd[a][b]*dadchi)
				DDa[a][b] = v
				DDa[b][a] = v
			}
		}
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				trDDa += gu[a][b] * DDa[a][b]
			}
		}
		trDDa *= chi // D^iD_iα

		divb := db[0][0] + db[1][1] + db[2][2]

		// trace-free part of (-D_iD_jα + α R_ij)
		var X [3][3]float64
		var trX float64
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				X[a][b] = -DDa[a][b] + alpha*(R[a][b]-8*math.Pi*mSij[a][b])
				trX += gu[a][b] * X[a][b]
			}
		}

		// advection and dissipation of all variables
		var advd [nVarMax]float64
		for v := 0; v < nv; v++ {
			f := u[v]
			var s, q float64
			for k := 0; k < 3; k++ {
				s += o.advect(f, p, st[k], beta[k])
				q += o.diss(f, p, st[k])
			}
			advd[v] = s
			r[v][p] = q // dissipation, other terms are added below
		}
		advGauge := 1.0
		if !par.ShiftAdv {
			advGauge = 0
		}
		advLapse := 1.0
		if !par.LapseAdv {
			advLapse = 0
		}

		// χ
		r[iChi][p] += advd[iChi] + 2.0/3.0*chi*(alpha*K-divb)

		// γ̃_ij and Ã_ij
		for a := 0; a < 3; a++ {
			for b := a; b < 3; b++ {
				c := sym6[a][b]
				var lg, lA, AAab float64
				for k := 0; k < 3; k++ {
					lg += gd[a][k]*db[b][k] + gd[b][k]*db[a][k]
					lA += Ad[a][k]*db[b][k] + Ad[b][k]*db[a][k]
					AAab += Ad[a][k] * Aud[k][b]
				}
				r[iGxx+c][p] += advd[iGxx+c] - 2*alpha*Ad[a][b] + lg - 2.0/3.0*gd[a][b]*divb
				r[iAxx+c][p] += advd[iAxx+c] + chi*(X[a][b]-gd[a][b]*trX/3) +
					alpha*(K*Ad[a][b]-2*AAab) + lA - 2.0/3.0*Ad[a][b]*divb
			}
		}

		// K
		var trS float64 // S = γ^ij S_ij
		for a := 0; a < 3; a++ {
			for b := 0; b < 3; b++ {
				trS += gu[a][b] * mSij[a][b]
			}
		}
		trS *= chi
		r[iK][p] += advd[iK] - trDDa + alpha*(AA+K*K/3) + 4*math.Pi*alpha*(mRho+trS)

		// Γ̃^i
		var rhsG [3]float64
		for a := 0; a < 3; a++ {
			var s float64
			for j := 0; j < 3; j++ {
				for k := 0; k < 3; k++ {
					s += gu[j][k]*ddb[a][j][k] + gu[a][j]*ddb[k][j][k]/3 + 2*alpha*cu[a][j][k]*Au[j][k]
				}
				s += -Gd[j]*db[j][a] - 2*Au[a][j]*dalpha[j] -
					alpha*(6*oo2chi*Au[a][j]*dchi[j]+4.0/3.0*gu[a][j]*dK[j]+16*math.Pi*gu[a][j]*mS[j])
			}
			s += 2.0 / 3.0 * Gd[a] * divb
			rhsG[a] = s + advd[iGamx+a]
			r[iGamx+a][p] += rhsG[a]
		}

		// lapse: 1+log
		r[iAlpha][p] += advLapse*advd[iAlpha] - 2*alpha*K

		// shift: Gamma-driver. With advection this is the form of [52]:
		//   ∂_0 β^i = μ_S B^i,  ∂_0 B^i = ∂_0 Γ̃^i - η B^i,  ∂_0 = ∂_t - β^j∂_j
		for a := 0; a < 3; a++ {
			if par.BDriver {
				r[iBetax+a][p] += advGauge*advd[iBetax+a] + par.MuS*u[iBx+a][p]
				r[iBx+a][p] += advGauge*(advd[iBx+a]-advd[iGamx+a]) + rhsG[a] - par.Eta*u[iBx+a][p]
			} else {
				r[iBetax+a][p] += advGauge*advd[iBetax+a] + par.MuS*Gam[a] - par.Eta*beta[a]
			}
		}
	}
}

// enforceAlgebraic sets det γ̃ = 1, tr Ã = 0 and χ >= floor on all cells.
func enforceAlgebraic(lv *grid.Level, par *Params, u grid.State) {
	np := lv.NPts()
	grid.ParallelFor(np, 4096, func(_, lo, hi int) {
		for p := lo; p < hi; p++ {
			gxx, gxy, gxz := u[iGxx][p], u[iGxy][p], u[iGxz][p]
			gyy, gyz, gzz := u[iGyy][p], u[iGyz][p], u[iGzz][p]
			det := gxx*(gyy*gzz-gyz*gyz) - gxy*(gxy*gzz-gyz*gxz) + gxz*(gxy*gyz-gyy*gxz)
			if det <= 0 {
				continue
			}
			s := math.Cbrt(1 / det)
			gxx, gxy, gxz, gyy, gyz, gzz = s*gxx, s*gxy, s*gxz, s*gyy, s*gyz, s*gzz
			u[iGxx][p], u[iGxy][p], u[iGxz][p] = gxx, gxy, gxz
			u[iGyy][p], u[iGyz][p], u[iGzz][p] = gyy, gyz, gzz
			// inverse with det = 1
			ixx := gyy*gzz - gyz*gyz
			ixy := gxz*gyz - gxy*gzz
			ixz := gxy*gyz - gxz*gyy
			iyy := gxx*gzz - gxz*gxz
			iyz := gxy*gxz - gxx*gyz
			izz := gxx*gyy - gxy*gxy
			Axx, Axy, Axz := u[iAxx][p], u[iAxy][p], u[iAxz][p]
			Ayy, Ayz, Azz := u[iAyy][p], u[iAyz][p], u[iAzz][p]
			tr := (ixx*Axx + iyy*Ayy + izz*Azz + 2*(ixy*Axy+ixz*Axz+iyz*Ayz)) / 3
			u[iAxx][p] = Axx - tr*gxx
			u[iAxy][p] = Axy - tr*gxy
			u[iAxz][p] = Axz - tr*gxz
			u[iAyy][p] = Ayy - tr*gyy
			u[iAyz][p] = Ayz - tr*gyz
			u[iAzz][p] = Azz - tr*gzz
			if u[iChi][p] < par.ChiFloor {
				u[iChi][p] = par.ChiFloor
			}
		}
	})
}

// sommerfeldRHS evaluates the radiative boundary condition
//
//	∂_t f = -v (x^i/r) ∂_i f - v (f - f0)/r
//
// on the outer ghost cells of the coarsest level (all non-symmetry faces).
func sommerfeldRHS(lv *grid.Level, u, r grid.State, nv int) {
	g := lv.G
	n := lv.N
	h := lv.H
	st := [3]int{1, lv.NT[0], lv.NT[0] * lv.NT[1]}
	lo := [3]int{-g, -g, -g}
	for d := 0; d < 3; d++ {
		if lv.Sym[d] {
			lo[d] = 0
		}
	}
	nk := n[2] + g - lo[2]
	grid.ParallelFor(nk, 1, func(_, k0, k1 int) {
		for kk := k0; kk < k1; kk++ {
			k := lo[2] + kk
			for j := lo[1]; j < n[1]+g; j++ {
				for i := lo[0]; i < n[0]+g; i++ {
					ijk := [3]int{i, j, k}
					outer := false
					for d := 0; d < 3; d++ {
						if ijk[d] >= n[d] || ijk[d] < 0 {
							outer = true
						}
					}
					if !outer {
						continue
					}
					p := lv.Idx(i, j, k)
					var x [3]float64
					for d := 0; d < 3; d++ {
						x[d] = lv.Coord(d, ijk[d])
					}
					rr := math.Sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
					for v := 0; v < nv; v++ {
						f := u[v]
						var xdf float64
						for d := 0; d < 3; d++ {
							s := st[d]
							var df float64
							switch {
							case ijk[d] >= n[d]:
								df = (3*f[p] - 4*f[p-s] + f[p-2*s]) / (2 * h)
							case ijk[d] < 0:
								df = (-3*f[p] + 4*f[p+s] - f[p+2*s]) / (2 * h)
							default:
								df = (f[p+s] - f[p-s]) / (2 * h)
							}
							xdf += x[d] * df
						}
						vel := 1.0
						if v == iAlpha {
							vel = math.Sqrt(2 * f[p])
						}
						r[v][p] = -vel * (xdf + f[p] - farValue[v]) / rr
					}
				}
			}
		}
	})
}
