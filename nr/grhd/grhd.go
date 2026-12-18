package grhd

import (
	"fmt"
	"math"
	"sync"

	"github.com/marcusthierfelder/evolve/nr/bssn"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Indices of the evolved (conserved, densitized) variables.
const (
	iD = iota
	iSx
	iSy
	iSz
	iTau
	nVar
)

var varNames = [nVar]string{"grhd_D", "grhd_Sx", "grhd_Sy", "grhd_Sz", "grhd_Tau"}

// Derived fields (primitive variables).
const (
	aRho = iota
	aEps
	aP
	aVx
	aVy
	aVz
	nAux
)

var auxNames = [nAux]string{"grhd_rho", "grhd_eps", "grhd_p", "grhd_vx", "grhd_vy", "grhd_vz"}

// Flux is the approximate Riemann solver.
type Flux int

const (
	HLLE Flux = iota
	LLF
)

// ParseFlux parses "hlle" | "llf".
func ParseFlux(s string) (Flux, error) {
	switch s {
	case "hlle":
		return HLLE, nil
	case "llf":
		return LLF, nil
	}
	return 0, fmt.Errorf("unknown flux %q (hlle | llf)", s)
}

// Params of the hydrodynamics.
type Params struct {
	EoS   EoS
	Recon Recon
	Flux  Flux
	// atmosphere (ch. 4.5): ρ_atm = Fatm ρ_max, points with ρ < Fthr ρ_atm
	// are set to atmosphere
	Fatm, Fthr float64
	RhoMax     float64
	// ExcisionChi > 0: matter at points with χ < ExcisionChi (deep inside
	// the horizon of a black hole) is set to atmosphere, so that it
	// vanishes into the puncture (ch. 6)
	ExcisionChi float64
}

// System is the GRHD matter model (implements bssn.Matter).
type System struct {
	Par    Params
	rhoAtm float64

	mu     sync.Mutex
	levels map[*grid.Level]*levelData
}

// levelData holds the primitives and sources of a level (all points).
type levelData struct {
	w   [nAux][]float64
	src *bssn.Sources
}

// New returns the GRHD system.
func New(par Params) *System {
	return &System{Par: par, rhoAtm: par.Fatm * par.RhoMax, levels: map[*grid.Level]*levelData{}}
}

// Name of the EoS.
func (e EoS) Name() string {
	switch {
	case e.Dust:
		return "dust"
	case e.Ideal:
		return "ideal"
	}
	return "poly"
}

func (s *System) data(lv *grid.Level) *levelData {
	s.mu.Lock()
	defer s.mu.Unlock()
	d := s.levels[lv]
	if d == nil {
		np := lv.NPts()
		d = &levelData{src: bssn.NewSources(np)}
		for a := range d.w {
			d.w[a] = make([]float64, np)
		}
		s.levels[lv] = d
	}
	return d
}

func (s *System) NVar() int            { return nVar }
func (s *System) VarName(v int) string { return varNames[v] }
func (s *System) NAux() int            { return nAux }
func (s *System) AuxName(a int) string { return auxNames[a] }
func (s *System) Parity(v, d int) float64 {
	if v >= iSx && v <= iSz && v-iSx == d {
		return -1
	}
	return 1
}

// atmosphere returns the atmosphere state.
func (s *System) atmosphere() prim {
	p, eps := s.Par.EoS.Cold(s.rhoAtm)
	return prim{rho: s.rhoAtm, eps: eps, p: p}
}

// c2p recovers the primitive variables on all points of the level and
// resets unphysical or too dilute points to the atmosphere.
func (s *System) c2p(lv *grid.Level, metric, m grid.State, d *levelData) {
	eos := s.Par.EoS
	atm := s.atmosphere()
	rhoThr := s.Par.Fthr * s.rhoAtm
	grid.ParallelFor(lv.NPts(), 2048, func(_, lo, hi int) {
		for p := lo; p < hi; p++ {
			g := admAt(metric, p)
			var q [5]float64
			for v := 0; v < nVar; v++ {
				q[v] = m[v][p]
			}
			w := prim{rho: d.w[aRho][p], eps: d.w[aEps][p], p: d.w[aP][p]}
			ok := eos.con2prim(&q, &g, &w)
			excise := s.Par.ExcisionChi > 0 && metric[bssn.IChi][p] < s.Par.ExcisionChi
			if !ok || excise || w.rho < rhoThr || math.IsNaN(w.rho) {
				w = atm
				q = eos.cons(&w, &g)
				for v := 0; v < nVar; v++ {
					m[v][p] = q[v]
				}
			} else if !eos.Ideal {
				// polytrope: τ is not independent
				m[iTau][p] = eos.cons(&w, &g)[4]
			}
			d.w[aRho][p], d.w[aEps][p], d.w[aP][p] = w.rho, w.eps, w.p
			d.w[aVx][p], d.w[aVy][p], d.w[aVz][p] = w.v[0], w.v[1], w.v[2]
		}
	})
}

// Prepare recovers the primitives and computes the ADM sources (eq. 2.28).
func (s *System) Prepare(lv *grid.Level, metric, m grid.State) *bssn.Sources {
	d := s.data(lv)
	s.c2p(lv, metric, m, d)
	src := d.src
	grid.ParallelFor(lv.NPts(), 2048, func(_, lo, hi int) {
		for p := lo; p < hi; p++ {
			g := admAt(metric, p)
			rho, eps, pr := d.w[aRho][p], d.w[aEps][p], d.w[aP][p]
			vu := [3]float64{d.w[aVx][p], d.w[aVy][p], d.w[aVz][p]}
			vd := lower(&g.g, &vu)
			W2 := 1 / (1 - (vd[0]*vu[0] + vd[1]*vu[1] + vd[2]*vu[2]))
			rhohW2 := (rho + rho*eps + pr) * W2
			src.Rho[p] = rhohW2 - pr
			for a := 0; a < 3; a++ {
				src.S[a][p] = rhohW2 * vd[a]
			}
			for a := 0; a < 3; a++ {
				for b := a; b < 3; b++ {
					c := bssn.Sym6[a][b]
					src.Sij[c][p] = rhohW2*vd[a]*vd[b] + pr*g.g[c]
				}
			}
		}
	})
	return src
}

// PostStep resets unphysical points to the atmosphere.
func (s *System) PostStep(lv *grid.Level, metric, m grid.State) {
	s.c2p(lv, metric, m, s.data(lv))
}

// Analyse copies the primitives into aux.
func (s *System) Analyse(lv *grid.Level, metric, m, aux grid.State) {
	d := s.data(lv)
	for a := 0; a < nAux; a++ {
		copy(aux[a], d.w[a])
	}
}

// RHS evaluates flux differences and source terms (eq. 2.20) on the
// interior; the matter fields are not evolved in the ghosts (atmosphere at
// the outer boundary).
func (s *System) RHS(lv *grid.Level, metric, m, r grid.State, outer bool) {
	d := s.data(lv)
	for v := 0; v < nVar; v++ {
		clear(r[v])
	}
	for dir := 0; dir < 3; dir++ {
		s.fluxes(lv, metric, d, r, dir)
	}
	s.sources(lv, metric, d, r)
}

// interp4 interpolates to the midpoint of f[i] and f[i+1].
func interp4(f []float64, i int) float64 {
	return (-f[i-1] + 9*f[i] + 9*f[i+1] - f[i+2]) / 16
}

// fluxes adds -∂_dir f^(dir) to r on the interior, line by line.
func (s *System) fluxes(lv *grid.Level, metric grid.State, d *levelData, r grid.State, dir int) {
	e1, e2 := (dir+1)%3, (dir+2)%3
	n, g := lv.N[dir], lv.G
	L := n + 2*g
	st := [3]int{1, lv.NT[0], lv.NT[0] * lv.NT[1]}
	stride := st[dir]
	nlines := lv.N[e1] * lv.N[e2]
	ooh := 1 / lv.H
	eos := s.Par.EoS
	rec := s.Par.Recon

	// gathered fields: ρ, ε, v^x,v^y,v^z, χ, γ̃ (6), α, β^dir
	const (
		fRho = iota
		fEps
		fVx
		fChi = fVx + 3
		fGt  = fChi + 1
		fA   = fGt + 6
		fB   = fA + 1
		nF   = fB + 1
	)
	srcIdx := [nF][]float64{}
	srcIdx[fRho], srcIdx[fEps] = d.w[aRho], d.w[aEps]
	for a := 0; a < 3; a++ {
		srcIdx[fVx+a] = d.w[aVx+a]
	}
	srcIdx[fChi] = metric[bssn.IChi]
	for c := 0; c < 6; c++ {
		srcIdx[fGt+c] = metric[bssn.IGxx+c]
	}
	srcIdx[fA] = metric[bssn.IAlpha]
	srcIdx[fB] = metric[bssn.IBetax+dir]
	nrec := 5 // reconstructed primitives: ρ, ε, v^i

	grid.ParallelFor(nlines, 4, func(_, lo, hi int) {
		buf := make([]float64, (nF+2*nrec)*L+nVar*(n+1))
		var f [nF][]float64
		for k := range f {
			f[k] = buf[k*L : (k+1)*L]
		}
		var wm, wp [5][]float64
		off := nF * L
		for k := 0; k < nrec; k++ {
			wm[k] = buf[off : off+L]
			wp[k] = buf[off+L : off+2*L]
			off += 2 * L
		}
		var F [nVar][]float64
		for v := range F {
			F[v] = buf[off : off+n+1]
			off += n + 1
		}

		for line := lo; line < hi; line++ {
			var ijk [3]int
			ijk[e1] = line % lv.N[e1]
			ijk[e2] = line / lv.N[e1]
			ijk[dir] = -g
			p0 := lv.Idx(ijk[0], ijk[1], ijk[2])
			for k := 0; k < nF; k++ {
				sk, fk := srcIdx[k], f[k]
				for i := 0; i < L; i++ {
					fk[i] = sk[p0+i*stride]
				}
			}
			// reconstruct cells -1..n (array index g-1..g+n)
			for k := 0; k < nrec; k++ {
				reconstruct(rec, f[k], wm[k], wp[k], g-1, g+n+1)
			}
			// faces i+1/2, i = -1..n-1
			for fi := 0; fi <= n; fi++ {
				i := g - 1 + fi // left cell (array index)
				var gt [6]float64
				for c := 0; c < 6; c++ {
					gt[c] = interp4(f[fGt+c], i)
				}
				chi := math.Max(interp4(f[fChi], i), 1e-10)
				met := admFrom(chi, &gt)
				alpha := interp4(f[fA], i)
				beta := interp4(f[fB], i)

				var qs, fs [2][5]float64
				var lmax, lmin [2]float64
				for side := 0; side < 2; side++ {
					var w prim
					var ws [5]float64
					if side == 0 {
						for k := range ws {
							ws[k] = wp[k][i]
						}
					} else {
						for k := range ws {
							ws[k] = wm[k][i+1]
						}
					}
					w.rho = ws[0]
					if !(w.rho > 0) {
						w.rho = s.rhoAtm
					}
					if eos.Ideal {
						w.eps = math.Max(ws[1], 0)
						w.p = eos.Pressure(w.rho, w.eps)
					} else {
						w.p, w.eps = eos.Cold(w.rho)
					}
					w.v = [3]float64{ws[2], ws[3], ws[4]}
					vd := lower(&met.g, &w.v)
					v2 := vd[0]*w.v[0] + vd[1]*w.v[1] + vd[2]*w.v[2]
					if v2 >= 1-1e-10 {
						sc := math.Sqrt((1 - 1e-10) / v2)
						for a := 0; a < 3; a++ {
							w.v[a] *= sc
							vd[a] *= sc
						}
						v2 = 1 - 1e-10
					}
					q := eos.cons(&w, &met)
					vt := alpha*w.v[dir] - beta
					aps := alpha * met.sqrtg * w.p
					var fl [5]float64
					for v := 0; v < 5; v++ {
						fl[v] = q[v] * vt
					}
					fl[1+dir] += aps
					fl[4] += aps * w.v[dir]
					qs[side], fs[side] = q, fl

					// characteristic speeds (eqs. 2.29, 2.30)
					h := 1 + w.eps + w.p/w.rho
					cs2 := eos.Cs2(w.rho, w.p, h)
					gdd := met.gu[bssn.Sym6[dir][dir]]
					vx := w.v[dir]
					disc := cs2 * (1 - v2) * (gdd*(1-v2*cs2) - vx*vx*(1-cs2))
					sq := math.Sqrt(math.Max(disc, 0))
					fac := alpha / (1 - v2*cs2)
					lp := fac*(vx*(1-cs2)+sq) - beta
					lm := fac*(vx*(1-cs2)-sq) - beta
					l0 := alpha*vx - beta
					lmax[side] = math.Max(lp, math.Max(lm, l0))
					lmin[side] = math.Min(lp, math.Min(lm, l0))
				}
				ap := math.Max(0, math.Max(lmax[0], lmax[1]))
				am := math.Max(0, -math.Min(lmin[0], lmin[1]))
				if s.Par.Flux == LLF {
					a := math.Max(ap, am)
					for v := 0; v < nVar; v++ {
						F[v][fi] = 0.5 * (fs[0][v] + fs[1][v] - a*(qs[1][v]-qs[0][v]))
					}
				} else if ap+am > 0 {
					oo := 1 / (ap + am)
					for v := 0; v < nVar; v++ {
						F[v][fi] = (ap*fs[0][v] + am*fs[1][v] - ap*am*(qs[1][v]-qs[0][v])) * oo
					}
				} else {
					for v := 0; v < nVar; v++ {
						F[v][fi] = 0.5 * (fs[0][v] + fs[1][v])
					}
				}
			}
			// flux differences on the interior cells 0..n-1
			pi := p0 + g*stride
			for i := 0; i < n; i++ {
				for v := 0; v < nVar; v++ {
					r[v][pi] -= (F[v][i+1] - F[v][i]) * ooh
				}
				pi += stride
			}
		}
	})
}

// sources adds the geometric source terms (eq. 2.25 in 3+1 form):
//
//	s(S_k) = √γ (-E ∂_k α + S_i ∂_k β^i + α/2 S^ij ∂_k γ_ij)
//	s(τ)   = √γ (α S^ij K_ij - S^i ∂_i α)
func (s *System) sources(lv *grid.Level, metric grid.State, d *levelData, r grid.State) {
	n := lv.N
	st := [3]int{1, lv.NT[0], lv.NT[0] * lv.NT[1]}
	oo12h := 1 / (12 * lv.H)
	d1 := func(f []float64, p, s int) float64 {
		return (f[p-2*s] - 8*f[p-s] + 8*f[p+s] - f[p+2*s]) * oo12h
	}
	src := d.src
	grid.ParallelFor(n[1]*n[2], 4, func(_, lo, hi int) {
		for line := lo; line < hi; line++ {
			j, k := line%n[1], line/n[1]
			p := lv.Idx(0, j, k)
			for i := 0; i < n[0]; i, p = i+1, p+1 {
				chi := metric[bssn.IChi][p]
				var gt [6]float64
				for c := 0; c < 6; c++ {
					gt[c] = metric[bssn.IGxx+c][p]
				}
				g := admFrom(chi, &gt)
				alpha := metric[bssn.IAlpha][p]
				K := metric[bssn.IK][p]
				var Kij [6]float64
				for c := 0; c < 6; c++ {
					Kij[c] = (metric[bssn.IAxx+c][p] + gt[c]*K/3) / chi
				}
				var da [3]float64
				var db [3][3]float64 // db[k][i] = ∂_k β^i
				var dg [3][6]float64 // ∂_k γ_ij
				for kk := 0; kk < 3; kk++ {
					sk := st[kk]
					da[kk] = d1(metric[bssn.IAlpha], p, sk)
					for a := 0; a < 3; a++ {
						db[kk][a] = d1(metric[bssn.IBetax+a], p, sk)
					}
					dchi := d1(metric[bssn.IChi], p, sk)
					for c := 0; c < 6; c++ {
						dg[kk][c] = (d1(metric[bssn.IGxx+c], p, sk) - gt[c]*dchi/chi) / chi
					}
				}
				// matter
				E := src.Rho[p]
				Sd := [3]float64{src.S[0][p], src.S[1][p], src.S[2][p]}
				var Su [3]float64
				for a := 0; a < 3; a++ {
					for b := 0; b < 3; b++ {
						Su[a] += g.gu[bssn.Sym6[a][b]] * Sd[b]
					}
				}
				// S^ij = ρhW² v^i v^j + p γ^ij
				pr := d.w[aP][p]
				vu := [3]float64{d.w[aVx][p], d.w[aVy][p], d.w[aVz][p]}
				rhohW2 := E + pr
				var SU [6]float64
				for a := 0; a < 3; a++ {
					for b := a; b < 3; b++ {
						c := bssn.Sym6[a][b]
						SU[c] = rhohW2*vu[a]*vu[b] + pr*g.gu[c]
					}
				}
				// contraction with symmetric storage (off-diagonals twice)
				contr := func(A, B *[6]float64) float64 {
					return A[0]*B[0] + A[3]*B[3] + A[5]*B[5] + 2*(A[1]*B[1]+A[2]*B[2]+A[4]*B[4])
				}
				for kk := 0; kk < 3; kk++ {
					sS := -E*da[kk] + Sd[0]*db[kk][0] + Sd[1]*db[kk][1] + Sd[2]*db[kk][2] +
						0.5*alpha*contr(&SU, &dg[kk])
					r[iSx+kk][p] += g.sqrtg * sS
				}
				sT := alpha*contr(&SU, &Kij) - (Su[0]*da[0] + Su[1]*da[1] + Su[2]*da[2])
				r[iTau][p] += g.sqrtg * sT
			}
		}
	})
}

// Regrid shifts the stored primitives (initial guesses of con2prim) of a
// box that moved by shift cells (amr.Regridder); cells without old data
// keep their values.
func (s *System) Regrid(lv *grid.Level, shift [3]int) {
	s.mu.Lock()
	d := s.levels[lv]
	s.mu.Unlock()
	if d == nil {
		return
	}
	g := lv.G
	tmp := make([]float64, lv.NPts())
	for a := range d.w {
		w := d.w[a]
		copy(tmp, w)
		for k := -g; k < lv.N[2]+g; k++ {
			ko := k + shift[2]
			if ko < -g || ko >= lv.N[2]+g {
				continue
			}
			for j := -g; j < lv.N[1]+g; j++ {
				jo := j + shift[1]
				if jo < -g || jo >= lv.N[1]+g {
					continue
				}
				for i := -g; i < lv.N[0]+g; i++ {
					if io := i + shift[0]; io >= -g && io < lv.N[0]+g {
						w[lv.Idx(i, j, k)] = tmp[lv.Idx(io, jo, ko)]
					}
				}
			}
		}
	}
}

// DropBox forgets the data of a removed box (amr.Regridder).
func (s *System) DropBox(lv *grid.Level) {
	s.mu.Lock()
	delete(s.levels, lv)
	s.mu.Unlock()
}

// CheckpointData returns the stored primitives of a box (initial guesses
// of con2prim), amr.Checkpointer.
func (s *System) CheckpointData(lv *grid.Level) [][]float64 {
	d := s.data(lv)
	out := make([][]float64, len(d.w))
	for a := range d.w {
		out[a] = d.w[a]
	}
	return out
}

// RestoreData sets the stored primitives of a box (amr.Checkpointer).
func (s *System) RestoreData(lv *grid.Level, data [][]float64) {
	d := s.data(lv)
	for a := range d.w {
		if a < len(data) && len(data[a]) == len(d.w[a]) {
			copy(d.w[a], data[a])
		}
	}
}
