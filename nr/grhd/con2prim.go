package grhd

import "math"

// prim are the primitive variables at a point.
type prim struct {
	rho, eps, p float64
	v           [3]float64 // v^i
}

// cons computes the densitized conserved variables (eq. 2.21, 2.22) of w.
func (e EoS) cons(w *prim, m *adm) (q [5]float64) {
	vd := lower(&m.g, &w.v)
	v2 := vd[0]*w.v[0] + vd[1]*w.v[1] + vd[2]*w.v[2]
	W2 := 1 / (1 - v2)
	W := math.Sqrt(W2)
	rhohW2 := w.rho * (1 + w.eps + w.p/w.rho) * W2
	q[0] = m.sqrtg * w.rho * W
	for a := 0; a < 3; a++ {
		q[1+a] = m.sqrtg * rhohW2 * vd[a]
	}
	q[4] = m.sqrtg*(rhohW2-w.p) - q[0]
	return q
}

// con2prim recovers the primitive variables from the densitized conserved
// variables q (sec. 2.3.1). w holds the previous values (initial guess)
// on entry. It returns false if no physical solution was found.
func (e EoS) con2prim(q *[5]float64, m *adm, w *prim) bool {
	oos := 1 / m.sqrtg
	D, tau := q[0]*oos, q[4]*oos
	var Sd [3]float64
	for a := 0; a < 3; a++ {
		Sd[a] = q[1+a] * oos
	}
	Su := [3]float64{
		m.gu[0]*Sd[0] + m.gu[1]*Sd[1] + m.gu[2]*Sd[2],
		m.gu[1]*Sd[0] + m.gu[3]*Sd[1] + m.gu[4]*Sd[2],
		m.gu[2]*Sd[0] + m.gu[4]*Sd[1] + m.gu[5]*Sd[2],
	}
	S2 := Su[0]*Sd[0] + Su[1]*Sd[1] + Su[2]*Sd[2]
	if !(D > 0) || math.IsNaN(S2) {
		return false
	}

	var rho, eps, p, h, W float64
	if e.Dust {
		// analytic: h = 1, W = sqrt(1 + S²/D²)
		W = math.Sqrt(1 + S2/(D*D))
		rho, h = D/W, 1
	} else if e.Ideal {
		// Newton-Raphson for f(p) = p - P(ρ(p), ε(p)) (eqs. 2.37-2.41)
		pmin := math.Max(0, math.Sqrt(S2)-tau-D) + 1e-30
		p = math.Max(w.p, pmin*(1+1e-12))
		ok := false
		for it := 0; it < 100; it++ {
			Q := tau + D + p
			r := Q*Q - S2
			if r <= 0 {
				return false
			}
			sq := math.Sqrt(r)
			W = Q / sq
			rho = D / W
			eps = (sq - p*W - D) / D
			f := p - (e.Gamma-1)*rho*eps
			drho := D * S2 / (Q * Q * sq)
			deps := p * S2 / (D * r * sq)
			df := 1 - (e.Gamma-1)*eps*drho - (e.Gamma-1)*rho*deps
			pn := p - f/df
			if pn < pmin {
				pn = 0.5 * (p + pmin)
			}
			if math.Abs(pn-p) <= 1e-12*p+1e-30 {
				p = pn
				ok = true
				break
			}
			p = pn
		}
		if !ok {
			return false
		}
		Q := tau + D + p
		sq := math.Sqrt(Q*Q - S2)
		W = Q / sq
		rho = D / W
		eps = math.Max((sq-p*W-D)/D, 0)
		h = 1 + eps + p/rho
	} else {
		// Newton-Raphson for g(ρ) = W(ρ) ρ - D (eqs. 2.42-2.45)
		rho = w.rho
		if !(rho > 0 && rho <= D) {
			rho = D
		}
		ok := false
		for it := 0; it < 100; it++ {
			p, eps = e.Cold(rho)
			h = 1 + eps + p/rho
			W = math.Sqrt(1 + S2/(D*D*h*h))
			g := W*rho - D
			dh := e.Gamma * p / (rho * rho)
			dg := W - rho*S2*dh/(W*D*D*h*h*h)
			rn := rho - g/dg
			if rn <= 0 {
				rn = 0.5 * rho
			}
			if math.Abs(rn-rho) <= 1e-13*rho {
				rho = rn
				ok = true
				break
			}
			rho = rn
		}
		if !ok {
			return false
		}
		p, eps = e.Cold(rho)
		h = 1 + eps + p/rho
		W = math.Sqrt(1 + S2/(D*D*h*h))
	}
	// v^i = S^i/(ρ h W²)
	f := 1 / (rho * h * W * W)
	w.rho, w.eps, w.p = rho, eps, p
	for a := 0; a < 3; a++ {
		w.v[a] = Su[a] * f
	}
	return true
}
