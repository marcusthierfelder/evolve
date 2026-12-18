package grhd

import (
	"fmt"
	"math"
)

// Recon is a reconstruction method (thesis ch. 4.1.1 and app. C).
type Recon int

const (
	MinMod Recon = iota // TVD, 2nd order
	MC2                 // monotonized central, 2nd order
	CENO3               // convex ENO, 3rd order
)

// ParseRecon parses "mm2" | "mc2" | "ceno3".
func ParseRecon(s string) (Recon, error) {
	switch s {
	case "mm2", "minmod":
		return MinMod, nil
	case "mc2":
		return MC2, nil
	case "ceno3":
		return CENO3, nil
	}
	return 0, fmt.Errorf("unknown reconstruction %q (mm2 | mc2 | ceno3)", s)
}

func minmod(a, b float64) float64 {
	if a*b <= 0 {
		return 0
	}
	if math.Abs(a) < math.Abs(b) {
		return a
	}
	return b
}

// mc2 slope with θ = 2
func mc2(dm, dp float64) float64 {
	if dm*dp <= 0 {
		return 0
	}
	s := math.Min(2*math.Abs(dm), math.Min(0.5*math.Abs(dm+dp), 2*math.Abs(dp)))
	if dp < 0 {
		return -s
	}
	return s
}

// cenoAlpha0 is the weight of the central CENO candidate (α_0 in eq. C.6).
const cenoAlpha0 = 0.7

// reconstruct computes for the cells i in [lo,hi) the values at the cell
// faces: wm[i] at i-1/2 and wp[i] at i+1/2. w must be valid on
// [lo-2, hi+2).
func reconstruct(m Recon, w, wm, wp []float64, lo, hi int) {
	for i := lo; i < hi; i++ {
		dm, dp := w[i]-w[i-1], w[i+1]-w[i]
		var d float64
		if m == MinMod {
			d = minmod(dm, dp)
		} else {
			d = mc2(dm, dp)
		}
		lp, lm := w[i]+0.5*d, w[i]-0.5*d
		if m != CENO3 {
			wp[i], wm[i] = lp, lm
			continue
		}
		wp[i] = ceno(lp,
			(3*w[i-2]-10*w[i-1]+15*w[i])/8,
			(-w[i-1]+6*w[i]+3*w[i+1])/8,
			(3*w[i]+6*w[i+1]-w[i+2])/8)
		wm[i] = ceno(lm,
			(3*w[i]+6*w[i-1]-w[i-2])/8,
			(-w[i+1]+6*w[i]+3*w[i-1])/8,
			(3*w[i+2]-10*w[i+1]+15*w[i])/8)
	}
}

// ceno selects among the quadratic candidates (eqs. C.5-C.8): if all
// weighted deviations from the linear value l have the same sign, the
// candidate with the smallest deviation is taken, otherwise l.
func ceno(l, qm, q0, qp float64) float64 {
	dm, d0, dp := qm-l, cenoAlpha0*(q0-l), qp-l
	if !((dm > 0 && d0 > 0 && dp > 0) || (dm < 0 && d0 < 0 && dp < 0)) {
		return l
	}
	q, a := qm, math.Abs(dm)
	if math.Abs(d0) < a {
		q, a = q0, math.Abs(d0)
	}
	if math.Abs(dp) < a {
		q = qp
	}
	return q
}
