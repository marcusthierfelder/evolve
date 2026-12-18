package grhd

import (
	"fmt"
	"math"
)

// EoS is a polytropic (p = K ρ^Γ), ideal-gas (p = (Γ-1) ρ ε) or dust
// (p = ε = 0) equation of state (sec. 2.3.2). K and Γ are also used for
// the cold atmosphere and for the TOV initial data.
type EoS struct {
	Ideal    bool // ideal gas (thermal)
	Dust     bool // dust
	K, Gamma float64
}

// ParseEoS returns the EoS of the given kind ("poly" | "ideal" | "dust").
func ParseEoS(kind string, k, gamma float64) (EoS, error) {
	switch kind {
	case "poly", "polytrope":
		return EoS{K: k, Gamma: gamma}, nil
	case "ideal":
		return EoS{Ideal: true, K: k, Gamma: gamma}, nil
	case "dust":
		return EoS{Dust: true, K: k, Gamma: gamma}, nil
	}
	return EoS{}, fmt.Errorf("unknown eos %q (poly | ideal | dust)", kind)
}

// Cold returns pressure and specific internal energy of the polytrope.
func (e EoS) Cold(rho float64) (p, eps float64) {
	if e.Dust {
		return 0, 0
	}
	p = e.K * math.Pow(rho, e.Gamma)
	return p, p / ((e.Gamma - 1) * rho)
}

// Pressure returns p(ρ, ε).
func (e EoS) Pressure(rho, eps float64) float64 {
	if e.Dust {
		return 0
	}
	if e.Ideal {
		return (e.Gamma - 1) * rho * eps
	}
	return e.K * math.Pow(rho, e.Gamma)
}

// Cs2 returns the squared sound speed for the given state (eq. 2.31);
// for both EoS it is Γ p/(ρ h).
func (e EoS) Cs2(rho, p, h float64) float64 { return e.Gamma * p / (rho * h) }
