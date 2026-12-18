// Package grhd implements general relativistic hydrodynamics in
// flux-conservative Valencia form (thesis ch. 2.3 and 4.1) coupled to the
// BSSN system of package bssn:
//
//	∂_t q + ∂_i f^(i)(q) = s(q),  q = √γ (D, S_k, τ)
//
// with high-resolution shock-capturing: reconstruction of the primitive
// variables (MINMOD, MC2, CENO3), HLLE or LLF numerical fluxes, a cold
// static atmosphere (ch. 4.5) and TOV initial data (ch. 3.1).
package grhd
