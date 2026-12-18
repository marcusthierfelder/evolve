// Package bssn implements the moving-puncture BSSNOK system for vacuum
// spacetimes as an amr.System, together with puncture initial data.
//
// The numerical methods follow M. Thierfelder, "Numerical Simulations of
// Neutron Stars in General Relativistic Hydrodynamics", PhD thesis, Jena 2011
// (chapters 2 and 4) and the Bam calibration paper Brügmann et al.,
// Phys. Rev. D 77, 024027 (2008):
//
//   - BSSNOK with χ = γ^{-1/3}  (thesis eqs. 2.7-2.11)
//   - 1+log slicing             (eq. 2.13)
//   - Gamma-driver shift        (eq. 2.14, or integrated form eq. 2.15)
//   - 4th-order finite differences, lopsided advection, Kreiss-Oliger (r=3)
//   - radiative (Sommerfeld) outer boundary (eq. 4.30)
//
// Time integration and mesh refinement are done by package amr.
package bssn
