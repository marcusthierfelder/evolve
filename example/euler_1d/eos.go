package main

import "math"

/*
	Zustandsgleichung (equation of state) und Umrechnungen zwischen
	konservativen und primitiven Variablen fuer ein ideales Gas (Luft).

	konservative Variablen (pro Volumen):
		rho ... Dichte
		m   ... Impulsdichte  m = rho*u
		E   ... Gesamtenergiedichte  E = rho*e + 0.5*rho*u^2
		        (OHNE Gravitationspotential; Schwerkraft als Quellterm)

	ideales Gas:
		p = (gamma-1) * (E - 0.5*m^2/rho)
		T = p / (rho*Rs)
		a = sqrt(gamma*p/rho)   ... Schallgeschwindigkeit
*/

const (
	gamma  = 1.4     // cp/cv fuer Luft
	Rs     = 287.058 // spezifische Gaskonstante trockener Luft [J/(kg K)]
	gEarth = 9.81    // Schwerebeschleunigung [m/s^2], entlang Hoehenachse nach unten
)

// Druck aus konservativen Variablen
func pressure(rho, m, E float64) float64 {
	return (gamma - 1.) * (E - 0.5*m*m/rho)
}

// Schallgeschwindigkeit
func soundspeed(rho, p float64) float64 {
	return math.Sqrt(gamma * p / rho)
}

// Temperatur aus Dichte und Druck
func temperature(rho, p float64) float64 {
	return p / (rho * Rs)
}

// konservativ -> primitiv: liefert Geschwindigkeit, Druck, Temperatur
func con2prim(rho, m, E float64) (u, p, T float64) {
	u = m / rho
	p = pressure(rho, m, E)
	T = temperature(rho, p)
	return
}

// primitiv -> konservativ: aus (rho,u,p) -> (m,E)
func prim2con(rho, u, p float64) (m, E float64) {
	m = rho * u
	E = p/(gamma-1.) + 0.5*rho*u*u
	return
}

// physikalischer Fluss F(U) der 1D-Euler-Gleichungen
//
//	F = ( m , m^2/rho + p , (E+p)*u )
func flux(rho, m, E float64) (f0, f1, f2 float64) {
	u := m / rho
	p := pressure(rho, m, E)
	f0 = m
	f1 = m*u + p
	f2 = (E + p) * u
	return
}
