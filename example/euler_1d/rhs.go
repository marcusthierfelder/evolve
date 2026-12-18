package main

import (
	"math"

	"github.com/marcusthierfelder/evolve/mol"
)

/*
Rechte Seite der 1D-Euler-Gleichungen in Hoehenrichtung.

Die zurueckgegebene Funktion wird vom Zeitintegrator (rk45) aufgerufen
und berechnet die rechten Seiten r AUSSCHLIESSLICH aus dem aktuellen
Zustand u - voellig unabhaengig vom Integrationsverfahren.

	d(rho)/dt = -d(m)/dz
	d(m)/dt   = -d(m^2/rho + p)/dz - rho*g
	d(E)/dt   = -d((E+p)*u)/dz     - m*g

Raeumliche Diskretisierung: Finite-Volumen mit Rusanov/LLF-Fluss.
Raender: reflektierende Waende (Wandfluss = (0, p_wand, 0)).
*/
func rhs(g *mol.Grid) mol.RHSFunc {
	nx := g.N[0]
	oodz := 1.0 / g.Dx[0]
	f0 := make([]float64, nx+1)
	f1 := make([]float64, nx+1)
	f2 := make([]float64, nx+1)
	return func(_ float64, u, r [][]float64) {
		rhsEuler(nx, oodz, u, r, f0, f1, f2)
	}
}

func rhsEuler(nx int, oodz float64, u, r [][]float64, f0, f1, f2 []float64) {
	rho, m, E := u[0], u[1], u[2]
	rrho, rm, rE := r[0], r[1], r[2]

	// Zellgrenzen-Fluesse: f[i] ist der Fluss an der Grenze zwischen
	// Zelle i-1 und Zelle i. Es gibt nx+1 Grenzen (0 .. nx).

	// innere Grenzen i+1/2 zwischen Zelle i (L) und Zelle i+1 (R)
	for i := 0; i < nx-1; i++ {
		l, rr := i, i+1

		// physikalische Fluesse links/rechts
		fl0, fl1, fl2 := flux(rho[l], m[l], E[l])
		fr0, fr1, fr2 := flux(rho[rr], m[rr], E[rr])

		// maximale Signalgeschwindigkeit smax = max(|u|+a)
		pl := pressure(rho[l], m[l], E[l])
		pr := pressure(rho[rr], m[rr], E[rr])
		al := soundspeed(rho[l], pl)
		ar := soundspeed(rho[rr], pr)
		sl := math.Abs(m[l]/rho[l]) + al
		sr := math.Abs(m[rr]/rho[rr]) + ar
		smax := math.Max(sl, sr)

		// Rusanov/LLF: 0.5*(FL+FR) - 0.5*smax*(UR-UL)
		k := i + 1
		f0[k] = 0.5*(fl0+fr0) - 0.5*smax*(rho[rr]-rho[l])
		f1[k] = 0.5*(fl1+fr1) - 0.5*smax*(m[rr]-m[l])
		f2[k] = 0.5*(fl2+fr2) - 0.5*smax*(E[rr]-E[l])
	}

	// reflektierende Waende: Massen- und Energiefluss = 0,
	// Impulsfluss = Wanddruck
	pBot := pressure(rho[0], m[0], E[0])
	pTop := pressure(rho[nx-1], m[nx-1], E[nx-1])
	f0[0], f1[0], f2[0] = 0., pBot, 0.
	f0[nx], f1[nx], f2[nx] = 0., pTop, 0.

	// rechte Seiten: -(F_{i+1/2} - F_{i-1/2})/dz + Quellterm Schwerkraft
	for i := 0; i < nx; i++ {
		rrho[i] = -oodz * (f0[i+1] - f0[i])
		rm[i] = -oodz*(f1[i+1]-f1[i]) - rho[i]*gEarth
		rE[i] = -oodz*(f2[i+1]-f2[i]) - m[i]*gEarth
	}
}
