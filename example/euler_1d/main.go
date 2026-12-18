package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"path/filepath"

	"github.com/marcusthierfelder/evolve/mol"
	"github.com/marcusthierfelder/evolve/mol/ncout"
)

/*
	1D-Euler-Gleichungen in Hoehenrichtung (Erdatmosphaere mit Schwerkraft).

	Hydrostatische Saeule (barometrische Hoehenformel) plus ein Druck-Stoerpuls,
	der als akustische/Schwerewelle nach oben und unten laeuft und an den
	reflektierenden Waenden zurueckgeworfen wird. Integriert mit RK45.
*/

const (
	Nz = 200     // Anzahl Zellen in der Hoehe
	H  = 10000.0 // Hoehe der Saeule [m]

	Ts = 300.0    // Bodentemperatur [K]
	ps = 101325.0 // Bodendruck [Pa]
	aL = 0.0065   // Lapse-Rate [K/m]

	dp0 = 0.01 * ps // Amplitude des Druckpulses (1% Bodendruck)
	z0  = 5000.0    // Position des Pulses [m]
	pw  = 500.0     // Breite des Pulses [m]
)

// primitive Hilfsgroessen aus dem aktuellen Zustand fuer die Ausgabe berechnen
func computeAux(grid *mol.Grid) {
	rho := grid.Field("rho")
	m := grid.Field("m")
	E := grid.Field("E")
	uF := grid.Field("u")
	pF := grid.Field("p")
	TF := grid.Field("T")

	for i := 0; i < Nz; i++ {
		uF[i], pF[i], TF[i] = con2prim(rho[i], m[i], E[i])
	}
}

// Diagnose: Gesamtmasse und maximaler Geschwindigkeitsbetrag
func diagnostics(grid *mol.Grid, dz float64) (mass, vmax float64) {
	rho := grid.Field("rho")
	m := grid.Field("m")
	for i := 0; i < Nz; i++ {
		mass += rho[i] * dz
		v := math.Abs(m[i] / rho[i])
		if v > vmax {
			vmax = v
		}
	}
	return
}

func main() {
	fmt.Println("1D Euler atmosphere (height direction), RK45")

	dz := H / float64(Nz)

	/* Gitter: 1D entlang der Hoehenachse, Zellzentren bei dz/2, ... */
	grid := mol.MustGrid([]int{Nz}, []float64{0.5 * dz}, []float64{dz})
	grid.Add("rho", "m", "E") // konservative Variablen
	grid.Add("u", "p", "T")   // primitive Hilfsfelder (Ausgabe)

	/* Integrator fuer die evolvierten Variablen: RHS-Funktion wird hier
	   uebergeben und spaeter unabhaengig vom Verfahren aufgerufen */
	it, err := mol.NewIntegrator(grid, "rk45", []string{"rho", "m", "E"}, rhs(grid))
	if err != nil {
		log.Fatal(err)
	}
	// absolute Toleranzen an die Groessenordnung von E (~2.5e5) angepasst;
	// breites Akzeptanzband, damit sich die Schrittweite einpendelt
	it.EpsMin, it.EpsMax, it.MaxIter = 1.0, 1000.0, 12

	/* Anfangsdaten: barometrische Hoehenformel + Druckpuls */
	z := grid.Field("x") // 1D-Achse = Hoehe
	rho := grid.Field("rho")
	m := grid.Field("m")
	E := grid.Field("E")

	rhos := ps / (Rs * Ts) // Bodendichte
	expo := gEarth/(aL*Rs) - 1.
	for i := 0; i < Nz; i++ {
		T := Ts - aL*z[i]
		rhoz := rhos * math.Pow(1.-aL*z[i]/Ts, expo)
		pz := rhoz * Rs * T

		// Stoerpuls auf den Druck
		pz += dp0 * math.Exp(-(z[i]-z0)*(z[i]-z0)/(pw*pw))

		m[i], E[i] = prim2con(rhoz, 0.0, pz)
		rho[i] = rhoz
	}

	/* Ausgabe vorbereiten */
	dir := filepath.Join("data", "euler_1d")
	if err := os.MkdirAll(dir, 0o755); err != nil {
		log.Fatal(err)
	}
	fo, err := os.Create(filepath.Join(dir, "euler_1d.dat"))
	if err != nil {
		log.Fatal(err)
	}
	defer fo.Close()

	/* Zeitschleife */
	dt := 0.02
	nt := 4000
	ot := 20
	nc, err := ncout.Create(filepath.Join(dir, "euler_1d.nc"), grid, []string{"rho", "u", "p", "T"}, nt/ot+1)
	if err != nil {
		log.Fatal(err)
	}

	mass0, _ := diagnostics(grid, dz)
	for t := 0; t <= nt; t++ {
		if t%ot == 0 {
			computeAux(grid)
			mass, vmax := diagnostics(grid, dz)
			fmt.Printf("step %5d  t=%9.4f  dt=%8.5f  vmax=%9.4e  dm/m=%+9.2e\n",
				t, grid.Time, dt, vmax, (mass-mass0)/mass0)

			line := fmt.Sprintf("Time = %2.6f\n", grid.Time)
			fo.Write([]byte(line))
			u := grid.Field("u")
			p := grid.Field("p")
			for i := 0; i < Nz; i++ {
				line = fmt.Sprintf("%2.6e %2.6e %2.6e %2.6e\n", z[i], rho[i], u[i], p[i])
				fo.Write([]byte(line))
			}
			fo.Write([]byte("\n"))
			if err := nc.Write(); err != nil {
				log.Fatal(err)
			}
		}

		_, dt = it.Step(dt)
	}

	fmt.Println("done ->", dir)
}
