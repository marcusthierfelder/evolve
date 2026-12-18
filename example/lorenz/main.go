// lorenz: the Lorenz system (0D) integrated with adaptive RK45.
// Output: data/lorenz/lorenz.dat (columns t x y z).
package main

import (
	"bufio"
	"fmt"
	"log"
	"os"
	"path/filepath"

	"github.com/marcusthierfelder/evolve/mol"
)

func main() {
	const sigma, rho, beta = 10., 28., 8. / 3.
	dir := filepath.Join("data", "lorenz")
	if err := os.MkdirAll(dir, 0o755); err != nil {
		log.Fatal(err)
	}

	g := mol.MustGrid(nil, nil, nil) // a single point
	g.Add("X", "Y", "Z")
	rhs := func(_ float64, u, r [][]float64) {
		x, y, z := u[0][0], u[1][0], u[2][0]
		r[0][0] = sigma * (y - x)
		r[1][0] = x*(rho-z) - y
		r[2][0] = x*y - beta*z
	}
	it, err := mol.NewIntegrator(g, "rk45", []string{"X", "Y", "Z"}, rhs)
	if err != nil {
		log.Fatal(err)
	}
	g.Field("X")[0], g.Field("Y")[0], g.Field("Z")[0] = 1, 1, 1

	f, err := os.Create(filepath.Join(dir, "lorenz.dat"))
	if err != nil {
		log.Fatal(err)
	}
	defer f.Close()
	w := bufio.NewWriter(f)
	defer w.Flush()
	fmt.Fprintln(w, "# 1:t 2:x 3:y 4:z")

	dt := 0.01
	for step := 0; g.Time < 100; step++ {
		fmt.Fprintf(w, "%.8e %.8e %.8e %.8e\n", g.Time, g.Field("X")[0], g.Field("Y")[0], g.Field("Z")[0])
		_, dt = it.Step(dt)
	}
	fmt.Println("output in", dir)
}
