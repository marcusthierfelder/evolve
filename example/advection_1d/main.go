// advection_1d: advection of a Gaussian, ∂_t f + ∂_x f = 0, with RK4.
// Output: data/advection_1d/f.yg (ygraph) and f.nc (ncview).
package main

import (
	"fmt"
	"log"
	"math"
	"path/filepath"

	"github.com/marcusthierfelder/evolve/mol"
	"github.com/marcusthierfelder/evolve/mol/ncout"
)

func main() {
	const n = 51
	dir := filepath.Join("data", "advection_1d")

	g := mol.MustGrid([]int{n}, []float64{0}, []float64{1. / (n - 1)})
	g.Add("f")

	rhs := func(_ float64, u, r [][]float64) {
		f, df := u[0], r[0]
		for i := 1; i < n-1; i++ {
			df[i] = -0.5 / g.Dx[0] * (f[i+1] - f[i-1])
		}
		// continuous boundaries
		df[0], df[n-1] = df[n-2], df[1]
	}
	it, err := mol.NewIntegrator(g, "rk4", []string{"f"}, rhs)
	if err != nil {
		log.Fatal(err)
	}

	x, f := g.Field("x"), g.Field("f")
	for i := range f {
		f[i] = math.Exp(-50 * (x[i] - 0.5) * (x[i] - 0.5))
	}

	yg, err := mol.NewYGraph(dir, []string{"f"})
	if err != nil {
		log.Fatal(err)
	}
	defer yg.Close()
	const nt, ot = 1000, 10
	nc, err := ncout.Create(filepath.Join(dir, "f.nc"), g, []string{"f"}, nt/ot)
	if err != nil {
		log.Fatal(err)
	}

	dt := 0.01
	for t := 0; t < nt; t++ {
		if t%ot == 0 {
			fmt.Printf("step %4d  t=%.3f\n", t, g.Time)
			if err := yg.Write(g); err != nil {
				log.Fatal(err)
			}
			if err := nc.Write(); err != nil {
				log.Fatal(err)
			}
		}
		it.Step(dt)
	}
	fmt.Println("output in", dir)
}
