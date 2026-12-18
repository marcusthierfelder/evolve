package mol

// dissipation adds 4th-order Kreiss-Oliger dissipation
//
//	r -= σ/(16 dx) (f_{i-2} - 4f_{i-1} + 6f_i - 4f_{i+1} + f_{i+2})
//
// in every grid direction, at points at least two points away from the
// boundary.
func dissipation(g *Grid, sigma float64, u, r [][]float64) {
	st := g.Stride()
	for d := 0; d < g.Dim; d++ {
		if g.N[d] < 5 {
			continue
		}
		s := st[d]
		c := sigma / (16 * g.Dx[d])
		for v := range u {
			f, rv := u[v], r[v]
			for k := 0; k < g.N[2]; k++ {
				for j := 0; j < g.N[1]; j++ {
					for i := 0; i < g.N[0]; i++ {
						ijk := [3]int{i, j, k}
						if ijk[d] < 2 || ijk[d] >= g.N[d]-2 {
							continue
						}
						p := g.Idx(i, j, k)
						rv[p] -= c * (f[p-2*s] - 4*f[p-s] + 6*f[p] - 4*f[p+s] + f[p+2*s])
					}
				}
			}
		}
	}
}
