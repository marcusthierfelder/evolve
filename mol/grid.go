// Package mol is a small method-of-lines library for PDEs (and ODEs) on a
// single uniform grid in 0 to 3 dimensions: named fields, time integrators
// (Euler, ICN, RK4, adaptive RK45), Kreiss-Oliger dissipation and simple
// output. For mesh refinement see package nr/amr.
//
//	g, _ := mol.NewGrid([]int{101}, []float64{0}, []float64{0.01})
//	g.Add("f")
//	it, _ := mol.NewIntegrator(g, "rk4", []string{"f"}, func(t float64, u, r [][]float64) { ... })
//	for ... { it.Step(dt) }
//
// The right hand side receives the evolved fields u and has to fill r, in
// the order given to NewIntegrator; it is independent of the integrator.
package mol

import (
	"fmt"
	"sort"
)

// Grid is a uniform grid with named fields. Points are ordered with x
// fastest: index = i + N[0]*(j + N[1]*k). A 0D grid has a single point.
type Grid struct {
	Dim  int
	N    [3]int     // points per direction (1 for unused directions)
	Dx   [3]float64 // spacing
	X0   [3]float64 // coordinate of point 0
	Time float64

	fields map[string][]float64
	names  []string
}

// NewGrid creates a grid with len(n) dimensions; the coordinates are
// available as fields "x", "y", "z".
func NewGrid(n []int, x0, dx []float64) (*Grid, error) {
	dim := len(n)
	if dim > 3 {
		return nil, fmt.Errorf("only 0D to 3D grids are supported")
	}
	if len(x0) != dim || len(dx) != dim {
		return nil, fmt.Errorf("n, x0 and dx need the same length")
	}
	g := &Grid{Dim: dim, N: [3]int{1, 1, 1}, Dx: [3]float64{1, 1, 1}, fields: map[string][]float64{}}
	for d := 0; d < dim; d++ {
		if n[d] < 1 {
			return nil, fmt.Errorf("need at least one point in direction %d", d)
		}
		g.N[d], g.X0[d], g.Dx[d] = n[d], x0[d], dx[d]
	}
	g.Add("x", "y", "z")
	x, y, z := g.Field("x"), g.Field("y"), g.Field("z")
	for k := 0; k < g.N[2]; k++ {
		for j := 0; j < g.N[1]; j++ {
			for i := 0; i < g.N[0]; i++ {
				p := g.Idx(i, j, k)
				x[p] = g.X0[0] + g.Dx[0]*float64(i)
				y[p] = g.X0[1] + g.Dx[1]*float64(j)
				z[p] = g.X0[2] + g.Dx[2]*float64(k)
			}
		}
	}
	return g, nil
}

// MustGrid is NewGrid which panics on error.
func MustGrid(n []int, x0, dx []float64) *Grid {
	g, err := NewGrid(n, x0, dx)
	if err != nil {
		panic(err)
	}
	return g
}

// NTot is the total number of points.
func (g *Grid) NTot() int { return g.N[0] * g.N[1] * g.N[2] }

// Idx returns the index of point (i,j,k).
func (g *Grid) Idx(i, j, k int) int { return i + g.N[0]*(j+g.N[1]*k) }

// Stride returns the index offsets of neighbours in x, y and z.
func (g *Grid) Stride() [3]int { return [3]int{1, g.N[0], g.N[0] * g.N[1]} }

// Add allocates new fields (existing ones are kept).
func (g *Grid) Add(names ...string) {
	for _, n := range names {
		if _, ok := g.fields[n]; ok {
			continue
		}
		g.fields[n] = make([]float64, g.NTot())
		g.names = append(g.names, n)
	}
}

// Has reports whether a field exists.
func (g *Grid) Has(name string) bool { _, ok := g.fields[name]; return ok }

// Field returns the data of a field; it panics if the field does not exist.
func (g *Grid) Field(name string) []float64 {
	f, ok := g.fields[name]
	if !ok {
		all := append([]string(nil), g.names...)
		sort.Strings(all)
		panic(fmt.Sprintf("mol: field %q does not exist (have %v)", name, all))
	}
	return f
}

// Fields returns the data of several fields.
func (g *Grid) Fields(names ...string) [][]float64 {
	fs := make([][]float64, len(names))
	for i, n := range names {
		fs[i] = g.Field(n)
	}
	return fs
}

// Names returns the field names in creation order.
func (g *Grid) Names() []string { return append([]string(nil), g.names...) }
