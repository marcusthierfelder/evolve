// Package ncout writes fields of a mol.Grid as NetCDF-4 time series
// (readable with ncview, xarray, ...). It uses cgo and needs the NetCDF C
// library (macOS: brew install netcdf, Debian: libnetcdf-dev); the rest of
// the module has no C dependencies.
package ncout

import (
	"fmt"

	"github.com/fhs/go-netcdf/netcdf"
	"github.com/marcusthierfelder/evolve/mol"
)

// File is a NetCDF file with a fixed number of time slices.
type File struct {
	path   string
	g      *mol.Grid
	fields []string
	nout   int
	it     int
}

// Create creates the file with room for nout time slices of the fields.
func Create(path string, g *mol.Grid, fields []string, nout int) (*File, error) {
	if g.Dim < 1 {
		return nil, fmt.Errorf("ncout: 0D grids are not supported")
	}
	ds, err := netcdf.CreateFile(path, netcdf.CLOBBER|netcdf.NETCDF4)
	if err != nil {
		return nil, err
	}
	defer ds.Close()

	axes := []string{"x", "y", "z"}
	timeDim, err := ds.AddDim("time", uint64(nout))
	if err != nil {
		return nil, err
	}
	// spatial dimensions, slowest first
	spatial := make([]netcdf.Dim, g.Dim)
	coordVars := make([]netcdf.Var, g.Dim)
	for d := 0; d < g.Dim; d++ {
		dim, err := ds.AddDim(axes[d], uint64(g.N[d]))
		if err != nil {
			return nil, err
		}
		spatial[g.Dim-1-d] = dim
		if coordVars[d], err = ds.AddVar(axes[d], netcdf.DOUBLE, []netcdf.Dim{dim}); err != nil {
			return nil, err
		}
	}
	if _, err := ds.AddVar("time", netcdf.DOUBLE, []netcdf.Dim{timeDim}); err != nil {
		return nil, err
	}
	tspace := append([]netcdf.Dim{timeDim}, spatial...)
	for _, name := range fields {
		if !g.Has(name) {
			return nil, fmt.Errorf("ncout: field %q does not exist", name)
		}
		if _, err := ds.AddVar(name, netcdf.FLOAT, tspace); err != nil {
			return nil, err
		}
	}
	if err := ds.EndDef(); err != nil {
		return nil, err
	}
	for d := 0; d < g.Dim; d++ {
		c := make([]float64, g.N[d])
		for i := range c {
			c[i] = g.X0[d] + float64(i)*g.Dx[d]
		}
		if err := coordVars[d].WriteFloat64s(c); err != nil {
			return nil, err
		}
	}
	return &File{path: path, g: g, fields: fields, nout: nout}, nil
}

// Write writes the current state as the next time slice.
func (f *File) Write() error {
	if f.it >= f.nout {
		return fmt.Errorf("ncout: all %d time slices of %s are used", f.nout, f.path)
	}
	ds, err := netcdf.OpenFile(f.path, netcdf.WRITE)
	if err != nil {
		return err
	}
	defer ds.Close()
	g := f.g
	start := make([]uint64, g.Dim+1)
	count := make([]uint64, g.Dim+1)
	start[0], count[0] = uint64(f.it), 1
	for d := 0; d < g.Dim; d++ {
		count[g.Dim-d] = uint64(g.N[d])
	}
	tv, err := ds.Var("time")
	if err != nil {
		return err
	}
	if err := tv.WriteFloat64Slice([]float64{g.Time}, []uint64{uint64(f.it)}, []uint64{1}); err != nil {
		return err
	}
	buf := make([]float32, g.NTot())
	for _, name := range f.fields {
		v, err := ds.Var(name)
		if err != nil {
			return err
		}
		for i, x := range g.Field(name) { // x fastest, as in NetCDF
			buf[i] = float32(x)
		}
		if err := v.WriteFloat32Slice(buf, start, count); err != nil {
			return err
		}
	}
	f.it++
	return nil
}
