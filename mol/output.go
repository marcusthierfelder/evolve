package mol

import (
	"bufio"
	"fmt"
	"os"
)

// YGraph appends the current state of 1D fields to ygraph files, one file
// per field ("<dir>/<field>.yg"), blocks headed by "Time = t.
type YGraph struct {
	dir    string
	fields []string
	files  []*os.File
	w      []*bufio.Writer
}

// NewYGraph creates the files.
func NewYGraph(dir string, fields []string) (*YGraph, error) {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return nil, err
	}
	y := &YGraph{dir: dir, fields: fields}
	for _, f := range fields {
		fh, err := os.Create(fmt.Sprintf("%s/%s.yg", dir, f))
		if err != nil {
			y.Close()
			return nil, err
		}
		y.files = append(y.files, fh)
		y.w = append(y.w, bufio.NewWriter(fh))
	}
	return y, nil
}

// Write appends one time block for every field (along x for 2D/3D grids:
// the line j = k = 0).
func (y *YGraph) Write(g *Grid) error {
	x := g.Field("x")
	for n, name := range y.fields {
		f := g.Field(name)
		w := y.w[n]
		fmt.Fprintf(w, "\"Time = %.10e\n", g.Time)
		for i := 0; i < g.N[0]; i++ {
			fmt.Fprintf(w, "%.10e %.16e\n", x[i], f[i])
		}
		fmt.Fprintln(w)
		if err := w.Flush(); err != nil {
			return err
		}
	}
	return nil
}

// Close closes all files.
func (y *YGraph) Close() error {
	var err error
	for i, f := range y.files {
		if e := y.w[i].Flush(); e != nil && err == nil {
			err = e
		}
		if e := f.Close(); e != nil && err == nil {
			err = e
		}
	}
	return err
}

// WriteVTK writes the fields as a legacy VTK structured-points file.
func (g *Grid) WriteVTK(path string, fields []string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := bufio.NewWriter(f)
	fmt.Fprintf(w, "# vtk DataFile Version 2.0\ntime %.16e\nASCII\nDATASET STRUCTURED_POINTS\n", g.Time)
	fmt.Fprintf(w, "DIMENSIONS %d %d %d\n", g.N[0], g.N[1], g.N[2])
	fmt.Fprintf(w, "ORIGIN %.16e %.16e %.16e\n", g.X0[0], g.X0[1], g.X0[2])
	fmt.Fprintf(w, "SPACING %.16e %.16e %.16e\n", g.Dx[0], g.Dx[1], g.Dx[2])
	fmt.Fprintf(w, "POINT_DATA %d\n", g.NTot())
	for _, name := range fields {
		fmt.Fprintf(w, "SCALARS %s double\nLOOKUP_TABLE default\n", name)
		for _, x := range g.Field(name) {
			fmt.Fprintf(w, "%.16e\n", x)
		}
	}
	return w.Flush()
}
