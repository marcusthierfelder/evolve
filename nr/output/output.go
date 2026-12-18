// Package output writes simulation data of an amr.Hierarchy:
//
//   - 0D time series: ASCII columns with a '#' header line
//   - 1D lines along the x-axis in the ygraph format of Bam, one file per
//     field and level ("<field>.x<level>"), readable with
//     loadygraphBAMalllevelonetime.m, ygraph, gnuplot, numpy
//   - 2D planes and 3D boxes as VTK XML: one ImageData file (.vti, cell
//     data, raw binary) per level, one vtkOverlappingAMR file (.vthb) per
//     output time and a .pvd collection over all times, which ParaView and
//     VisIt open directly as a time-dependent AMR data set.
package output

import (
	"bufio"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strings"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Field returns the data of the named evolved or auxiliary field on box
// lv, or nil.
func Field(h *amr.Hierarchy, lv *grid.Level, name string) []float64 {
	for v := 0; v < h.Sys.NVar(); v++ {
		if h.Sys.VarName(v) == name {
			return lv.U[v]
		}
	}
	for a := 0; a < h.Sys.NAux(); a++ {
		if h.Sys.AuxName(a) == name {
			return lv.Aux[a]
		}
	}
	return nil
}

// CheckFields returns an error if one of the names is not a field.
func CheckFields(h *amr.Hierarchy, names []string) error {
	for _, n := range names {
		if Field(h, h.Levels[0].Boxes[0], n) == nil {
			var all []string
			for v := 0; v < h.Sys.NVar(); v++ {
				all = append(all, h.Sys.VarName(v))
			}
			for a := 0; a < h.Sys.NAux(); a++ {
				all = append(all, h.Sys.AuxName(a))
			}
			return fmt.Errorf("unknown field %q, available: %s", n, strings.Join(all, " "))
		}
	}
	return nil
}

// files manages buffered output files below a directory.
type files struct {
	dir        string
	appendMode bool // open existing files for appending (continued run)
	w          map[string]*bufio.Writer
	f          []*os.File
}

func newFiles(dir string) (*files, error) {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return nil, err
	}
	return &files{dir: dir, w: map[string]*bufio.Writer{}}, nil
}

func (fs *files) get(name string) (*bufio.Writer, error) {
	if w, ok := fs.w[name]; ok {
		return w, nil
	}
	flags := os.O_WRONLY | os.O_CREATE | os.O_TRUNC
	if fs.appendMode {
		flags = os.O_WRONLY | os.O_CREATE | os.O_APPEND
	}
	f, err := os.OpenFile(filepath.Join(fs.dir, name), flags, 0o644)
	if err != nil {
		return nil, err
	}
	fs.f = append(fs.f, f)
	w := bufio.NewWriterSize(f, 1<<16)
	fs.w[name] = w
	return w, nil
}

func (fs *files) flush() error {
	for _, w := range fs.w {
		if err := w.Flush(); err != nil {
			return err
		}
	}
	return nil
}

func (fs *files) close() error {
	err := fs.flush()
	for _, f := range fs.f {
		if e := f.Close(); e != nil && err == nil {
			err = e
		}
	}
	return err
}

// Lines writes 1D data along the x-axis in ygraph format. The line
// consists of the cells closest to the axis (y = z = h/2 on the
// cell-centred grid).
type Lines struct {
	fs     *files
	Fields []string
}

// NewLines creates the directory for 1D output.
func NewLines(dir string, fields []string) (*Lines, error) {
	fs, err := newFiles(dir)
	if err != nil {
		return nil, err
	}
	return &Lines{fs: fs, Fields: fields}, nil
}

// LineIndex returns the index of the cell row through x_d = 0 in direction
// d of box lv (the first cell at a symmetry plane), or false if the box
// does not reach x_d = 0.
func LineIndex(lv *grid.Level, d int) (int, bool) {
	if lv.Sym[d] {
		return 0, true
	}
	lo, hi := lv.Extent(d)
	if lo > 0 || hi <= 0 {
		return 0, false
	}
	return int(math.Floor(-lv.X0[d] / lv.H)), true
}

// Write appends the current data along the x-axis (y = z = 0, the cells
// next to it) of all levels; the boxes of a level that reach the axis are
// written as one block.
func (o *Lines) Write(h *amr.Hierarchy) error {
	for _, name := range o.Fields {
		for _, lev := range h.Levels {
			type pt struct{ x, y float64 }
			var pts []pt
			t := math.NaN()
			for _, lv := range lev.Boxes {
				f := Field(h, lv, name)
				j, ok1 := LineIndex(lv, 1)
				k, ok2 := LineIndex(lv, 2)
				if f == nil || !ok1 || !ok2 {
					continue
				}
				t = lv.T
				for i := 0; i < lv.N[0]; i++ {
					pts = append(pts, pt{lv.Coord(0, i), f[lv.Idx(i, j, k)]})
				}
			}
			if len(pts) == 0 {
				continue
			}
			sort.Slice(pts, func(a, b int) bool { return pts[a].x < pts[b].x })
			w, err := o.fs.get(fmt.Sprintf("%s.x%d", name, lev.L))
			if err != nil {
				return err
			}
			fmt.Fprintf(w, "\"Time = %.10e\n", t)
			for _, p := range pts {
				fmt.Fprintf(w, "%.10e %.16e\n", p.x, p.y)
			}
			fmt.Fprintln(w)
		}
	}
	return o.fs.flush()
}

// Close closes all files.
func (o *Lines) Close() error { return o.fs.close() }

// TimeSeries is an ASCII table with one row per output time.
type TimeSeries struct {
	f *os.File
	w *bufio.Writer
}

// NewTimeSeries creates the file and writes the header.
func NewTimeSeries(path string, columns []string) (*TimeSeries, error) {
	f, err := os.Create(path)
	if err != nil {
		return nil, err
	}
	w := bufio.NewWriter(f)
	fmt.Fprint(w, "#")
	for i, c := range columns {
		fmt.Fprintf(w, " %d:%s", i+1, c)
	}
	fmt.Fprintln(w)
	return &TimeSeries{f: f, w: w}, nil
}

// Append writes one row.
func (t *TimeSeries) Append(vals ...float64) error {
	for i, v := range vals {
		if i > 0 {
			t.w.WriteByte(' ')
		}
		fmt.Fprintf(t.w, "%.12e", v)
	}
	t.w.WriteByte('\n')
	return t.w.Flush()
}

// Close closes the file.
func (t *TimeSeries) Close() error {
	if err := t.w.Flush(); err != nil {
		return err
	}
	return t.f.Close()
}
