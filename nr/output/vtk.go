package output

import (
	"bufio"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"path/filepath"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// VTK writes the hierarchy as a time series of VTK overlapping-AMR data
// sets. Kind "xy" writes the plane of cells next to z = 0 (one cell
// thick), kind "3d" the full boxes.
//
// Layout below Dir:
//
//	<kind>.pvd                  time collection, open this in ParaView
//	<kind>/<nnnnnn>.vthb        AMR hierarchy of one output time
//	<kind>/<nnnnnn>_l<l>.vti    data of level l (cell data, raw binary)
type VTK struct {
	Dir     string
	Kind    string
	Fields  []string
	Float32 bool

	times []float64
}

// NewVTK creates the output directory.
func NewVTK(dir, kind string, fields []string, float32 bool) (*VTK, error) {
	if kind != "xy" && kind != "3d" {
		return nil, fmt.Errorf("unknown VTK output %q (xy | 3d)", kind)
	}
	if err := os.MkdirAll(filepath.Join(dir, kind), 0o755); err != nil {
		return nil, err
	}
	return &VTK{Dir: dir, Kind: kind, Fields: fields, Float32: float32}, nil
}

// cell range [lo,hi) of the written region of a box (false: the box does
// not reach the plane z = 0)
func (o *VTK) region(lv *grid.Level) (lo, hi [3]int, ok bool) {
	for d := 0; d < 3; d++ {
		lo[d], hi[d] = 0, lv.N[d]
	}
	if o.Kind == "xy" {
		k, in := LineIndex(lv, 2)
		if !in {
			return lo, hi, false
		}
		lo[2], hi[2] = k, k+1
	}
	return lo, hi, true
}

// Write writes the current state of all levels.
func (o *VTK) Write(h *amr.Hierarchy) error {
	n := len(o.times)
	base := fmt.Sprintf("%06d", n)
	l0 := h.Levels[0].Boxes[0]
	lo0, _, _ := o.region(l0)
	var origin [3]float64
	for d := 0; d < 3; d++ {
		origin[d] = l0.X0[d] + float64(lo0[d])*l0.H
	}

	f, err := os.Create(filepath.Join(o.Dir, o.Kind, base+".vthb"))
	if err != nil {
		return err
	}
	w := bufio.NewWriter(f)
	fmt.Fprintf(w, "<?xml version=\"1.0\"?>\n")
	fmt.Fprintf(w, "<VTKFile type=\"vtkOverlappingAMR\" version=\"1.1\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n")
	fmt.Fprintf(w, "  <vtkOverlappingAMR origin=\"%.17g %.17g %.17g\" grid_description=\"XYZ\">\n", origin[0], origin[1], origin[2])
	for _, lev := range h.Levels {
		fmt.Fprintf(w, "    <Block level=\"%d\" spacing=\"%.17g %.17g %.17g\">\n", lev.L, lev.H, lev.H, lev.H)
		idx := 0
		for bi, lv := range lev.Boxes {
			lo, hi, ok := o.region(lv)
			if !ok {
				continue
			}
			var box [6]int
			for d := 0; d < 3; d++ {
				i0 := int(math.Round((lv.X0[d] + float64(lo[d])*lv.H - origin[d]) / lv.H))
				box[2*d], box[2*d+1] = i0, i0+hi[d]-lo[d]-1
			}
			file := fmt.Sprintf("%s_l%d_b%d.vti", base, lv.L, bi)
			if err := o.writeLevel(h, lv, filepath.Join(o.Dir, o.Kind, file)); err != nil {
				f.Close()
				return err
			}
			fmt.Fprintf(w, "      <DataSet index=\"%d\" amr_box=\"%d %d %d %d %d %d\" file=\"%s\"/>\n",
				idx, box[0], box[1], box[2], box[3], box[4], box[5], file)
			idx++
		}
		fmt.Fprintf(w, "    </Block>\n")
	}
	fmt.Fprintf(w, "  </vtkOverlappingAMR>\n</VTKFile>\n")
	if err := w.Flush(); err != nil {
		f.Close()
		return err
	}
	if err := f.Close(); err != nil {
		return err
	}
	o.times = append(o.times, h.Time())
	return o.writePVD()
}

func (o *VTK) writeLevel(h *amr.Hierarchy, lv *grid.Level, path string) error {
	lo, hi, _ := o.region(lv)
	nc := [3]int{hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}
	ncell := nc[0] * nc[1] * nc[2]
	typ, size := "Float64", 8
	if o.Float32 {
		typ, size = "Float32", 4
	}
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := bufio.NewWriterSize(f, 1<<20)
	var org [3]float64
	for d := 0; d < 3; d++ {
		org[d] = lv.X0[d] + float64(lo[d])*lv.H
	}
	ext := fmt.Sprintf("0 %d 0 %d 0 %d", nc[0], nc[1], nc[2])
	fmt.Fprintf(w, "<?xml version=\"1.0\"?>\n")
	fmt.Fprintf(w, "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n")
	fmt.Fprintf(w, "  <ImageData WholeExtent=\"%s\" Origin=\"%.17g %.17g %.17g\" Spacing=\"%.17g %.17g %.17g\">\n",
		ext, org[0], org[1], org[2], lv.H, lv.H, lv.H)
	fmt.Fprintf(w, "    <FieldData>\n      <DataArray type=\"Float64\" Name=\"TIME\" NumberOfTuples=\"1\" format=\"ascii\">%.17g</DataArray>\n    </FieldData>\n", lv.T)
	fmt.Fprintf(w, "    <Piece Extent=\"%s\">\n      <CellData>\n", ext)
	var fields [][]float64
	offset := 0
	for _, name := range o.Fields {
		fd := Field(h, lv, name)
		if fd == nil {
			continue
		}
		fields = append(fields, fd)
		fmt.Fprintf(w, "        <DataArray type=\"%s\" Name=\"%s\" format=\"appended\" offset=\"%d\"/>\n", typ, name, offset)
		offset += 8 + ncell*size
	}
	fmt.Fprintf(w, "      </CellData>\n    </Piece>\n  </ImageData>\n  <AppendedData encoding=\"raw\">\n_")
	buf := make([]byte, 8)
	for _, fd := range fields {
		binary.LittleEndian.PutUint64(buf, uint64(ncell*size))
		w.Write(buf)
		for k := lo[2]; k < hi[2]; k++ {
			for j := lo[1]; j < hi[1]; j++ {
				p := lv.Idx(lo[0], j, k)
				for _, x := range fd[p : p+nc[0]] {
					if o.Float32 {
						binary.LittleEndian.PutUint32(buf, math.Float32bits(float32(x)))
						w.Write(buf[:4])
					} else {
						binary.LittleEndian.PutUint64(buf, math.Float64bits(x))
						w.Write(buf)
					}
				}
			}
		}
	}
	fmt.Fprintf(w, "\n  </AppendedData>\n</VTKFile>\n")
	return w.Flush()
}

func (o *VTK) writePVD() error {
	tmp := filepath.Join(o.Dir, o.Kind+".pvd.tmp")
	f, err := os.Create(tmp)
	if err != nil {
		return err
	}
	w := bufio.NewWriter(f)
	fmt.Fprintf(w, "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n  <Collection>\n")
	for i, t := range o.times {
		fmt.Fprintf(w, "    <DataSet timestep=\"%.17g\" part=\"0\" file=\"%s/%06d.vthb\"/>\n", t, o.Kind, i)
	}
	fmt.Fprintf(w, "  </Collection>\n</VTKFile>\n")
	if err := w.Flush(); err != nil {
		f.Close()
		return err
	}
	if err := f.Close(); err != nil {
		return err
	}
	return os.Rename(tmp, filepath.Join(o.Dir, o.Kind+".pvd"))
}
