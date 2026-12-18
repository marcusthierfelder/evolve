package main

import (
	"bytes"
	"encoding/base64"
	"encoding/binary"
	"encoding/json"
	"fmt"
	"math"
	"net/http"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
)

// The 2D view reads the VTK output of the plane z = 0 written by nr
// (<run>/vtk/xy.pvd, one .vthb per time with one .vti per box).

var (
	pvdRe   = regexp.MustCompile(`timestep="([^"]+)"[^>]*file="([^"]+)"`)
	vthbRe  = regexp.MustCompile(`<Block level="(\d+)"|file="([^"]+)"`)
	arrayRe = regexp.MustCompile(`<DataArray type="(Float32|Float64)" Name="([^"]+)" format="appended" offset="(\d+)"`)
	attrRe  = func(name string) *regexp.Regexp { return regexp.MustCompile(name + `="([^"]+)"`) }
	extRe   = attrRe("WholeExtent")
	orgRe   = attrRe("Origin")
	spRe    = attrRe("Spacing")
)

// xyIndex lists the output times of the plane and the fields.
type xyIndex struct {
	T      []float64 `json:"t"`
	Fields []string  `json:"fields"`
}

// xyBox is one box of the plane: nx*ny cell values (x fastest) as base64
// little-endian float32, cell (i,j) has its centre at x0+(i+1/2)h,
// y0+(j+1/2)h.
type xyBox struct {
	L    int     `json:"l"`
	H    float64 `json:"h"`
	X0   float64 `json:"x0"`
	Y0   float64 `json:"y0"`
	NX   int     `json:"nx"`
	NY   int     `json:"ny"`
	Data string  `json:"data"`
}

type pvdEntry struct {
	t    float64
	file string
}

func readPVD(dir string) ([]pvdEntry, error) {
	b, err := os.ReadFile(filepath.Join(dir, "vtk", "xy.pvd"))
	if err != nil {
		return nil, err
	}
	var out []pvdEntry
	for _, m := range pvdRe.FindAllSubmatch(b, -1) {
		t, err := strconv.ParseFloat(string(m[1]), 64)
		if err != nil {
			continue
		}
		out = append(out, pvdEntry{t, filepath.Join(dir, "vtk", string(m[2]))})
	}
	return out, nil
}

// readVTI reads one field of a .vti file written by nr (raw appended
// data); ok is false if the field is not in the file.
func readVTI(path, field string) (box xyBox, fields []string, ok bool, err error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return box, nil, false, err
	}
	marker := []byte("<AppendedData encoding=\"raw\">\n_")
	k := bytes.Index(b, marker)
	if k < 0 {
		return box, nil, false, fmt.Errorf("%s: no raw appended data", path)
	}
	head, data := string(b[:k]), b[k+len(marker):]
	var ext [6]int
	var org, sp [3]float64
	if m := extRe.FindStringSubmatch(head); m != nil {
		for i, s := range strings.Fields(m[1]) {
			if i < 6 {
				ext[i], _ = strconv.Atoi(s)
			}
		}
	}
	parse3 := func(re *regexp.Regexp, v *[3]float64) {
		if m := re.FindStringSubmatch(head); m != nil {
			for i, s := range strings.Fields(m[1]) {
				if i < 3 {
					v[i], _ = strconv.ParseFloat(s, 64)
				}
			}
		}
	}
	parse3(orgRe, &org)
	parse3(spRe, &sp)
	box.H, box.X0, box.Y0 = sp[0], org[0], org[1]
	box.NX, box.NY = ext[1]-ext[0], ext[3]-ext[2]
	n := box.NX * box.NY * max(1, ext[5]-ext[4])
	for _, m := range arrayRe.FindAllStringSubmatch(head, -1) {
		fields = append(fields, m[2])
		if m[2] != field {
			continue
		}
		off, _ := strconv.Atoi(m[3])
		size := 4
		if m[1] == "Float64" {
			size = 8
		}
		if off+8+n*size > len(data) {
			return box, fields, false, fmt.Errorf("%s: %s truncated", path, field)
		}
		raw := data[off+8 : off+8+n*size]
		out := make([]byte, 4*box.NX*box.NY)
		for i := 0; i < box.NX*box.NY; i++ { // first layer in z
			var v float32
			if size == 4 {
				v = math.Float32frombits(binary.LittleEndian.Uint32(raw[4*i:]))
			} else {
				v = float32(math.Float64frombits(binary.LittleEndian.Uint64(raw[8*i:])))
			}
			binary.LittleEndian.PutUint32(out[4*i:], math.Float32bits(v))
		}
		box.Data = base64.StdEncoding.EncodeToString(out)
		ok = true
	}
	return box, fields, ok, nil
}

// readVTHB returns the level and file of every box of one output time.
func readVTHB(path string) (levels []int, files []string, err error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return nil, nil, err
	}
	l := 0
	for _, m := range vthbRe.FindAllSubmatch(b, -1) {
		if len(m[1]) > 0 {
			l, _ = strconv.Atoi(string(m[1]))
			continue
		}
		levels = append(levels, l)
		files = append(files, filepath.Join(filepath.Dir(path), string(m[2])))
	}
	return levels, files, nil
}

// serveXY: /api/xy?run=i (index) and /api/xy?run=i&n=k&field=f (boxes of
// output k).
func serveXY(dirs []string) http.HandlerFunc {
	return func(w http.ResponseWriter, r *http.Request) {
		q := r.URL.Query()
		ri, err := strconv.Atoi(q.Get("run"))
		if err != nil || ri < 0 || ri >= len(dirs) {
			http.Error(w, "bad run", http.StatusBadRequest)
			return
		}
		ents, err := readPVD(dirs[ri])
		w.Header().Set("Content-Type", "application/json")
		if q.Get("n") == "" {
			idx := xyIndex{T: []float64{}, Fields: []string{}}
			if err == nil && len(ents) > 0 {
				for _, e := range ents {
					idx.T = append(idx.T, e.t)
				}
				if _, files, err := readVTHB(ents[0].file); err == nil && len(files) > 0 {
					if _, fs, _, err := readVTI(files[0], ""); err == nil {
						idx.Fields = fs
					}
				}
			}
			json.NewEncoder(w).Encode(idx)
			return
		}
		if err != nil {
			http.Error(w, err.Error(), http.StatusNotFound)
			return
		}
		n, err := strconv.Atoi(q.Get("n"))
		if err != nil || n < 0 || n >= len(ents) {
			http.Error(w, "bad n", http.StatusBadRequest)
			return
		}
		levels, files, err := readVTHB(ents[n].file)
		if err != nil {
			http.Error(w, err.Error(), http.StatusInternalServerError)
			return
		}
		boxes := []xyBox{}
		for i, f := range files {
			b, _, ok, err := readVTI(f, q.Get("field"))
			if err != nil {
				http.Error(w, err.Error(), http.StatusInternalServerError)
				return
			}
			if ok {
				b.L = levels[i]
				boxes = append(boxes, b)
			}
		}
		json.NewEncoder(w).Encode(map[string]any{"t": ents[n].t, "boxes": boxes})
	}
}
