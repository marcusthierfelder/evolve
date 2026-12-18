package amr

import (
	"bufio"
	"encoding/binary"
	"encoding/gob"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"

	"github.com/marcusthierfelder/evolve/nr/grid"
)

// Checkpoints: the complete state of the hierarchy (all boxes with their
// three time levels, the tracked objects, time steps and counters) so that
// an evolution continues exactly as if it had not been interrupted
// (bit-identical, except for data a System caches between steps that it
// does not save, see Checkpointer).
//
// File layout: a gob-encoded header (ckHeader), then for every box the
// fields of U, U0, Up as raw little-endian float64 (all cells including
// ghosts), then the System's data (Checkpointer) in the same way.

// Checkpointer is implemented by systems that keep per-box data between
// steps which should survive a restart (e.g. con2prim initial guesses).
type Checkpointer interface {
	CheckpointData(lv *grid.Level) [][]float64
	// RestoreData receives slices of the lengths returned by
	// CheckpointData for a box of the same size.
	RestoreData(lv *grid.Level, data [][]float64)
}

const ckVersion = 1

type ckBox struct {
	L, Parent     int // Parent: index in the boxes of level L-1 (-1: none)
	N             [3]int
	X0            [3]float64
	Off           [3]int
	Sym           [3]bool
	T, T0, Tp, Dt float64
	Sub, NSteps   int
	SysLens       []int // lengths of the System's data slices
}

type ckHeader struct {
	Version  int
	Levels   int
	N        int
	HFine    float64
	Ghosts   int
	SymDims  [3]bool
	NVar     int
	VarNames []string

	Boxes                     [][]ckBox
	Objects                   [][3]float64
	ObjectLevels              []int
	LevelT, LevelDt           []float64
	LevelSteps, LevelSub      []int
	CoarseSteps, Checks       int
	AddedAt                   map[int]int
	Moves, Rebuilds, Rejected int
	DtBase                    []float64
	DtScale                   float64
	LastDiff                  []float64

	Extra []byte // data of the caller (output state, ...)
}

// WriteCheckpoint writes the state of the hierarchy and the caller's extra
// data to path (atomically: a temporary file is renamed, so the previous
// checkpoint survives an interruption while writing).
func (h *Hierarchy) WriteCheckpoint(path string, extra []byte) error {
	if err := os.MkdirAll(filepath.Dir(path), 0o755); err != nil {
		return err
	}
	tmp := path + ".tmp"
	f, err := os.Create(tmp)
	if err != nil {
		return err
	}
	w := bufio.NewWriterSize(f, 1<<22)
	err = h.writeCheckpoint(w, extra)
	if err == nil {
		err = w.Flush()
	}
	if e := f.Close(); err == nil {
		err = e
	}
	if err != nil {
		os.Remove(tmp)
		return err
	}
	return os.Rename(tmp, path)
}

func (h *Hierarchy) writeCheckpoint(w io.Writer, extra []byte) error {
	ck, _ := h.Sys.(Checkpointer)
	hd := ckHeader{
		Version: ckVersion, Levels: len(h.Levels), N: h.Cfg.N, HFine: h.Cfg.HFine, Ghosts: h.Cfg.Ghosts,
		SymDims: h.Cfg.SymDims(), NVar: h.Sys.NVar(),
		Objects: h.Objects, ObjectLevels: h.ObjectLevels,
		LevelT: h.levelT, LevelDt: h.levelDt, LevelSteps: h.levelSteps, LevelSub: h.levelSub,
		CoarseSteps: h.coarseSteps, Checks: h.checks, AddedAt: h.addedAt,
		Moves: h.Moves, Rebuilds: h.Rebuilds, Rejected: h.Rejected,
		DtBase: h.dtBase, DtScale: h.dtScale, LastDiff: h.LastDiff, Extra: extra,
	}
	for v := 0; v < h.Sys.NVar(); v++ {
		hd.VarNames = append(hd.VarNames, h.Sys.VarName(v))
	}
	var sysData [][][]float64
	for l, lev := range h.Levels {
		var bs []ckBox
		for _, b := range lev.Boxes {
			cb := ckBox{L: l, Parent: -1, N: b.N, X0: b.X0, Off: b.Off, Sym: b.Sym,
				T: b.T, T0: b.T0, Tp: b.Tp, Dt: b.Dt, Sub: b.Sub, NSteps: b.NSteps}
			if b.Parent != nil {
				for i, p := range h.Levels[l-1].Boxes {
					if p == b.Parent {
						cb.Parent = i
					}
				}
				if cb.Parent < 0 {
					return fmt.Errorf("checkpoint: parent of a level-%d box not found", l)
				}
			}
			var sd [][]float64
			if ck != nil {
				sd = ck.CheckpointData(b)
				for _, s := range sd {
					cb.SysLens = append(cb.SysLens, len(s))
				}
			}
			sysData = append(sysData, sd)
			bs = append(bs, cb)
		}
		hd.Boxes = append(hd.Boxes, bs)
	}
	if err := gob.NewEncoder(w).Encode(&hd); err != nil {
		return err
	}
	buf := make([]byte, 8*4096)
	put := func(f []float64) error {
		for len(f) > 0 {
			n := min(len(f), 4096)
			for i, x := range f[:n] {
				binary.LittleEndian.PutUint64(buf[8*i:], math.Float64bits(x))
			}
			if _, err := w.Write(buf[:8*n]); err != nil {
				return err
			}
			f = f[n:]
		}
		return nil
	}
	k := 0
	for _, lev := range h.Levels {
		for _, b := range lev.Boxes {
			for _, st := range []grid.State{b.U, b.U0, b.Up} {
				for _, f := range st {
					if err := put(f); err != nil {
						return err
					}
				}
			}
			for _, s := range sysData[k] {
				if err := put(s); err != nil {
					return err
				}
			}
			k++
		}
	}
	return nil
}

// ReadCheckpoint replaces the state of h (built with the same Config and
// System) by the checkpoint at path and returns the caller's extra data.
func (h *Hierarchy) ReadCheckpoint(path string) ([]byte, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	r := bufio.NewReaderSize(f, 1<<22)
	var hd ckHeader
	if err := gob.NewDecoder(r).Decode(&hd); err != nil {
		return nil, fmt.Errorf("checkpoint %s: %w", path, err)
	}
	if hd.Version != ckVersion {
		return nil, fmt.Errorf("checkpoint version %d, expected %d", hd.Version, ckVersion)
	}
	switch {
	case hd.Levels != len(h.Levels), hd.N != h.Cfg.N, hd.Ghosts != h.Cfg.Ghosts,
		math.Abs(hd.HFine-h.Cfg.HFine) > 1e-12*h.Cfg.HFine, hd.SymDims != h.Cfg.SymDims():
		return nil, fmt.Errorf("checkpoint grid (%d levels, n=%d, hfine=%g, ghosts %d, symmetry %v) differs from the parameters (%d, %d, %g, %d, %v)",
			hd.Levels, hd.N, hd.HFine, hd.Ghosts, hd.SymDims, len(h.Levels), h.Cfg.N, h.Cfg.HFine, h.Cfg.Ghosts, h.Cfg.SymDims())
	case hd.NVar != h.Sys.NVar():
		return nil, fmt.Errorf("checkpoint has %d fields, the system %d", hd.NVar, h.Sys.NVar())
	}
	for v, n := range hd.VarNames {
		if h.Sys.VarName(v) != n {
			return nil, fmt.Errorf("checkpoint field %d is %s, the system's %s", v, n, h.Sys.VarName(v))
		}
	}
	ck, _ := h.Sys.(Checkpointer)
	if rg, ok := h.Sys.(Regridder); ok {
		for _, b := range h.AllBoxes() {
			rg.DropBox(b)
		}
	}
	buf := make([]byte, 8*4096)
	get := func(f []float64) error {
		for len(f) > 0 {
			n := min(len(f), 4096)
			if _, err := io.ReadFull(r, buf[:8*n]); err != nil {
				return err
			}
			for i := range f[:n] {
				f[i] = math.Float64frombits(binary.LittleEndian.Uint64(buf[8*i:]))
			}
			f = f[n:]
		}
		return nil
	}
	nv, na := h.Sys.NVar(), h.Sys.NAux()
	for l, bs := range hd.Boxes {
		var boxes []*grid.Level
		for _, cb := range bs {
			b := grid.NewLevel(l, nv, na, cb.N, h.Cfg.Ghosts, h.Levels[l].H, cb.X0, cb.Sym)
			b.Off = cb.Off
			if cb.Parent >= 0 {
				b.Parent = h.Levels[l-1].Boxes[cb.Parent]
			}
			b.T, b.T0, b.Tp, b.Dt, b.Sub, b.NSteps = cb.T, cb.T0, cb.Tp, cb.Dt, cb.Sub, cb.NSteps
			for _, st := range []grid.State{b.U, b.U0, b.Up} {
				for _, fld := range st {
					if err := get(fld); err != nil {
						return nil, fmt.Errorf("checkpoint %s: %w", path, err)
					}
				}
			}
			if len(cb.SysLens) > 0 {
				sd := make([][]float64, len(cb.SysLens))
				for i, n := range cb.SysLens {
					sd[i] = make([]float64, n)
					if err := get(sd[i]); err != nil {
						return nil, fmt.Errorf("checkpoint %s: %w", path, err)
					}
				}
				if ck != nil {
					ck.RestoreData(b, sd)
				}
			}
			boxes = append(boxes, b)
		}
		h.Levels[l].Boxes = boxes
	}
	h.Objects = hd.Objects
	h.ObjectLevels = hd.ObjectLevels
	h.levelT, h.levelDt, h.levelSteps, h.levelSub = hd.LevelT, hd.LevelDt, hd.LevelSteps, hd.LevelSub
	h.coarseSteps, h.checks, h.addedAt = hd.CoarseSteps, hd.Checks, hd.AddedAt
	h.Moves, h.Rebuilds, h.Rejected = hd.Moves, hd.Rebuilds, hd.Rejected
	h.dtBase, h.dtScale, h.LastDiff = hd.DtBase, hd.DtScale, hd.LastDiff
	h.moveBuf = map[*grid.Level]grid.State{}
	h.stages, h.snap = nil, nil
	h.ellWork, h.ellMask, h.ellIdx = nil, nil, nil
	return hd.Extra, nil
}
