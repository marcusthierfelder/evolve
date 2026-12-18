package output

import (
	"bufio"
	"bytes"
	"os"
	"path/filepath"
	"strconv"
	"strings"
)

// Continuing a run from a checkpoint at time t: the output files of the
// run are cut back to t (data written after the checkpoint, before the run
// was interrupted, would otherwise appear twice) and then appended to.

// truncateTS keeps the header and the rows with time <= t of a time series.
func truncateTS(path string, t float64) error {
	src, err := os.ReadFile(path)
	if err != nil {
		if os.IsNotExist(err) {
			return nil
		}
		return err
	}
	var out bytes.Buffer
	sc := bufio.NewScanner(bytes.NewReader(src))
	sc.Buffer(make([]byte, 1<<20), 1<<26)
	for sc.Scan() {
		line := sc.Text()
		if f := strings.Fields(line); len(f) > 0 && !strings.HasPrefix(line, "#") {
			if x, err := strconv.ParseFloat(f[0], 64); err == nil && x > t {
				break
			}
		}
		out.WriteString(line)
		out.WriteByte('\n')
	}
	return os.WriteFile(path, out.Bytes(), 0o644)
}

// truncateYGraph keeps the blocks with "Time = t'" <= t of a 1D file.
func truncateYGraph(path string, t float64) error {
	src, err := os.ReadFile(path)
	if err != nil {
		return err
	}
	var out bytes.Buffer
	sc := bufio.NewScanner(bytes.NewReader(src))
	sc.Buffer(make([]byte, 1<<20), 1<<26)
	for sc.Scan() {
		line := sc.Text()
		if strings.HasPrefix(line, "\"Time =") {
			s := strings.TrimSpace(strings.TrimPrefix(line, "\"Time ="))
			if x, err := strconv.ParseFloat(s, 64); err == nil && x > t {
				break
			}
		}
		out.WriteString(line)
		out.WriteByte('\n')
	}
	return os.WriteFile(path, out.Bytes(), 0o644)
}

// ResumeTimeSeries cuts the time series at path back to time t and opens
// it for appending (a missing file is created with the header).
func ResumeTimeSeries(path string, columns []string, t float64) (*TimeSeries, error) {
	if _, err := os.Stat(path); os.IsNotExist(err) {
		return NewTimeSeries(path, columns)
	}
	if err := truncateTS(path, t); err != nil {
		return nil, err
	}
	f, err := os.OpenFile(path, os.O_WRONLY|os.O_APPEND, 0o644)
	if err != nil {
		return nil, err
	}
	return &TimeSeries{f: f, w: bufio.NewWriter(f)}, nil
}

// ResumeLines cuts the 1D files in dir back to time t and appends to them.
func ResumeLines(dir string, fields []string, t float64) (*Lines, error) {
	o, err := NewLines(dir, fields)
	if err != nil {
		return nil, err
	}
	ents, _ := os.ReadDir(dir)
	for _, e := range ents {
		if e.IsDir() {
			continue
		}
		if err := truncateYGraph(filepath.Join(dir, e.Name()), t); err != nil {
			return nil, err
		}
	}
	o.fs.appendMode = true
	return o, nil
}

// Times returns the output times written so far (for a checkpoint).
func (o *VTK) Times() []float64 { return append([]float64(nil), o.times...) }

// Resume continues the VTK series after a checkpoint: times are the output
// times up to the checkpoint (later files are overwritten).
func (o *VTK) Resume(times []float64) error {
	o.times = append([]float64(nil), times...)
	return o.writePVD()
}
