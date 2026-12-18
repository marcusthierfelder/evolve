// Package par reads parameter files of the form
//
//	# comment
//	key = value        # trailing comment
//
// Values are read with typed getters that also define the defaults. Keys
// that are set but never read are reported as errors (typos), and Dump
// returns all effective parameters including defaults.
package par

import (
	"bufio"
	"fmt"
	"os"
	"sort"
	"strconv"
	"strings"
)

// File is a set of parameters.
type File struct {
	vals  map[string]string
	where map[string]string
	used  map[string]string // effective value of every read key
	order []string
	errs  []string
}

// New returns an empty parameter set.
func New() *File {
	return &File{vals: map[string]string{}, where: map[string]string{}, used: map[string]string{}}
}

// Read parses a parameter file.
func Read(path string) (*File, error) {
	f := New()
	fh, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer fh.Close()
	sc := bufio.NewScanner(fh)
	n := 0
	for sc.Scan() {
		n++
		line := sc.Text()
		if i := strings.Index(line, "#"); i >= 0 {
			line = line[:i]
		}
		line = strings.TrimSpace(line)
		if line == "" {
			continue
		}
		k, v, ok := strings.Cut(line, "=")
		if !ok {
			return nil, fmt.Errorf("%s:%d: expected key = value", path, n)
		}
		if err := f.set(strings.TrimSpace(k), strings.TrimSpace(v), fmt.Sprintf("%s:%d", path, n)); err != nil {
			return nil, err
		}
	}
	return f, sc.Err()
}

func (f *File) set(k, v, where string) error {
	if k == "" {
		return fmt.Errorf("%s: empty key", where)
	}
	if _, ok := f.vals[k]; !ok {
		f.order = append(f.order, k)
	}
	f.vals[k] = v
	f.where[k] = where
	return nil
}

// Set sets (or overrides) a parameter given as "key=value".
func (f *File) Set(kv string) error {
	k, v, ok := strings.Cut(kv, "=")
	if !ok {
		return fmt.Errorf("expected key=value, got %q", kv)
	}
	return f.set(strings.TrimSpace(k), strings.TrimSpace(v), "command line")
}

func (f *File) get(key, def string) (string, bool) {
	v, ok := f.vals[key]
	if !ok {
		v = def
	}
	f.used[key] = v
	return v, ok
}

func (f *File) fail(key, v, typ string) {
	f.errs = append(f.errs, fmt.Sprintf("%s: %s = %q is not a valid %s", f.where[key], key, v, typ))
}

// String returns a string parameter.
func (f *File) String(key, def string) string {
	v, _ := f.get(key, def)
	return v
}

// Float returns a float parameter.
func (f *File) Float(key string, def float64) float64 {
	v, ok := f.get(key, strconv.FormatFloat(def, 'g', -1, 64))
	if !ok {
		return def
	}
	x, err := strconv.ParseFloat(v, 64)
	if err != nil {
		// allow simple fractions like 1/32
		if a, b, ok := strings.Cut(v, "/"); ok {
			fa, e1 := strconv.ParseFloat(strings.TrimSpace(a), 64)
			fb, e2 := strconv.ParseFloat(strings.TrimSpace(b), 64)
			if e1 == nil && e2 == nil && fb != 0 {
				return fa / fb
			}
		}
		f.fail(key, v, "number")
		return def
	}
	return x
}

// Int returns an integer parameter.
func (f *File) Int(key string, def int) int {
	v, ok := f.get(key, strconv.Itoa(def))
	if !ok {
		return def
	}
	x, err := strconv.Atoi(v)
	if err != nil {
		f.fail(key, v, "integer")
		return def
	}
	return x
}

// Bool returns a boolean parameter (yes/no, true/false, on/off, 1/0).
func (f *File) Bool(key string, def bool) bool {
	d := "no"
	if def {
		d = "yes"
	}
	v, ok := f.get(key, d)
	if !ok {
		return def
	}
	switch strings.ToLower(v) {
	case "yes", "true", "on", "1":
		return true
	case "no", "false", "off", "0":
		return false
	}
	f.fail(key, v, "boolean (yes/no)")
	return def
}

// Strings returns a list separated by commas and/or spaces.
func (f *File) Strings(key, def string) []string {
	v, _ := f.get(key, def)
	return strings.FieldsFunc(v, func(r rune) bool { return r == ',' || r == ' ' || r == '\t' })
}

// Err reports invalid values and keys that were set but never read.
func (f *File) Err() error {
	errs := append([]string(nil), f.errs...)
	for _, k := range f.order {
		if _, ok := f.used[k]; !ok {
			errs = append(errs, fmt.Sprintf("%s: unknown parameter %q", f.where[k], k))
		}
	}
	if len(errs) > 0 {
		return fmt.Errorf("parameter errors:\n  %s", strings.Join(errs, "\n  "))
	}
	return nil
}

// Dump returns all parameters that were read, with their effective values
// (defaults marked), in a form that can be read again.
func (f *File) Dump() string {
	keys := make([]string, 0, len(f.used))
	for k := range f.used {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	var b strings.Builder
	for _, k := range keys {
		mark := ""
		if _, ok := f.vals[k]; !ok {
			mark = "    # default"
		}
		fmt.Fprintf(&b, "%-20s = %s%s\n", k, f.used[k], mark)
	}
	return b.String()
}
