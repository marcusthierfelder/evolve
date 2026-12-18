// Command viewer shows 1D time evolutions in the browser: all selected
// fields stacked over a common x-axis, with play/stop and a time slider.
//
//	go run ./cmd/viewer data/puncture                 # one run
//	go run ./cmd/viewer data/puncture data/puncture_2 # overlay runs
//	go run ./cmd/viewer -port 8081 -open=false data/euler_1d
//	go run ./cmd/viewer data/euler_1d -port 8081      # flags also after the runs
//	EVOLVE_VIEWER_PORT=8081 go run ./cmd/viewer data/euler_1d
//	go run ./cmd/viewer -lan data/euler_1d            # reachable from other machines
//
// Port: -port, else $EVOLVE_VIEWER_PORT, else 8080. A port given in one of
// the two ways has to be free; the default 8080 is replaced by the next free
// port if it is busy.
//
// By default the viewer listens on 127.0.0.1 only. -lan (or -host 0.0.0.0,
// or $EVOLVE_VIEWER_HOST) makes it reachable via the IP address of this
// machine; there is no login, everyone in the network can read the runs.
//
// It reads ygraph files: "<field>.x<level>" (nr output in <run>/1d, levels
// are merged, finest wins) and "<field>.yg" (mol examples), and the time
// series "<name>.ts" (bh.ts, star.ts) and gw/*.ts (gravitational waves,
// shown grouped by file) of every run, and the VTK output of
// the plane z = 0 (<run>/vtk/xy.pvd) for the 2D view (colour map with the
// boxes and the tracks of the punctures). Several runs are drawn
// over each other in different colours, the time series as graphs over t.
// The data are re-read on every request, so a running simulation can be
// followed.
package main

import (
	"bufio"
	"embed"
	"encoding/json"
	"flag"
	"fmt"
	"log"
	"math"
	"net"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"runtime"
	"sort"
	"strconv"
	"strings"
)

//go:embed index.html
var static embed.FS

// frame is one output time of one field (levels merged).
type frame struct {
	T     float64   `json:"t"`
	X     []float64 `json:"x"`
	Y     []nfloat  `json:"y"`
	Lev   []int     `json:"lev"`   // level of every point
	Boxes []box     `json:"boxes"` // extent of every box (several per level possible)

	level int // level of a frame read from a single file
}

// box is the x-extent of the cells of one box (cell faces) on the x-axis.
type box struct {
	L  int     `json:"l"`
	H  float64 `json:"h"`
	Lo float64 `json:"lo"`
	Hi float64 `json:"hi"`
}

// nfloat is encoded as null if it is NaN or Inf.
type nfloat float64

func (f nfloat) MarshalJSON() ([]byte, error) {
	x := float64(f)
	if math.IsNaN(x) || math.IsInf(x, 0) {
		return []byte("null"), nil
	}
	return strconv.AppendFloat(nil, x, 'g', -1, 64), nil
}

type run struct {
	Name   string              `json:"name"`
	Fields map[string][]*frame `json:"fields"`
	Series map[string]*series  `json:"series"` // time series by column name
}

// series is one column of a time series file over t.
type series struct {
	T []float64 `json:"t"`
	Y []nfloat  `json:"y"`
}

// readTS reads a time series file with a header "# 1:t 2:name ...". The
// columns after t are returned by name.
func readTS(path string) (map[string]*series, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var names []string
	var cols []*series
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	for sc.Scan() {
		line := strings.TrimSpace(sc.Text())
		if line == "" {
			continue
		}
		if line[0] == '#' {
			if names == nil {
				for _, w := range strings.Fields(line[1:]) {
					if _, n, ok := strings.Cut(w, ":"); ok {
						w = n
					}
					names = append(names, w)
				}
			}
			continue
		}
		fs := strings.Fields(line)
		if cols == nil {
			cols = make([]*series, len(fs))
			for i := range cols {
				cols[i] = &series{}
			}
		}
		if len(fs) != len(cols) { // line still being written
			continue
		}
		t, err := strconv.ParseFloat(fs[0], 64)
		if err != nil {
			continue
		}
		for i := 1; i < len(fs); i++ {
			y, err := strconv.ParseFloat(fs[i], 64)
			if err != nil {
				y = math.NaN()
			}
			cols[i].T = append(cols[i].T, t)
			cols[i].Y = append(cols[i].Y, nfloat(y))
		}
	}
	out := map[string]*series{}
	for i := 1; i < len(cols); i++ {
		name := fmt.Sprintf("col%d", i+1)
		if i < len(names) {
			name = names[i]
		}
		out[name] = cols[i]
	}
	return out, sc.Err()
}

var fileRe = regexp.MustCompile(`^(.+)\.(x(\d+)|yg)$`)

// readYgraph parses all time blocks of a ygraph file.
func readYgraph(path string) ([]*frame, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []*frame
	var cur *frame
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	for sc.Scan() {
		line := strings.TrimSpace(sc.Text())
		switch {
		case line == "" || line[0] == '#':
		case strings.HasPrefix(line, "\"Time") || strings.HasPrefix(line, "Time"):
			_, v, _ := strings.Cut(line, "=")
			t, err := strconv.ParseFloat(strings.Trim(strings.TrimSpace(v), "\""), 64)
			if err != nil {
				return nil, fmt.Errorf("%s: bad time line %q", path, line)
			}
			cur = &frame{T: t}
			out = append(out, cur)
		case cur != nil:
			fs := strings.Fields(line)
			if len(fs) < 2 {
				continue
			}
			x, e1 := strconv.ParseFloat(fs[0], 64)
			y, e2 := strconv.ParseFloat(fs[1], 64)
			if e1 != nil || e2 != nil {
				continue
			}
			cur.X = append(cur.X, x)
			cur.Y = append(cur.Y, nfloat(y))
		}
	}
	// a block that is still being written may be incomplete
	if n := len(out); n > 1 && len(out[n-1].X) < len(out[n-2].X) {
		out = out[:n-1]
	}
	return out, sc.Err()
}

// segments splits the (sorted) points of one level into boxes: a gap of
// more than 1.5 cells separates two boxes.
func segments(xs []float64, l int) []box {
	if len(xs) == 0 {
		return nil
	}
	h := math.Inf(1)
	for i := 1; i < len(xs); i++ {
		if d := xs[i] - xs[i-1]; d > 0 {
			h = math.Min(h, d)
		}
	}
	if math.IsInf(h, 1) {
		h = 0
	}
	var bs []box
	start := 0
	for i := 1; i <= len(xs); i++ {
		if i == len(xs) || xs[i]-xs[i-1] > 1.5*h {
			bs = append(bs, box{L: l, H: h, Lo: xs[start] - h/2, Hi: xs[i-1] + h/2})
			start = i
		}
	}
	return bs
}

// merge combines the levels (index = level) of one field: for every time,
// points of finer levels replace coarser points in the x-ranges of their
// boxes. A level may have several boxes, or none at some times (adaptive
// refinement); only the last time is skipped while levels are missing
// (output still being written).
func merge(levels map[int][]*frame) []*frame {
	ls := make([]int, 0, len(levels))
	for l := range levels {
		ls = append(ls, l)
	}
	sort.Sort(sort.Reverse(sort.IntSlice(ls)))
	byTime := map[float64][]*frame{}
	var times []float64
	for _, l := range ls { // finest first
		for _, fr := range levels[l] {
			fr.level = l
			if _, ok := byTime[fr.T]; !ok {
				times = append(times, fr.T)
			}
			byTime[fr.T] = append(byTime[fr.T], fr)
		}
	}
	sort.Float64s(times)
	var out []*frame
	for ti, t := range times {
		frs := byTime[t] // finest first
		if ti == len(times)-1 && len(frs) < len(ls) && len(times) > 1 {
			continue
		}
		m := &frame{T: t}
		type pt struct {
			x float64
			y nfloat
			l int
		}
		var pts []pt
		var covered []box // boxes of the finer levels
		for _, fr := range frs {
			if len(fr.X) == 0 {
				continue
			}
			idx := make([]int, len(fr.X))
			for i := range idx {
				idx[i] = i
			}
			sort.Slice(idx, func(a, b int) bool { return fr.X[idx[a]] < fr.X[idx[b]] })
			xs := make([]float64, len(idx))
			for k, i := range idx {
				xs[k] = fr.X[i]
			}
		points:
			for _, i := range idx {
				x := fr.X[i]
				for _, c := range covered {
					if x > c.Lo && x < c.Hi {
						continue points
					}
				}
				pts = append(pts, pt{x, fr.Y[i], fr.level})
			}
			bs := segments(xs, fr.level)
			m.Boxes = append(m.Boxes, bs...)
			covered = append(covered, bs...)
		}
		sort.Slice(pts, func(i, j int) bool { return pts[i].x < pts[j].x })
		sort.SliceStable(m.Boxes, func(i, j int) bool {
			if m.Boxes[i].L != m.Boxes[j].L {
				return m.Boxes[i].L < m.Boxes[j].L
			}
			return m.Boxes[i].Lo < m.Boxes[j].Lo
		})
		for _, p := range pts {
			m.X = append(m.X, p.x)
			m.Y = append(m.Y, p.y)
			m.Lev = append(m.Lev, p.l)
		}
		out = append(out, m)
	}
	return out
}

func loadRun(dir string) (*run, error) {
	search := []string{dir, filepath.Join(dir, "1d")}
	levels := map[string]map[int][]*frame{}
	found := false
	for _, d := range search {
		ents, err := os.ReadDir(d)
		if err != nil {
			continue
		}
		for _, e := range ents {
			m := fileRe.FindStringSubmatch(e.Name())
			if m == nil || e.IsDir() {
				continue
			}
			lev := 0
			if m[3] != "" {
				lev, _ = strconv.Atoi(m[3])
			}
			frs, err := readYgraph(filepath.Join(d, e.Name()))
			if err != nil {
				return nil, err
			}
			if levels[m[1]] == nil {
				levels[m[1]] = map[int][]*frame{}
			}
			levels[m[1]][lev] = frs
			found = true
		}
	}
	r := &run{Name: filepath.Base(filepath.Clean(dir)), Fields: map[string][]*frame{}, Series: map[string]*series{}}
	tsFiles, _ := filepath.Glob(filepath.Join(dir, "*.ts"))
	sort.Strings(tsFiles)
	gwFiles, _ := filepath.Glob(filepath.Join(dir, "gw", "*.ts"))
	sort.Strings(gwFiles)
	nMain := len(tsFiles)
	tsFiles = append(tsFiles, gwFiles...)
	for fi, p := range tsFiles {
		cols, err := readTS(p)
		if err != nil {
			return nil, err
		}
		file := strings.TrimSuffix(filepath.Base(p), ".ts")
		for name, c := range cols {
			if fi >= nMain { // gw/<file>.ts: grouped by file in the sidebar
				name = file + "/" + name
			}
			if _, dup := r.Series[name]; dup { // same column in two files
				name = file + "/" + name
			}
			r.Series[name] = c
			found = true
		}
	}
	if !found {
		return nil, fmt.Errorf("no ygraph files (*.x<level>, *.yg) in %s or %s/1d and no *.ts in %s", dir, dir, dir)
	}
	for name, ls := range levels {
		r.Fields[name] = merge(ls)
	}
	return r, nil
}

func main() {
	const envPort = "EVOLVE_VIEWER_PORT"
	const envHost = "EVOLVE_VIEWER_HOST"
	port := flag.Int("port", 8080, "HTTP port (default: $"+envPort+", else 8080 or the next free one)")
	host := flag.String("host", "127.0.0.1", "address to listen on (default: $"+envHost+", else 127.0.0.1 = this machine only; 0.0.0.0 = all interfaces)")
	lan := flag.Bool("lan", false, "reachable from other machines (same as -host 0.0.0.0)")
	open := flag.Bool("open", true, "open the browser")
	flag.Usage = func() {
		fmt.Fprintf(os.Stderr, "usage: viewer [flags] <rundir> [<rundir> ...]   (flags may also follow the runs)\n")
		flag.PrintDefaults()
	}
	// flags anywhere: parse, take the next run directory, parse the rest
	var dirs []string
	flag.Parse()
	for flag.NArg() > 0 {
		dirs = append(dirs, flag.Arg(0))
		flag.CommandLine.Parse(flag.Args()[1:])
	}
	if len(dirs) == 0 {
		flag.Usage()
		os.Exit(2)
	}
	explicit := false
	flag.Visit(func(f *flag.Flag) { explicit = explicit || f.Name == "port" })
	if v := os.Getenv(envPort); v != "" && !explicit {
		p, err := strconv.Atoi(v)
		if err != nil || p <= 0 || p > 65535 {
			log.Fatalf("%s=%q is not a port", envPort, v)
		}
		*port, explicit = p, true
	}
	hostSet := false
	flag.Visit(func(f *flag.Flag) { hostSet = hostSet || f.Name == "host" })
	if v := os.Getenv(envHost); v != "" && !hostSet {
		*host = v
	}
	if *lan {
		*host = "0.0.0.0"
	}
	if *port <= 0 || *port > 65535 {
		log.Fatalf("-port %d is not a port", *port)
	}
	for _, d := range dirs {
		if _, err := loadRun(d); err != nil {
			log.Fatal(err)
		}
	}

	http.Handle("/", http.FileServer(http.FS(static)))
	http.HandleFunc("/api/xy", serveXY(dirs))
	http.HandleFunc("/api/data", func(w http.ResponseWriter, _ *http.Request) {
		var runs []*run
		for _, d := range dirs {
			r, err := loadRun(d)
			if err != nil {
				http.Error(w, err.Error(), http.StatusInternalServerError)
				return
			}
			runs = append(runs, r)
		}
		// equal base names (data/a/run, data/b/run): show the given paths
		seen := map[string]int{}
		for _, r := range runs {
			seen[r.Name]++
		}
		for i, r := range runs {
			if seen[r.Name] > 1 {
				r.Name = filepath.Clean(dirs[i])
			}
		}
		w.Header().Set("Content-Type", "application/json")
		if err := json.NewEncoder(w).Encode(runs); err != nil {
			log.Print(err)
		}
	})

	// an explicitly given port has to work; otherwise the next free port
	// after the default is taken (8080 is often used by other programs)
	ln, err := net.Listen("tcp", net.JoinHostPort(*host, strconv.Itoa(*port)))
	for p := *port + 1; err != nil && !explicit && p < *port+50; p++ {
		ln, err = net.Listen("tcp", net.JoinHostPort(*host, strconv.Itoa(p)))
	}
	if err != nil {
		log.Fatal(err)
	}
	if !explicit && ln.Addr().(*net.TCPAddr).Port != *port {
		fmt.Printf("port %d is in use, taking %d\n", *port, ln.Addr().(*net.TCPAddr).Port)
	}
	lport := ln.Addr().(*net.TCPAddr).Port
	ip := ln.Addr().(*net.TCPAddr).IP
	url := fmt.Sprintf("http://%s/", ln.Addr())
	if ip.IsUnspecified() { // all interfaces: show the addresses of this machine
		url = fmt.Sprintf("http://127.0.0.1:%d/", lport)
		for _, a := range lanAddrs() {
			fmt.Printf("reachable at http://%s/\n", net.JoinHostPort(a, strconv.Itoa(lport)))
		}
	}
	fmt.Printf("viewer for %s at %s  (Ctrl-C to stop)\n", strings.Join(dirs, ", "), url)
	if *open {
		cmd := "xdg-open"
		if runtime.GOOS == "darwin" {
			cmd = "open"
		}
		exec.Command(cmd, url).Start()
	}
	log.Fatal(http.Serve(ln, nil))
}

// lanAddrs returns the IPv4 addresses of the network interfaces that are up
// (without loopback).
func lanAddrs() []string {
	var out []string
	ifs, _ := net.Interfaces()
	for _, i := range ifs {
		if i.Flags&net.FlagUp == 0 || i.Flags&net.FlagLoopback != 0 {
			continue
		}
		as, _ := i.Addrs()
		for _, a := range as {
			if n, ok := a.(*net.IPNet); ok && n.IP.To4() != nil {
				out = append(out, n.IP.String())
			}
		}
	}
	return out
}
