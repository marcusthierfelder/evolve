// Command gw evaluates the gravitational waves extracted by nr
// (<run>/gw/psi4_r<R>.ts, parameter gw_radii): strain by fixed-frequency
// integration, radiated energy, angular momentum and linear momentum
// (recoil), for every extraction radius.
//
//	go run ./cmd/gw data/orbit_bbh_small
//	go run ./cmd/gw -omega0 0.04 -junk 80 data/orbit_bbh_small
//
// Writes <run>/gw/strain_r<R>.ts (t, h_22, |h_22|, GW phase and frequency
// of the (2,2) mode, energy flux, E, J_z, P radiated since t = R + junk)
// and <run>/gw/h_r<R>.ts (r·h_lm of all modes), and prints a summary.
// The modes are r·ψ_lm; t is the coordinate time of the simulation (no
// tortoise-coordinate retardation).
package main

import (
	"bufio"
	"flag"
	"fmt"
	"log"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"regexp"
	"sort"
	"strconv"
	"strings"

	"github.com/marcusthierfelder/evolve/nr/gw"
)

func main() {
	omega0 := flag.Float64("omega0", 0, "FFI cutoff frequency of the (2,2) mode, scaled by |m|/2 for the other modes (0: 0.75 × the initial GW frequency)")
	junk := flag.Float64("junk", 50, "the fluxes are integrated from t = R + junk on (junk radiation of the initial data before)")
	mass := flag.Float64("M", 1, "total mass for the kick velocity (v = |P|/M)")
	flag.Usage = func() {
		fmt.Fprintf(os.Stderr, "usage: gw [flags] <rundir>\n")
		flag.PrintDefaults()
	}
	flag.Parse()
	if flag.NArg() != 1 {
		flag.Usage()
		os.Exit(2)
	}
	files, _ := filepath.Glob(filepath.Join(flag.Arg(0), "gw", "psi4_r*.ts"))
	if len(files) == 0 {
		log.Fatalf("no %s (set gw_radii in the parameter file)", filepath.Join(flag.Arg(0), "gw", "psi4_r*.ts"))
	}
	re := regexp.MustCompile(`psi4_r([0-9.eE+-]+)\.ts$`)
	sort.Slice(files, func(i, j int) bool { return radius(re, files[i]) < radius(re, files[j]) })
	for _, f := range files {
		if err := process(f, radius(re, f), *omega0, *junk, *mass); err != nil {
			log.Fatal(err)
		}
	}
}

func radius(re *regexp.Regexp, f string) float64 {
	m := re.FindStringSubmatch(f)
	if m == nil {
		return 0
	}
	r, _ := strconv.ParseFloat(m[1], 64)
	return r
}

// readModes reads t and the complex modes of a psi4 file.
func readModes(path string) ([]float64, []gw.Mode, [][]complex128, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, nil, err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<24)
	var modes []gw.Mode
	var t []float64
	var data [][]complex128
	colRe := regexp.MustCompile(`psi4_l(\d+)_m(-?\d+)_re`)
	for sc.Scan() {
		line := sc.Text()
		if strings.HasPrefix(line, "#") {
			for _, m := range colRe.FindAllStringSubmatch(line, -1) {
				l, _ := strconv.Atoi(m[1])
				mm, _ := strconv.Atoi(m[2])
				modes = append(modes, gw.Mode{L: l, M: mm})
			}
			data = make([][]complex128, len(modes))
			continue
		}
		fs := strings.Fields(line)
		if len(fs) != 1+2*len(modes) {
			continue // incomplete last line of a running simulation
		}
		v := make([]float64, len(fs))
		for i, s := range fs {
			if v[i], err = strconv.ParseFloat(s, 64); err != nil {
				return nil, nil, nil, fmt.Errorf("%s: %v", path, err)
			}
		}
		t = append(t, v[0])
		for k := range modes {
			data[k] = append(data[k], complex(v[1+2*k], v[2+2*k]))
		}
	}
	if len(modes) == 0 || len(t) < 8 {
		return nil, nil, nil, fmt.Errorf("%s: no modes or too few times", path)
	}
	return t, modes, data, sc.Err()
}

func process(path string, R, omega0, junk, mass float64) error {
	t, modes, psi, err := readModes(path)
	if err != nil {
		return err
	}
	n := len(t)
	dt := (t[n-1] - t[0]) / float64(n-1)
	for i := 1; i < n; i++ {
		if math.Abs(t[i]-t[i-1]-dt) > 1e-6*dt {
			return fmt.Errorf("%s: times not equidistant at t=%g", path, t[i])
		}
	}
	k22 := -1
	for k, m := range modes {
		if m.L == 2 && m.M == 2 {
			k22 = k
		}
	}
	t0 := t[0] + R + junk
	// cutoff from the initial GW frequency of ψ_22
	if omega0 == 0 && k22 >= 0 {
		var ws []float64
		for i := 1; i < n; i++ {
			if t[i] < t0 || t[i] > t0+100 {
				continue
			}
			a, b := psi[k22][i-1], psi[k22][i]
			if cmplx.Abs(a) == 0 || cmplx.Abs(b) == 0 {
				continue
			}
			ws = append(ws, math.Abs(cmplx.Phase(b/a))/dt)
		}
		if len(ws) > 4 {
			sort.Float64s(ws)
			omega0 = 0.75 * ws[len(ws)/2]
		}
	}
	if omega0 <= 0 || math.IsNaN(omega0) {
		omega0 = 0.05
		fmt.Printf("r=%g: no (2,2) frequency found, -omega0 %g\n", R, omega0)
	}
	news := make([][]complex128, len(modes))
	strain := make([][]complex128, len(modes))
	for k, m := range modes {
		news[k], strain[k] = gw.FFI(psi[k], dt, omega0*math.Max(1, math.Abs(float64(m.M)))/2)
	}

	// strain_r<R>.ts
	base := strings.TrimPrefix(strings.TrimSuffix(filepath.Base(path), ".ts"), "psi4_")
	out, err := os.Create(filepath.Join(filepath.Dir(path), "strain_"+base+".ts"))
	if err != nil {
		return err
	}
	defer out.Close()
	w := bufio.NewWriter(out)
	fmt.Fprintln(w, "# 1:t 2:rh_22_re 3:rh_22_im 4:|rh_22| 5:phi_22 6:omega_22 7:dE/dt 8:E_rad 9:J_z_rad 10:P_x 11:P_y 12:P_z 13:v_kick")
	var E, J float64
	var P [3]float64
	var phase, lastPh float64
	nn := make([]complex128, len(modes))
	hh := make([]complex128, len(modes))
	var prev struct {
		dE, dJ float64
		dP     [3]float64
	}
	for i := 0; i < n; i++ {
		for k := range modes {
			nn[k], hh[k] = news[k][i], strain[k][i]
		}
		dE, dJ, dP := gw.Fluxes(modes, nn, hh)
		if t[i] >= t0 && i > 0 && t[i-1] >= t0 { // trapezoidal rule
			E += 0.5 * dt * (dE + prev.dE)
			J += 0.5 * dt * (dJ + prev.dJ)
			for d := 0; d < 3; d++ {
				P[d] += 0.5 * dt * (dP[d] + prev.dP[d])
			}
		}
		prev.dE, prev.dJ, prev.dP = dE, dJ, dP
		var h22 complex128
		var om float64
		if k22 >= 0 {
			h22 = strain[k22][i]
			ph := -cmplx.Phase(h22) // GW phase φ with h_22 ∝ e^{−iφ}
			if i > 0 {
				d := ph - lastPh
				d -= 2 * math.Pi * math.Round(d/(2*math.Pi))
				phase += d
				om = d / dt
			} else {
				phase = ph
			}
			lastPh = ph
		}
		fmt.Fprintf(w, "%.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n",
			t[i], real(h22), imag(h22), cmplx.Abs(h22), phase, om, dE, E, J, P[0], P[1], P[2],
			math.Sqrt(P[0]*P[0]+P[1]*P[1]+P[2]*P[2])/mass)
	}
	if err := w.Flush(); err != nil {
		return err
	}

	// h_r<R>.ts: all modes
	hf, err := os.Create(filepath.Join(filepath.Dir(path), "h_"+base+".ts"))
	if err != nil {
		return err
	}
	defer hf.Close()
	hw := bufio.NewWriter(hf)
	fmt.Fprint(hw, "# 1:t")
	for k, m := range modes {
		fmt.Fprintf(hw, " %d:rh_l%d_m%d_re %d:rh_l%d_m%d_im", 2+2*k, m.L, m.M, 3+2*k, m.L, m.M)
	}
	fmt.Fprintln(hw)
	for i := 0; i < n; i++ {
		fmt.Fprintf(hw, "%.10e", t[i])
		for k := range modes {
			fmt.Fprintf(hw, " %.10e %.10e", real(strain[k][i]), imag(strain[k][i]))
		}
		fmt.Fprintln(hw)
	}
	if err := hw.Flush(); err != nil {
		return err
	}
	const c = 299792.458 // km/s
	v := math.Sqrt(P[0]*P[0]+P[1]*P[1]+P[2]*P[2]) / mass
	fmt.Printf("r=%-5g t=[%g, %g] (from %g)  omega0=%.4f  E_rad=%.5f M  J_z,rad=%.5f M²  P=(%.2e, %.2e, %.2e)  kick %.1f km/s\n",
		R, t[0], t[n-1], t0, omega0, E/mass, J/(mass*mass), P[0], P[1], P[2], v*c)
	return nil
}
