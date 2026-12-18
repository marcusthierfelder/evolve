// Command nr runs a numerical-relativity simulation described by a
// parameter file:
//
//	go run ./cmd/nr configs/puncture.par
//	go run ./cmd/nr configs/puncture.par tend=50 amr_hfine=1/32
//
// Every run gets its directory <datadir>/<name> containing a copy of the
// parameter file, all effective parameters, run information, the log, the
// data and the last checkpoint. If it exists, the program asks (or -start
// says) whether to start anew (its contents are deleted), in a new
// directory <name>_N, or to continue from the checkpoint:
//
//	go run ./cmd/nr -start=continue configs/orbit_bbh_small.par tend=800
package main

import (
	"bufio"
	"encoding/json"
	"flag"
	"fmt"
	"io"
	"log"
	"math"
	"os"
	"os/exec"
	"os/signal"
	"path/filepath"
	"runtime"
	"runtime/pprof"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/marcusthierfelder/evolve/nr/amr"
	"github.com/marcusthierfelder/evolve/nr/bssn"
	"github.com/marcusthierfelder/evolve/nr/grhd"
	"github.com/marcusthierfelder/evolve/nr/grid"
	"github.com/marcusthierfelder/evolve/nr/gw"
	"github.com/marcusthierfelder/evolve/nr/output"
	"github.com/marcusthierfelder/evolve/nr/par"
)

func main() {
	workers := flag.Int("workers", 0, "number of worker goroutines (0 = all CPUs)")
	cpuprof := flag.String("cpuprofile", "", "write a CPU profile to this file")
	start := flag.String("start", "", "if the run directory exists: new (delete it) | newdir (<name>_N) | continue (from the last checkpoint); default: ask")
	sshTarget := flag.String("ssh", "", "run on another machine: user@host[:port] (key authentication); the data directory stays local and is mirrored")
	sshDir := flag.String("ssh-dir", "/tmp/evolve-remote", "-ssh: working directory on the remote machine (relative paths: below the remote home)")
	sshSync := flag.Duration("ssh-sync", 30*time.Second, "-ssh: interval of mirroring the run directory")
	sshCk := flag.Bool("ssh-checkpoint", false, "-ssh: also mirror the checkpoint (large)")
	sshOpts := flag.String("ssh-opt", "", "-ssh: extra ssh options, comma separated (e.g. IdentityFile=~/.ssh/id_work)")
	sshAttach := flag.Bool("ssh-attach", false, "-ssh: follow and mirror a run that is already running there")
	sshStop := flag.Bool("ssh-stop", false, "-ssh: stop the run there (with a checkpoint) and mirror it")
	flag.Usage = func() {
		fmt.Fprintf(os.Stderr, "usage: nr [flags] <parfile> [key=value ...]   (flags may also follow the parfile)\n")
		flag.PrintDefaults()
	}
	// flags anywhere: parse, take the next positional argument, parse the rest
	var args []string
	flag.Parse()
	for flag.NArg() > 0 {
		args = append(args, flag.Arg(0))
		flag.CommandLine.Parse(flag.Args()[1:])
	}
	if len(args) < 1 {
		flag.Usage()
		os.Exit(2)
	}
	grid.SetWorkers(*workers)

	parfile := args[0]
	p, err := par.Read(parfile)
	if err != nil {
		log.Fatal(err)
	}
	for _, kv := range args[1:] {
		if err := p.Set(kv); err != nil {
			log.Fatal(err)
		}
	}
	if *sshTarget != "" {
		o := remoteOpts{Target: *sshTarget, Dir: *sshDir, Sync: *sshSync, Checkpoint: *sshCk, SSHOpts: *sshOpts,
			Attach: *sshAttach, Stop: *sshStop, Workers: *workers, Start: *start}
		if err := runRemote(o, p, parfile, args[1:]); err != nil {
			log.Fatal(err)
		}
		return
	}
	if *sshAttach || *sshStop {
		log.Fatal("-ssh-attach/-ssh-stop need -ssh user@host")
	}
	if err := run(p, parfile, *cpuprof, *start); err != nil {
		if err == errStopped {
			os.Exit(exitStopped)
		}
		log.Fatal(err)
	}
}

func vec3(p *par.File, key, def string) ([3]float64, error) {
	s := p.Strings(key, def)
	var v [3]float64
	if len(s) != 3 {
		return v, fmt.Errorf("%s needs 3 numbers", key)
	}
	for i := range v {
		x, err := strconv.ParseFloat(s[i], 64)
		if err != nil {
			return v, fmt.Errorf("%s: %v", key, err)
		}
		v[i] = x
	}
	return v, nil
}

func run(p *par.File, parfile, cpuprof, startMode string) error {
	// ---------------------------------------------------------------- params
	name := p.String("name", strings.TrimSuffix(filepath.Base(parfile), filepath.Ext(parfile)))
	datadir := p.String("datadir", "data")
	tend := p.Float("tend", 100)
	// checkpoints (only the last one is kept): every checkpoint_dt of
	// simulation time and/or every checkpoint_wall minutes, at the end and
	// on Ctrl-C / SIGTERM
	ckDt := p.Float("checkpoint_dt", 0)
	ckWall := p.Float("checkpoint_wall", 30)
	ckEnd := p.Bool("checkpoint_end", true)

	bp := bssn.DefaultParams()
	bp.MuS = p.Float("gauge_mus", bp.MuS)
	bp.Eta = p.Float("gauge_eta", bp.Eta)
	bp.BDriver = p.Bool("gauge_bdriver", bp.BDriver)
	bp.ShiftAdv = p.Bool("gauge_shift_advection", bp.ShiftAdv)
	bp.LapseAdv = p.Bool("gauge_lapse_advection", bp.LapseAdv)
	bp.Diss = p.Float("bssn_diss", bp.Diss)
	bp.ChiFloor = p.Float("bssn_chi_floor", bp.ChiFloor)
	bp.Order = p.Int("bssn_order", 4)
	if bp.Order != 4 && bp.Order != 6 {
		return fmt.Errorf("bssn_order must be 4 or 6")
	}
	etaDtMax := p.Float("gauge_eta_dt_max", 1.0)

	idKind := p.String("initial_data", "puncture") // puncture | bowen_york | tov | tov_puncture | bns
	// bowen_york: punctures at (±binary_sep/2, 0, 0) with momenta ±(0, bbh_p, 0)
	// (0: quasi-circular from the 2PN ADM Hamiltonian) and spins (0, 0, bbh_spin_z)
	bbhP := p.Float("bbh_p", 0)
	bbhSz := p.Float("bbh_spin_z", 0)
	bnsP := p.Float("bns_p", 0) // momentum of each star (0: 2PN quasi-circular)
	mass := p.Float("punc_mass", 1)
	ppos, err := vec3(p, "punc_pos", "0 0 0")
	if err != nil {
		return err
	}
	lapse0 := p.String("punc_lapse", "one")
	// two equal objects at (±binary_sep/2, 0, 0) (head-on collision from rest)
	sep := p.Float("binary_sep", 0)
	// tov_puncture: star at tov_pos, puncture at punc_pos
	spos, err := vec3(p, "tov_pos", "0 0 0")
	if err != nil {
		return err
	}
	moving := p.Int("amr_moving_levels", 0)
	center, err := vec3(p, "amr_center", "0 0 0")
	if err != nil {
		return err
	}
	symName := p.String("amr_symmetry", "")
	adaptTol := p.Float("amr_adapt_tol", 0)
	adaptEvery := p.Int("amr_adapt_every", 8)
	adaptVars := p.Strings("amr_adapt_vars", "alpha bssn_chi")
	octant := p.Bool("amr_octant", true)

	// matter (initial_data = tov)
	eos, eosErr := grhd.ParseEoS(p.String("grhd_eos", "poly"), p.Float("grhd_eos_K", 100), p.Float("grhd_eos_gamma", 2))
	recon, reconErr := grhd.ParseRecon(p.String("grhd_recon", "mc2"))
	flux, fluxErr := grhd.ParseFlux(p.String("grhd_flux", "hlle"))
	fatm := p.Float("grhd_atm_fatm", 1e-10)
	fthr := p.Float("grhd_atm_fthr", 100)
	excChi := p.Float("grhd_excision_chi", 0)
	rhoC := p.Float("tov_rhoc", 1.28e-3)
	tovMass := p.Float("tov_mass", 0) // > 0: rescale K and rho_c such that M = tov_mass
	vpert := p.Float("tov_vpert", 0)
	cowling := p.Bool("cowling", false)
	for _, e := range []error{eosErr, reconErr, fluxErr} {
		if e != nil {
			return e
		}
	}
	mixed := idKind == "tov_puncture"       // neutron star + black hole
	bns := idKind == "bns"                  // two stars on an orbit
	star := idKind == "tov" || mixed || bns // with matter
	by := idKind == "bowen_york"
	if !star && idKind != "puncture" && !by {
		return fmt.Errorf("unknown initial_data %q (puncture | bowen_york | tov | tov_puncture | bns)", idKind)
	}
	if bns && p.Float("binary_sep", 0) <= 0 {
		return fmt.Errorf("bns needs binary_sep > 0")
	}
	if by && p.Float("binary_sep", 0) <= 0 {
		return fmt.Errorf("bowen_york needs binary_sep > 0")
	}
	track := p.String("amr_track", map[bool]string{true: "rho", false: "shift"}[idKind == "tov" || bns]) // shift | rho | alpha
	if track != "shift" && track != "rho" && track != "alpha" {
		return fmt.Errorf("unknown amr_track %q (shift | rho | alpha)", track)
	}
	if track == "rho" && !star {
		return fmt.Errorf("amr_track = rho needs matter")
	}
	binary := sep != 0
	centers := [][3]float64{ppos}
	object := ppos
	if idKind == "tov" || bns {
		centers, object = [][3]float64{spos}, spos
	}
	if mixed {
		if sep != 0 {
			return fmt.Errorf("tov_puncture: give tov_pos and punc_pos instead of binary_sep")
		}
		centers = [][3]float64{spos}
		object = ppos // the moving boxes follow the black hole
	}
	if binary {
		if sep < 0 {
			return fmt.Errorf("binary_sep must be > 0")
		}
		if ppos != [3]float64{} {
			return fmt.Errorf("binary_sep: the objects are placed at (±sep/2, 0, 0), punc_pos must be 0")
		}
		centers = [][3]float64{{sep / 2, 0, 0}, {-sep / 2, 0, 0}}
		object = centers[0]
	}

	cfg := amr.Config{
		Levels:   p.Int("amr_levels", 7),
		N:        p.Int("amr_n", 48),
		HFine:    p.Float("amr_hfine", 1.0/16),
		Ghosts:   p.Int("amr_ghosts", bssn.Ghosts(bp.Order)),
		Octant:   octant,
		Courant:  p.Float("courant", 0.5),
		Center:   ppos,
		Tracking: track == "shift",
		Moving:   moving,
		Objects:  [][3]float64{object},

		Integrator: p.String("integrator", "rk4"),
		Tol:        p.Float("rk45_tol", 1e-6),
	}
	switch symName {
	case "":
	case "octant":
		cfg.Octant = true
	case "quadrant":
		cfg.Octant, cfg.Quadrant = false, true
	case "bitant":
		cfg.Octant, cfg.Bitant = false, true
	case "none":
		cfg.Octant = false
	default:
		return fmt.Errorf("unknown amr_symmetry %q (octant | quadrant | bitant | none)", symName)
	}
	if idKind == "tov" || mixed || bns {
		cfg.Center = center
	}
	if mixed && cfg.Octant {
		return fmt.Errorf("tov_puncture: the objects are not mirror images, use amr_symmetry = quadrant (or none)")
	}
	if binary {
		// one moving box per object; with a symmetry in x the object at
		// x < 0 is the mirror image of the one at x > 0
		cfg.Center = [3]float64{}
		cfg.Objects = nil
		for _, c := range centers {
			if c[0] >= 0 || !cfg.SymDims()[0] {
				cfg.Objects = append(cfg.Objects, c)
			}
		}
	}
	if bns && (cfg.Octant || cfg.Quadrant) {
		return fmt.Errorf("bns: the momenta break the reflection symmetry in x and y, use amr_symmetry = bitant (or none)")
	}
	if by && (cfg.Octant || cfg.Quadrant) {
		return fmt.Errorf("bowen_york: the momenta break the reflection symmetry in x and y, use amr_symmetry = bitant (or none)")
	}
	if adaptTol > 0 {
		if moving == 0 {
			return fmt.Errorf("amr_adapt_tol needs moving levels (amr_moving_levels > 0)")
		}
		cfg.AdaptTol, cfg.AdaptEvery = adaptTol, adaptEvery
	}
	if idKind == "tov" && cfg.Octant && !binary && moving > 0 {
		return fmt.Errorf("a single star in octant symmetry sits at the origin, amr_moving_levels must be 0")
	}
	if cfg.Ghosts < bssn.Ghosts(bp.Order) {
		return fmt.Errorf("bssn_order=%d needs amr_ghosts >= %d", bp.Order, bssn.Ghosts(bp.Order))
	}
	if bp.Eta > 0 {
		cfg.DtMax = etaDtMax / bp.Eta
	}

	tsDt := p.Float("out_ts_dt", 0.5)
	rmin := p.Float("out_norm_rmin", 1) * mass
	l1Dt := p.Float("out_1d_dt", 10)
	def1d := "alpha bssn_chi bssn_K betax bssn_gxx bssn_Axx bssn_Gx ham"
	if star {
		def1d = "grhd_rho grhd_p grhd_vx alpha bssn_chi bssn_K betax ham"
	}
	l1Vars := p.Strings("out_1d_vars", def1d)
	xyDt := p.Float("out_xy_dt", 0)
	xyVars := p.Strings("out_xy_vars", "alpha bssn_chi bssn_K betax betay ham")
	d3Dt := p.Float("out_3d_dt", 0)
	d3Vars := p.Strings("out_3d_vars", "alpha bssn_chi bssn_K ham")
	vtk32 := p.Bool("out_vtk_float32", true)
	gwRadii := p.Strings("gw_radii", "") // extraction radii of Ψ₄ (empty: off)
	gwDt := p.Float("gw_dt", tsDt)
	gwLmax := p.Int("gw_lmax", 4)
	gwNTheta := p.Int("gw_ntheta", 24)

	if err := p.Err(); err != nil {
		return err
	}

	// ---------------------------------------------------------------- setup
	sys := bssn.New(bp)
	sys.Cowling = cowling
	var hydro *grhd.System
	var tov *grhd.TOV
	if star {
		if tovMass > 0 {
			eos, rhoC, tov, err = grhd.ScaleToMass(eos, rhoC, tovMass)
		} else {
			tov, err = grhd.SolveTOV(eos, rhoC)
		}
		if err != nil {
			return err
		}
		hydro = grhd.New(grhd.Params{EoS: eos, Recon: recon, Flux: flux, Fatm: fatm, Fthr: fthr, RhoMax: rhoC, ExcisionChi: excChi})
		sys.Matter = hydro
	}
	for _, n := range adaptVars {
		if adaptTol <= 0 {
			break
		}
		v := sys.Var(n)
		if v < 0 {
			return fmt.Errorf("amr_adapt_vars: unknown field %q", n)
		}
		cfg.AdaptVars = append(cfg.AdaptVars, v)
	}
	var byInfo string
	h, err := amr.New(cfg, sys)
	if err != nil {
		return err
	}
	// run directory: new, or continue from the last checkpoint
	dir, cont, err := chooseRunDir(datadir, name, startMode)
	if err != nil {
		return err
	}
	ckPath := filepath.Join(dir, "checkpoint", "checkpoint.bin")
	var ck ckState

	// with several objects in one (merged) box search near each of them
	trackR := 0.0
	if len(h.Objects) > 1 {
		trackR = sep / 4
	}
	switch track {
	case "rho":
		h.Tracker = amr.LocateExtremum(sys.Var("grhd_D"), 1, trackR)
	case "alpha":
		h.Tracker = amr.LocateExtremum(sys.Var("alpha"), -1, trackR)
	}
	if cont {
		extra, err := h.ReadCheckpoint(ckPath)
		if err != nil {
			return err
		}
		if err := json.Unmarshal(extra, &ck); err != nil {
			return fmt.Errorf("checkpoint: %w", err)
		}
	} else if mixed {
		h.SetInitialData(hydro.StarsPunctures(tov, sys, centers, vpert, []float64{mass}, [][3]float64{ppos}, lapse0))
	} else if bns {
		if bnsP == 0 {
			bnsP = bssn.QuasiCircularMomentum(tov.M, tov.M, sep)
		}
		stars := []grhd.BNSStar{{C: centers[0], P: [3]float64{0, bnsP, 0}}, {C: centers[1], P: [3]float64{0, -bnsP, 0}}}
		fmt.Printf("binary neutron stars: solving the Hamiltonian constraint on the %d boxes ...\n", len(h.AllBoxes()))
		t0 := time.Now()
		id, r, err := hydro.BinaryStars(tov, sys, cfg, stars, nil)
		if err != nil {
			return err
		}
		byInfo = fmt.Sprintf("binary neutron stars: centres x = ±%g (surface gap %.3f), momenta ±(0, %.6f, 0)%s,\n"+
			"  M_ADM = %.6f (2 M_TOV = %.6f), J_z = %.6f (J/M² = %.4f), max fluid speed %.4f, initial lapse: product of TOV lapses\n"+
			"  elliptic solve: %d sweeps, %.1fs",
			sep/2, sep-2*tov.RIso, bnsP, map[bool]string{true: " (2PN quasi-circular)", false: ""}[p.Float("bns_p", 0) == 0],
			r.MADM, 2*tov.M, r.J[2], r.J[2]/(r.MADM*r.MADM), r.VMax, r.Sweeps, time.Now().Round(0).Sub(t0.Round(0)).Seconds())
		h.SetInitialDataBoxes(id)
	} else if star {
		h.SetInitialData(hydro.Stars(tov, sys, centers, vpert))
	} else if by {
		if bbhP == 0 {
			bbhP = bssn.QuasiCircularMomentum(mass, mass, sep)
		}
		ps := []bssn.BYPuncture{
			{MTarget: mass, C: centers[0], P: [3]float64{0, bbhP, 0}, S: [3]float64{0, 0, bbhSz}},
			{MTarget: mass, C: centers[1], P: [3]float64{0, -bbhP, 0}, S: [3]float64{0, 0, bbhSz}},
		}
		fmt.Printf("Bowen-York data: solving the Hamiltonian constraint on the %d boxes ...\n", len(h.AllBoxes()))
		t0 := time.Now()
		id, r, err := sys.BowenYork(cfg, ps, lapse0, func(m string) {
			if !strings.Contains(m, "elliptic sweep") {
				fmt.Println("  " + m)
			}
		})
		if err != nil {
			return err
		}
		byInfo = fmt.Sprintf("Bowen-York binary: punctures at x = ±%g, momenta ±(0, %.6f, 0)%s, spins S_z = %g,\n"+
			"  puncture masses %.6f %.6f (bare %.6f %.6f), M_ADM = %.6f, J_z = %.6f (J/M² = %.4f), initial lapse %s\n"+
			"  elliptic solve: %d sweeps, %.1fs",
			sep/2, bbhP, map[bool]string{true: " (2PN quasi-circular)", false: ""}[p.Float("bbh_p", 0) == 0], bbhSz,
			r.Mpunc[0], r.Mpunc[1], r.Bare[0], r.Bare[1], r.MADM, r.J[2], r.J[2]/(r.MADM*r.MADM), lapse0,
			r.Sweeps, time.Now().Round(0).Sub(t0.Round(0)).Seconds())
		h.SetInitialDataBoxes(id)
	} else {
		ms := make([]float64, len(centers))
		for i := range ms {
			ms[i] = mass
		}
		id, err := sys.Punctures(ms, centers, lapse0)
		if err != nil {
			return err
		}
		h.SetInitialData(id)
	}
	for _, vs := range [][]string{l1Vars, xyVars, d3Vars} {
		if err := output.CheckFields(h, vs); err != nil {
			return err
		}
	}

	logFlags := os.O_WRONLY | os.O_CREATE | os.O_TRUNC
	if cont {
		logFlags = os.O_WRONLY | os.O_CREATE | os.O_APPEND
	}
	logf, err := os.OpenFile(filepath.Join(dir, "run.log"), logFlags, 0o644)
	if err != nil {
		return err
	}
	defer logf.Close()
	out := io.MultiWriter(os.Stdout, logf)
	if err := writeRunInfo(dir, parfile, p, h); err != nil {
		return err
	}
	if cont {
		fmt.Fprintf(out, "\n==== continued from the checkpoint at t=%g (%s) ====\n", h.Time(), time.Now().Format(time.RFC3339))
	}
	fmt.Fprintf(out, "run directory %s\n", dir)
	if star {
		fmt.Fprintf(out, "TOV star rho_c=%g: M=%.5f M0=%.5f R=%.4f (isotropic %.4f), eos %s K=%g Gamma=%g, %d fields%s\n",
			rhoC, tov.M, tov.M0, tov.R, tov.RIso, eos.Name(), eos.K, eos.Gamma, sys.NVar(),
			map[bool]string{true: ", Cowling", false: ""}[cowling])
		if tovMass > 0 {
			fmt.Fprintf(out, "  (tov_mass=%g: K and rho_c rescaled from %g and %g, lengths and times in units of M)\n",
				tovMass, p.Float("grhd_eos_K", 100), p.Float("tov_rhoc", 1.28e-3))
		}
		if bns && !cont {
			fmt.Fprintln(out, byInfo)
		} else if bns {
			fmt.Fprintf(out, "binary neutron stars (initial data in the first run.log section), tracking %s\n", track)
		} else if binary {
			fmt.Fprintf(out, "two stars at x = ±%g (surface gap %.4f), head-on from rest, tracking %s\n", sep/2, sep-2*tov.RIso, track)
		}
		if mixed {
			fmt.Fprintf(out, "star at %v and puncture m=%g at %v (initial lapse %s), head-on from rest, tracking %s\n",
				spos, mass, ppos, lapse0, track)
		}
	} else if by && !cont {
		fmt.Fprintln(out, byInfo)
	} else if by {
		fmt.Fprintf(out, "Bowen-York binary (initial data in the first run.log section)\n")
	} else if binary {
		fmt.Fprintf(out, "two punctures m=%g at x = ±%g (Brill-Lindquist, M=%g), initial lapse %s, %d fields\n", mass, sep/2, 2*mass, lapse0, sys.NVar())
	} else {
		fmt.Fprintf(out, "single puncture M=%g at %v, initial lapse %s, %d fields\n", mass, ppos, lapse0, sys.NVar())
	}
	fmt.Fprint(out, h.Describe())
	if adaptTol > 0 {
		fmt.Fprintf(out, "automatic refinement: every %d coarse steps, tol %g on %v (regrid.log)\n", max(adaptEvery, 1), adaptTol, adaptVars)
	}
	// changes of the box structure: on the screen and in regrid.log
	rlog, err := os.OpenFile(filepath.Join(dir, "regrid.log"), logFlags, 0o644)
	if err != nil {
		return err
	}
	defer rlog.Close()
	h.Log = func(msg string) {
		fmt.Fprintf(out, "  [regrid] %s\n", msg)
		fmt.Fprintln(rlog, msg)
	}

	if cpuprof != "" {
		f, err := os.Create(cpuprof)
		if err != nil {
			return err
		}
		pprof.StartCPUProfile(f)
		defer pprof.StopCPUProfile()
	}

	// ---------------------------------------------------------------- output
	tsName, tsCols := "bh.ts", []string{
		"t", "alpha_min", "chi_min", fmt.Sprintf("|H|_2(finest,r>%g)", rmin),
		fmt.Sprintf("|H|_inf(finest,r>%g)", rmin), fmt.Sprintf("|H|_2(level0,r>%g)", rmin),
	}
	posCols := func(base string) []string {
		var cs []string
		for i := range h.Objects {
			b := base
			if i > 0 {
				b = fmt.Sprintf("%s%d", base, i+1)
			}
			cs = append(cs, b+"_x", b+"_y", b+"_z")
		}
		return cs
	}
	tsCols = append(tsCols, posCols("punc")...)
	// orbital phase of a binary: angle of the separation vector in the xy
	// plane, unwrapped, in orbits
	twoBodies := len(h.Objects) == 2
	var phase, lastAng float64
	orbits := func() float64 {
		a, b := h.Objects[0], h.Objects[1]
		ang := math.Atan2(a[1]-b[1], a[0]-b[0])
		d := ang - lastAng
		for d > math.Pi {
			d -= 2 * math.Pi
		}
		for d < -math.Pi {
			d += 2 * math.Pi
		}
		phase += d
		lastAng = ang
		return phase / (2 * math.Pi)
	}
	if twoBodies {
		a, b := h.Objects[0], h.Objects[1]
		lastAng = math.Atan2(a[1]-b[1], a[0]-b[0])
		phase = 0
		tsCols = append(tsCols, "separation", "orbits")
	}
	if star {
		if !mixed { // with a black hole: exclude r < rmin around it
			rmin = 0
		}
		tsName, tsCols = "star.ts", append([]string{"t", "rho_c", "rho_c/rho_c(0)", "rho_max", "M0", "alpha_min",
			"|H|_2(finest)", "|H|_2(level0)"}, posCols("track")...)
		if twoBodies {
			tsCols = append(tsCols, "separation", "orbits")
		}
	}
	var ts *output.TimeSeries
	if cont {
		ts, err = output.ResumeTimeSeries(filepath.Join(dir, tsName), tsCols, h.Time()+1e-9)
	} else {
		ts, err = output.NewTimeSeries(filepath.Join(dir, tsName), tsCols)
	}
	if err != nil {
		return err
	}
	defer ts.Close()
	// gravitational waves: r·ψ_lm of Ψ₄ on spheres, gw/psi4_r<R>.ts
	var gwX *gw.Extractor
	var gwTS []*output.TimeSeries
	if len(gwRadii) > 0 {
		var radii []float64
		for _, r := range gwRadii {
			v, err := strconv.ParseFloat(r, 64)
			if err != nil || v <= 0 {
				return fmt.Errorf("gw_radii: %q is not a radius", r)
			}
			radii = append(radii, v)
		}
		src := gw.Source{NF: bssn.NEB, Fields: func(lv *grid.Level, out [][]float64) { sys.EBFields(lv, out) },
			Parity: bssn.EBParity,
			Value: func(x [3]float64, v []float64) complex128 {
				re, im := bssn.Psi4At(x, v)
				return complex(re, im)
			}}
		if gwX, err = gw.NewExtractor(h, radii, [3]float64{}, gwNTheta, gwLmax, src); err != nil {
			return err
		}
		if err := os.MkdirAll(filepath.Join(dir, "gw"), 0o755); err != nil {
			return err
		}
		cols := []string{"t"}
		for _, md := range gwX.Spheres[0].ModeList() {
			cols = append(cols, fmt.Sprintf("psi4_l%d_m%d_re", md.L, md.M), fmt.Sprintf("psi4_l%d_m%d_im", md.L, md.M))
		}
		for _, sp := range gwX.Spheres {
			path := filepath.Join(dir, "gw", fmt.Sprintf("psi4_r%g.ts", sp.R))
			var t *output.TimeSeries
			if cont {
				t, err = output.ResumeTimeSeries(path, cols, h.Time()+1e-9)
			} else {
				t, err = output.NewTimeSeries(path, cols)
			}
			if err != nil {
				return err
			}
			defer t.Close()
			gwTS = append(gwTS, t)
		}
	}
	var lines *output.Lines
	if cont {
		lines, err = output.ResumeLines(filepath.Join(dir, "1d"), l1Vars, h.Time()+1e-9)
	} else {
		lines, err = output.NewLines(filepath.Join(dir, "1d"), l1Vars)
	}
	if err != nil {
		return err
	}
	defer lines.Close()
	var vxy, v3d *output.VTK
	if xyDt > 0 {
		if vxy, err = output.NewVTK(filepath.Join(dir, "vtk"), "xy", xyVars, vtk32); err != nil {
			return err
		}
	}
	if d3Dt > 0 {
		if v3d, err = output.NewVTK(filepath.Join(dir, "vtk"), "3d", d3Vars, vtk32); err != nil {
			return err
		}
	}

	type sched struct {
		dt, next float64
		write    func() error
	}
	ialpha, ichi := sys.Var("alpha"), sys.Var("bssn_chi")
	irho := sys.AuxVar("grhd_rho")
	iD := sys.Var("grhd_D")
	field := func(v int) func(*grid.Level) []float64 { return func(b *grid.Level) []float64 { return b.U[v] } }
	aux := func(a int) func(*grid.Level) []float64 { return func(b *grid.Level) []float64 { return b.Aux[a] } }
	positions := func() []float64 {
		var ps []float64
		for _, o := range h.Objects {
			ps = append(ps, o[0], o[1], o[2])
		}
		return ps
	}
	var rc0 float64
	starTS := func() error {
		fin := h.Deepest()
		rc := atOrigin(h, aux(irho))
		if bns { // central density of the first star (at its tracked centre)
			b := h.FinestBoxAt(h.Objects[0])
			rc = b.Interp(b.Aux[irho], h.Objects[0])
		}
		var rmax float64
		for l := range h.Levels {
			rmax = math.Max(rmax, h.Max(l, aux(irho)))
		}
		l2, _ := h.Norm(fin, aux(bssn.AuxHam), rmin)
		l20, _ := h.Norm(0, aux(bssn.AuxHam), rmin)
		if rc0 == 0 {
			rc0 = rc
		}
		row := append([]float64{h.Time(), rc, rc / rc0, rmax, integral(h, iD), h.Min(fin, field(ialpha)), l2, l20}, positions()...)
		if twoBodies {
			a, b := h.Objects[0], h.Objects[1]
			row = append(row, math.Sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2])), orbits())
		}
		return ts.Append(row...)
	}
	outputs := []*sched{
		{dt: tsDt, write: func() error {
			if star {
				return starTS()
			}
			fin := h.Deepest()
			l2, li := h.Norm(fin, aux(bssn.AuxHam), rmin)
			l20, _ := h.Norm(0, aux(bssn.AuxHam), rmin)
			row := append([]float64{h.Time(), h.Min(fin, field(ialpha)), h.Min(fin, field(ichi)),
				l2, li, l20}, positions()...)
			if twoBodies {
				a, b := h.Objects[0], h.Objects[1]
				row = append(row, math.Sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2])), orbits())
			}
			return ts.Append(row...)
		}},
		{dt: l1Dt, write: func() error { return lines.Write(h) }},
	}
	if gwX != nil {
		outputs = append(outputs, &sched{dt: gwDt, write: func() error {
			for i, modes := range gwX.Extract() {
				row := []float64{h.Time()}
				for _, z := range modes {
					row = append(row, real(z), imag(z))
				}
				if err := gwTS[i].Append(row...); err != nil {
					return err
				}
			}
			return nil
		}})
	}
	if vxy != nil {
		outputs = append(outputs, &sched{dt: xyDt, write: func() error { return vxy.Write(h) }})
	}
	if v3d != nil {
		outputs = append(outputs, &sched{dt: d3Dt, write: func() error { return v3d.Write(h) }})
	}
	eps := 1e-9 * h.CoarseDt()
	doOutput := func() error {
		analysed := false
		for _, o := range outputs {
			if o.dt <= 0 || h.Time() < o.next-eps {
				continue
			}
			if !analysed {
				h.Analyse()
				analysed = true
			}
			if err := o.write(); err != nil {
				return err
			}
			for o.next <= h.Time()+eps {
				o.next += o.dt
			}
		}
		return nil
	}
	// output state for a checkpoint / restored from it
	vtks := []*output.VTK{vxy, v3d}
	saveState := func() ([]byte, error) {
		st := ckState{T: h.Time(), Rc0: rc0, Phase: phase, LastAng: lastAng}
		for _, o := range outputs {
			st.Next = append(st.Next, o.next)
		}
		for _, v := range vtks {
			var ts []float64
			if v != nil {
				ts = v.Times()
			}
			st.VTKTimes = append(st.VTKTimes, ts)
		}
		return json.Marshal(st)
	}
	if cont {
		if len(ck.Next) != len(outputs) {
			return fmt.Errorf("checkpoint: %d output schedules, now %d (output parameters changed?)", len(ck.Next), len(outputs))
		}
		for i, o := range outputs {
			o.next = ck.Next[i]
		}
		rc0, phase, lastAng = ck.Rc0, ck.Phase, ck.LastAng
		for i, v := range vtks {
			if v != nil && i < len(ck.VTKTimes) {
				if err := v.Resume(ck.VTKTimes[i]); err != nil {
					return err
				}
			}
		}
	} else if err := doOutput(); err != nil {
		return err
	}

	// ---------------------------------------------------------------- evolve
	start := time.Now()
	tStart := h.Time()
	lastPrint := start
	h.TEnd = tend
	dt0 := h.CoarseDt()
	finished := func() bool { return h.Time() >= tend-1e-9*dt0 }
	lastCk, ckWritten := time.Now(), false
	nextCk := math.Inf(1)
	if ckDt > 0 {
		nextCk = (math.Floor(h.Time()/ckDt+1e-9) + 1) * ckDt
	}
	writeCk := func() error {
		t0 := time.Now()
		extra, err := saveState()
		if err != nil {
			return err
		}
		if err := h.WriteCheckpoint(ckPath, extra); err != nil {
			return fmt.Errorf("checkpoint: %w", err)
		}
		info := fmt.Sprintf("t = %.10g\nwritten %s\n", h.Time(), time.Now().Format("2006-01-02 15:04:05"))
		os.WriteFile(filepath.Join(filepath.Dir(ckPath), "info.txt"), []byte(info), 0o644)
		fmt.Fprintf(out, "checkpoint at t=%.3f written (%.1fs)\n", h.Time(), time.Since(t0).Seconds())
		lastCk, ckWritten = time.Now(), true
		for nextCk <= h.Time()+1e-9*dt0 {
			nextCk += ckDt
		}
		return nil
	}
	// Ctrl-C / SIGTERM: checkpoint at the end of the current step, then stop
	sig := make(chan os.Signal, 1)
	signal.Notify(sig, os.Interrupt, syscall.SIGTERM)
	defer signal.Stop(sig)

	for !finished() {
		h.Step()
		ckWritten = false
		if err := doOutput(); err != nil {
			return err
		}
		select {
		case s := <-sig:
			fmt.Fprintf(out, "%v received at t=%.3f: writing a checkpoint and stopping\n", s, h.Time())
			if err := writeCk(); err != nil {
				return err
			}
			fmt.Fprintf(out, "stopped at t=%g (continue with -start=continue)\n", h.Time())
			return errStopped
		default:
		}
		if h.Time() >= nextCk-1e-9*dt0 || ckWall > 0 && time.Since(lastCk) >= time.Duration(ckWall*float64(time.Minute)) {
			if err := writeCk(); err != nil {
				return err
			}
		}
		if now := time.Now(); now.Sub(lastPrint) > 10*time.Second || finished() {
			lastPrint = now
			if h.HasNaN() {
				return fmt.Errorf("NaN at t=%g", h.Time())
			}
			el := now.Sub(start).Seconds()
			fin := h.Deepest()
			l2, _ := h.Norm(fin, aux(bssn.AuxHam), rmin)
			extra := ""
			if star {
				extra = fmt.Sprintf("  D_c=%.6e", atOrigin(h, field(iD)))
			}
			if cfg.Integrator == "rk45" {
				extra += fmt.Sprintf("  dt*%.3f rej %d", h.DtScale(), h.Rejected)
			}
			if moving > 0 {
				for _, o := range h.Objects {
					extra += fmt.Sprintf("  x_track=(%.3f,%.3f)", o[0], o[1])
				}
			}
			fmt.Fprintf(out, "t=%8.3f  alpha_min=%.6f  |H|_2=%.3e%s  wall=%7.1fs  %6.1f M/h  ETA %.0fs\n",
				h.Time(), h.Min(fin, field(ialpha)), l2, extra, el,
				(h.Time()-tStart)/el*3600, el/(h.Time()-tStart)*(tend-h.Time()))
		}
	}
	if ckEnd && !ckWritten {
		if err := writeCk(); err != nil {
			return err
		}
	}
	fmt.Fprintf(out, "done after %s\n", time.Since(start).Round(time.Second))
	return nil
}

func writeRunInfo(dir, parfile string, p *par.File, h *amr.Hierarchy) error {
	src, err := os.ReadFile(parfile)
	if err != nil {
		return err
	}
	if err := os.WriteFile(filepath.Join(dir, filepath.Base(parfile)), src, 0o644); err != nil {
		return err
	}
	if err := os.WriteFile(filepath.Join(dir, "params.used"), []byte(p.Dump()), 0o644); err != nil {
		return err
	}
	var b strings.Builder
	host, _ := os.Hostname()
	fmt.Fprintf(&b, "start      %s\n", time.Now().Format(time.RFC3339))
	fmt.Fprintf(&b, "command    %s\n", strings.Join(os.Args, " "))
	fmt.Fprintf(&b, "host       %s, %d CPUs, %d workers, %s\n", host, runtime.NumCPU(), grid.Workers(), runtime.Version())
	if c, err := exec.Command("git", "describe", "--always", "--dirty").Output(); err == nil {
		fmt.Fprintf(&b, "git        %s", c)
	}
	fmt.Fprintf(&b, "\n%s", h.Describe())
	return os.WriteFile(filepath.Join(dir, "info.txt"), []byte(b.String()), 0o644)
}

func negate(f []float64) []float64 {
	g := make([]float64, len(f))
	for i, x := range f {
		g[i] = -x
	}
	return g
}

// integral returns ∫ u_v d³x over the whole domain (each region from the
// finest level covering it; symmetry accounted for).
func integral(h *amr.Hierarchy, v int) float64 {
	var sum float64
	for _, lv := range h.AllBoxes() {
		cs := h.Children(lv)
		covered := func(i, j, k int) bool {
			for _, c := range cs {
				if i >= c.Off[0] && i < c.Off[0]+c.N[0]/2 && j >= c.Off[1] && j < c.Off[1]+c.N[1]/2 &&
					k >= c.Off[2] && k < c.Off[2]+c.N[2]/2 {
					return true
				}
			}
			return false
		}
		u := lv.U[v]
		var s float64
		for k := 0; k < lv.N[2]; k++ {
			for j := 0; j < lv.N[1]; j++ {
				for i := 0; i < lv.N[0]; i++ {
					if !covered(i, j, k) {
						s += u[lv.Idx(i, j, k)]
					}
				}
			}
		}
		sum += s * lv.H * lv.H * lv.H
	}
	return sum * h.Cfg.SymFactor()
}

// atOrigin returns f in the cell nearest to the origin of the finest box
// containing the origin (the cell (0,0,0) with octant symmetry).
func atOrigin(h *amr.Hierarchy, f func(lv *grid.Level) []float64) float64 {
	lv := h.FinestBoxAt([3]float64{})
	var ijk [3]int
	for d := 0; d < 3; d++ {
		ijk[d] = int(math.Floor(-lv.X0[d] / lv.H))
		if lv.Sym[d] {
			ijk[d] = 0
		}
	}
	return f(lv)[lv.Idx(ijk[0], ijk[1], ijk[2])]
}

// ckState is the state of the program (besides the hierarchy) stored in a
// checkpoint.
type ckState struct {
	T                   float64
	Next                []float64   // next output times
	Rc0, Phase, LastAng float64     // normalisation of rho_c, orbital phase
	VTKTimes            [][]float64 // times of the VTK outputs written (xy, 3d)
}

// runProbe describes an existing run directory (locally or on a remote
// machine).
type runProbe struct {
	exists, hasCk bool
	remoteCk      bool // the checkpoint is on the remote machine
	running       bool // (remote) still running
	info          string
	err           error
}

// localProbe looks at <datadir>/<name> on this machine.
func localProbe(datadir string) func(string) runProbe {
	return func(name string) runProbe {
		d := filepath.Join(datadir, name)
		var pr runProbe
		if _, err := os.Stat(d); err == nil {
			pr.exists = true
		}
		if _, err := os.Stat(filepath.Join(d, "checkpoint", "checkpoint.bin")); err == nil {
			pr.hasCk = true
			pr.info = "Checkpoint vorhanden"
			if b, err := os.ReadFile(filepath.Join(d, "checkpoint", "info.txt")); err == nil {
				pr.info = strings.ReplaceAll(strings.TrimSpace(string(b)), "\n", ", ")
			}
		}
		return pr
	}
}

// chooseRunDir returns the run directory <datadir>/<name> and whether to
// continue from its checkpoint (see chooseRunDirProbe).
func chooseRunDir(datadir, name, mode string) (string, bool, error) {
	d, m, err := chooseRunDirProbe(datadir, name, mode, localProbe(datadir))
	return d, m == "continue", err
}

// chooseRunDirProbe returns the local run directory <datadir>/<name> and
// the mode "new" or "continue". If the run exists (probe), mode (or the
// answer to a question on the terminal) decides: new (delete its
// contents), newdir (<name>_N, free locally and for the probe) or continue
// (from its checkpoint).
func chooseRunDirProbe(datadir, name, mode string, probe func(string) runProbe) (string, string, error) {
	d := filepath.Join(datadir, name)
	pr := probe(name)
	if pr.err != nil {
		return "", "", pr.err
	}
	if !pr.exists {
		if mode == "continue" {
			return "", "", fmt.Errorf("-start=continue: %s does not exist", d)
		}
		return d, "new", os.MkdirAll(d, 0o755)
	}
	ckInfo := "kein Checkpoint vorhanden"
	if pr.hasCk {
		ckInfo = pr.info
	}
	if pr.running {
		ckInfo += "; der Lauf läuft noch"
	}
	if mode == "" {
		if !isTerminal(os.Stdin.Fd()) {
			return "", "", fmt.Errorf("%s exists (%s); choose with -start=new|newdir|continue", d, ckInfo)
		}
		fmt.Printf("Das Ausgabeverzeichnis %s existiert bereits.\n", d)
		fmt.Printf("  [1] komplett neu (der Inhalt von %s wird gelöscht)\n", d)
		fmt.Printf("  [2] neues Ausgabeverzeichnis (%s_N)\n", d)
		if pr.hasCk {
			fmt.Printf("  [3] ab dem letzten Checkpoint weiterrechnen (%s)\n", ckInfo)
		} else {
			fmt.Printf("  [3] ab dem letzten Checkpoint (nicht möglich: %s)\n", ckInfo)
		}
		in := bufio.NewReader(os.Stdin)
		for mode == "" {
			fmt.Print("Auswahl [1/2/3]: ")
			line, err := in.ReadString('\n')
			switch strings.TrimSpace(line) {
			case "1":
				mode = "new"
			case "2":
				mode = "newdir"
			case "3":
				if pr.hasCk {
					mode = "continue"
				} else {
					fmt.Println("  kein Checkpoint vorhanden")
				}
			}
			if err != nil && mode == "" {
				return "", "", fmt.Errorf("no choice made")
			}
		}
	}
	if pr.running && mode != "newdir" {
		return "", "", fmt.Errorf("%s läuft noch; erst stoppen (-ssh-stop) oder -start=newdir", d)
	}
	switch mode {
	case "new":
		if err := os.RemoveAll(d); err != nil {
			return "", "", err
		}
		return d, "new", os.MkdirAll(d, 0o755)
	case "newdir":
		for i := 2; ; i++ {
			n := fmt.Sprintf("%s_%d", name, i)
			q := probe(n)
			if q.err != nil {
				return "", "", q.err
			}
			if !q.exists {
				nd := filepath.Join(datadir, n)
				return nd, "new", os.MkdirAll(nd, 0o755)
			}
		}
	case "continue":
		if !pr.hasCk {
			return "", "", fmt.Errorf("%s has no checkpoint", d)
		}
		return d, "continue", nil
	}
	return "", "", fmt.Errorf("unknown -start=%s (new | newdir | continue)", mode)
}

// errStopped: the run was stopped by a signal after writing a checkpoint
// (exit status exitStopped).
var errStopped = fmt.Errorf("stopped")

const exitStopped = 3
