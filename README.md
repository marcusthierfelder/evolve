evolve
======

Time evolution of PDEs in Go, from a small method-of-lines library up to a
3D numerical-relativity code (moving-puncture BSSNOK coupled to
general-relativistic hydrodynamics on a Berger-Oliger mesh-refinement
hierarchy, following M. Thierfelder, PhD thesis, Jena 2011, and the Bam
code). All grid loops run in parallel on all CPUs.

examples
========

Binary neutron stars (initial_data = bns) at t = 420 after the merger:
rest-mass density in the orbital plane (2D view of the viewer, with the
refinement boxes) and lapse, K and χ along the x axis with the level
boundaries:

![Binary neutron star merger](docs/images/bns_merger.png)

Binary black hole orbit (orbit_bbh_small) at t = 204: lapse in the orbital
plane with the puncture tracks and the moving refinement boxes:

![Binary black hole orbit](docs/images/bbh_orbit.png)

Single puncture, two runs compared in the 1D view: lapse, shift, K and χ
along x, the mesh of the levels and alpha_min over time:

![Puncture, 1D view](docs/images/puncture_1d.png)

layout
======

    mol/            method-of-lines library for one uniform 0D-3D grid:
                    named fields, euler / icn / rk4 / adaptive rk45,
                    Kreiss-Oliger dissipation, ygraph and VTK output
    mol/ncout/      NetCDF output for mol (cgo, needs the NetCDF C library)
    nr/grid/        cell-centred boxes with ghost zones, parallel loops
    nr/amr/         Berger-Oliger mesh refinement (RK4 or adaptive
                    Dormand-Prince RK45, 6th-order Lagrange or WENO
                    prolongation/restriction, time interpolation,
                    octant/quadrant/bitant symmetry, moving boxes,
                    automatic refinement, elliptic solver), generic over
                    an evolution System
    nr/bssn/        BSSNOK + 1+log + Gamma-driver (FD order 4 or 6),
                    matter sources, Sommerfeld boundary, puncture
                    initial data (Brill-Lindquist, Bowen-York with the
                    Hamiltonian constraint solved), constraints
    nr/grhd/        GRHD (Valencia form): dust / polytrope / ideal gas,
                    MM2 / MC2 / CENO3 reconstruction, HLLE / LLF fluxes,
                    atmosphere, TOV initial data (+ radial perturbation,
                    superposed stars for head-on collisions)
    nr/output/      time series, 1D ygraph (Bam format), VTK AMR (ParaView)
    nr/par/         parameter files (key = value)
    cmd/nr/         simulation program
    cmd/viewer/     browser viewer for 1D time evolutions (play/stop)
    tools/par-quicklook/  declares .par as plain text for the Finder preview
                    (sh tools/par-quicklook/install.sh [uninstall])
    configs/        parameter files of the simulations
    analysis/       analysis scripts
    example/        examples of the mol library
    data/           simulation data (not in git), one directory per run

numerical relativity
====================

    go run ./cmd/nr configs/puncture_test.par          # ~1 min
    go run ./cmd/nr configs/puncture.par               # t = 210 M
    go run ./cmd/nr configs/puncture.par tend=50 amr_hfine=1/32   # overrides
    go run ./cmd/nr -workers 4 configs/puncture.par    # limit the CPUs

    go run ./cmd/nr configs/tov.par                    # stable star A0 (sec. 5.2)
    go run ./cmd/nr configs/tov_cowling.par            #   with frozen metric
    go run ./cmd/nr configs/collapse_dust.par          # collapse of U0 (ch. 6)
    go run ./cmd/nr configs/collapse_poly.par          #   polytropic EoS
    go run ./cmd/nr configs/collapse_ideal.par         #   ideal-gas EoS
    go run ./cmd/nr configs/collapse_dust_small.par    # small versions (minutes)
    go run ./cmd/nr configs/collapse_poly_small.par
    go run ./cmd/nr configs/collapse_ideal_small.par
    go run ./cmd/nr configs/migration_poly_small.par   # U0 -> stable branch
    go run ./cmd/nr configs/migration_ideal_small.par

    go run ./cmd/nr configs/headon_bbh_small.par       # head-on of two punctures
    go run ./cmd/nr configs/headon_bbh.par
    go run ./cmd/nr configs/headon_bns_poly_small.par  # head-on of two A0 stars
    go run ./cmd/nr configs/headon_bns_ideal_small.par
    go run ./cmd/nr configs/headon_bns_poly.par
    go run ./cmd/nr configs/headon_bns_ideal.par
    go run ./cmd/nr configs/headon_nsbh_small.par      # neutron star + black hole
    go run ./cmd/nr configs/headon_nsbh.par

    go run ./cmd/nr configs/orbit_bbh_small.par        # BBH inspiral, ~3 orbits + merger
    go run ./cmd/nr configs/orbit_bbh.par              # (small: some hours on 12 cores)

Units: G = c = M_sun = 1, unless `tov_mass = 1` (collapse configs): then
K and rho_c of the TOV model are rescaled such that the star has M = 1 and
all lengths and times are in units of M (same model, e.g. U0: K = 47.74,
rho_c = 0.016757, R = 4.033 M).

Binaries and moving boxes (thesis sec. 4.4):

    binary_sep = 6              two equal objects at x = ±sep/2 at rest:
                                punctures (Brill-Lindquist) or stars
                                (superposed TOV, energy density rescaled so
                                that the Hamiltonian constraint holds)
    amr_moving_levels = 5       the finest levels follow the tracked object
    amr_track = shift|rho|alpha puncture (dx/dt = -beta), maximum of D,
                                minimum of the lapse
    initial_data = tov_puncture star at tov_pos + puncture at punc_pos
    initial_data = bowen_york   punctures at x = ±binary_sep/2 with momenta
    bbh_p = 0                   ±(0, bbh_p, 0) (0: quasi-circular from the
    bbh_spin_z = 0              2PN ADM Hamiltonian) and spins S_z; punc_mass
                                is the puncture mass of each hole (the bare
                                masses are iterated), the Hamiltonian
                                constraint is solved on the boxes of the
                                evolution grid (4th order, Newton + BiCGSTAB,
                                FAS coupling of the levels, u ~ 1/r);
                                needs amr_symmetry = bitant or none.
                                bh.ts then has the columns punc_*, punc2_*,
                                separation and orbits (unwrapped phase/2π)
    amr_symmetry = octant | quadrant | bitant | none
                                quadrant: y,z > 0 only (boxes 2n cells in x),
                                for head-on collisions of unequal objects;
                                bitant: z > 0 only (2n cells in x and y),
                                for orbits in the xy plane
    amr_center = 0 0 0          centre of the fixed boxes (stars, NS-BH)
    Several boxes per level: every tracked object gets its own box on each
    moving level (with octant/quadrant symmetry only the object at x >= 0,
    the other one is its mirror image). Boxes of one parent that come
    closer than a few cells are merged into one box around both objects
    (large enough for them to orbit inside it); near a symmetry plane the
    boxes stick to it. For NS-BH the fixed levels contain both objects and
    only the finest levels follow the black hole.

    amr_adapt_tol = 1e-6        automatic refinement (0 = off): every
    amr_adapt_every = 8         amr_adapt_every coarse steps the deepest
    amr_adapt_vars = alpha bssn_chi  level around each object is compared
                                with the interpolation of its parent; an
                                object gets one more level (up to amr_levels)
                                when the estimated error exceeds the
                                tolerance and loses its deepest moving level
                                when the coarser level alone is good enough
                                (hysteresis factor 4, a new level is kept for
                                at least 8 checks)
    Every change of the box structure (boxes added, removed, merged,
    resized) and every refinement decision with its error estimate is
    printed as "[regrid] ..." and written to regrid.log in the run
    directory; the viewer shows the boxes of every level over time.

Discretisation (any parameter file):

    bssn_order = 4 | 6          finite differences (6 needs 4 ghosts, set
                                automatically), KO dissipation of order 2r=6|8
    integrator = rk4 | rk45     rk45: Dormand-Prince 5(4); the time steps of
    rk45_tol = 1e-6             all levels are scaled by a factor <= 1 such that
                                the error estimate stays below rk45_tol
                                (Courant stays the stability limit)
    grhd_recon = mm2|mc2|ceno3  reconstruction (matter: 2nd/2nd/3rd order)
    grhd_flux = hlle | llf

Every run creates `data/<name>` (never overwritten, `_2`, `_3`, ... are
appended) with

    <name>.par      copy of the parameter file
    params.used     all effective parameters including defaults
    info.txt        start time, command, host, git commit, grid
    run.log         screen output
    bh.ts           time series (alpha_min, chi_min, |H| norms, puncture)
    star.ts         matter runs: rho_c, rho_max, rest mass M0, alpha_min, |H|,
                    tracked position
    1d/<f>.x<l>     fields along the x-axis per level, ygraph format of Bam
                    (loadygraphBAMalllevelonetime.m works directly)
    vtk/xy.pvd      z=0 plane, all levels and times -> open in ParaView
    vtk/3d.pvd      full 3D data (if out_3d_dt > 0)

Look at the 1D data (stacked fields, play/stop, time slider, zoom by
dragging, log x, overlay of several runs, mesh display with level
boundaries and cells, reload button / automatic reload for running runs):

    go run ./cmd/viewer data/puncture
    go run ./cmd/viewer data/puncture data/puncture_highres   # compare
    go run ./cmd/viewer data/euler_1d                         # mol examples

The time series of a run (bh.ts, star.ts) are listed under "Zeitreihen"
and drawn over t with one line per run, e.g. alpha_min of the three
collapses in one graph (mouse shows the values, a click jumps to the 1D
frame, dragging zooms in t, log |y| for constraints):

    go run ./cmd/viewer data/collapse_dust_small data/collapse_poly_small data/collapse_ideal_small

"volle x-Achse" (default on) mirrors runs stored for x >= 0 only (octant
symmetry) at x = 0, with the parity from the field name (odd number of x
indices: betax, bssn_gxy, bssn_Gx, grhd_vx, ... change sign), so octant
and bitant/full runs can be compared on the whole axis.

2D view ("2D-Ebene z = 0" in the sidebar, shown when the run has
vtk/xy.pvd, i.e. out_xy_dt > 0): colour map of a field in the orbital plane,
the finest box wins; frames = boxes in the colours of their levels, white
= tracks of the punctures up to that time (from bh.ts). Mouse wheel zooms,
dragging pans, double click resets, the mouse shows x, y and the value;
log10 |f| and a fixed colour scale (for playing) can be switched on. It
shows the last 2D output at or before the time of the slider. Octant and
quadrant runs are mirrored in x and y with the parity of the field.

Port: `-port N` (flags may also come after the run directories), else
the environment variable EVOLVE_VIEWER_PORT, else 8080; only the default
8080 is replaced by the next free port if it is busy.
The viewer listens on 127.0.0.1 only; `-lan` (or `-host 0.0.0.0`, or
EVOLVE_VIEWER_HOST) makes it reachable via the IP of this machine and
prints the addresses (no login: everyone in the network can see the runs).

Binary neutron stars on an orbit (`initial_data = bns`,
configs/orbit_bns_ideal_small.par and orbit_bns_poly_small.par): two copies
of the TOV star at x = ±binary_sep/2 with momenta ±bns_p ŷ (0: 2PN
quasi-circular), bitant symmetry. Conformally flat, maximal slicing, both
constraints solved: the momentum constraint in closed form for the
spherical momentum density of each star (extended-source Bowen-York: Bowen
York outside the star plus a 1/r⁴ term), the Hamiltonian constraint
Δψ = −⅛ĀĀψ⁻⁷ − 2πĒψ⁻³ with the elliptic solver; the conformal energy
density is scaled until each star has the rest mass of the TOV star; the
fluid (cold polytrope) follows from E and S_i. The stars move with uniform
velocity (no irrotational flow, no tidal deformation), so they oscillate
and the orbit is somewhat eccentric; quasi-equilibrium (irrotational) data
as in SGRID/FUKA/Elliptica would be the next step. star.ts then has the
tracked centres, separation and orbits, rho_c is the density at the first
star's centre.

Gravitational waves: with `gw_radii` set, Ψ₄ is extracted on coordinate
spheres around the origin and decomposed into spin-weighted spherical
harmonics (spin −2), r·ψ_lm for l = 2..gw_lmax, written to
<run>/gw/psi4_r<R>.ts every gw_dt.

    gw_radii = 50 75 100    extraction radii (empty: off)
    gw_dt = 0.5             output interval (default out_ts_dt)
    gw_lmax = 4             highest l
    gw_ntheta = 24          Gauss-Legendre points in θ (2× in φ), > lmax

Ψ₄ = −(E_ij − iB_ij) m̄^i m̄^j from the electric and magnetic part of the
Weyl tensor with the usual Gram-Schmidt triad (sign: Ψ₄ = ḧ₊ − iḧ×, tested
with a plane wave). E_ij, B_ij and γ_ij are interpolated to the sphere and
contracted there (Ψ₄ itself is not smooth at the z-axis); symmetric grids
are mirrored (B is a pseudo-tensor). Evaluation:

    go run ./cmd/gw data/orbit_bbh_small        # all radii
    go run ./cmd/gw -omega0 0.04 -junk 80 data/orbit_bbh_small

computes the strain by fixed-frequency integration (cutoff -omega0 for
(2,2), default 0.75 × the initial GW frequency) and the radiated energy,
J_z and linear momentum (kick) from t = R + junk on, writes
gw/strain_r<R>.ts and gw/h_r<R>.ts and prints a summary. The viewer shows
the gw/*.ts files as collapsible groups below the time series.

Checkpoints: the complete state (all boxes with their time levels, tracked
objects, output schedule) is written to <run>/checkpoint/checkpoint.bin;
only the last one is kept (written to a temporary file and renamed).

    checkpoint_dt = 0           every this much simulation time (0 = off)
    checkpoint_wall = 30        every this many minutes of wall time (0 = off)
    checkpoint_end = yes        at the end of the run
    Ctrl-C / SIGTERM            checkpoint at the end of the current step, stop

If the run directory exists, nr asks:

    [1] komplett neu (der Inhalt wird gelöscht)
    [2] neues Ausgabeverzeichnis (<name>_N)
    [3] ab dem letzten Checkpoint weiterrechnen

or, without a terminal (nohup, batch jobs), `-start=new|newdir|continue`.
Continuing cuts the time series, 1D files and VTK series back to the
checkpoint time and appends; the result is bit-identical to an uninterrupted
run. Parameters may change on continuing (e.g. a larger tend, other output
intervals), the grid must stay the same.

Runs on another machine (`-ssh`): the simulation runs there, the data
directory stays local and is mirrored every 30 s (rsync, without the large
checkpoint unless `-ssh-checkpoint`), so the viewer can watch it here:

    go run ./cmd/nr -ssh user@192.168.1.20 configs/orbit_bbh_small.par
    go run ./cmd/nr -ssh user@host:2222 -ssh-sync 10s configs/orbit_bbh_small.par tend=800
    go run ./cmd/viewer data/orbit_bbh_small

- first the ssh connection is tested with keys only (no password prompts;
  host not in known_hosts, key not accepted, host unreachable each get a
  hint, e.g. `ssh-copy-id user@host`), then the remote OS/architecture,
  rsync, CPUs and free disk,
- nr is cross-compiled for that machine (no Go needed there; start in the
  repository) and copied with the parameter file to /tmp/evolve-remote
  (`-ssh-dir`); the runs are in /tmp/evolve-remote/data (note: /tmp may be
  emptied when that machine reboots),
- the run is started with nohup: Ctrl-C here only detaches, the run goes on,
  `-ssh-attach` follows and mirrors it again, `-ssh-stop` stops it with a
  checkpoint, `-start=continue` continues it there (a local checkpoint is
  uploaded if the remote one is missing),
- the question new / new directory / continue looks at the local and the
  remote directory; `remote.txt` in the run directory records host, remote
  directory and command; `-ssh-opt` passes ssh options
  (e.g. `IdentityFile=~/.ssh/id_work`).

Unknown parameters are errors, so typos are caught. Comparison with the
stationary 1+log trumpet (thesis sec. 6.2):

    python3 analysis/trumpet.py data/puncture 207

Tests: `go test ./...` (Kerr-Schild stationarity with 4th/6th-order
convergence, stencils, exactness of prolongation/restriction, WENO,
octant/quadrant vs. full grid, rk4/rk45, moving boxes (exact shifts, time levels,
two orbiting objects with merging boxes, adding/removing levels),
automatic refinement, elliptic solver (4th-order convergence, nonlinear),
Bowen-York data (puncture masses, Hamiltonian constraint), 2PN momentum,
TOV models A0/U0, superposed stars, con2prim,
reconstruction).

Notes on the thesis: eq. 3.10 should read e^{2ψ} = (r̄/r)², the lapse in
eq. 3.14 is e^φ, and the rest mass of U0 in tab. 3.1 is 1.535 (1.506 is
that of A0).

mol library
===========

    g := mol.MustGrid([]int{101}, []float64{0}, []float64{0.01})
    g.Add("f")
    it, _ := mol.NewIntegrator(g, "rk4", []string{"f"},
        func(t float64, u, r [][]float64) { /* r[0] = df/dt from u[0] */ })
    for ... { it.Step(dt) }          // rk45: taken, next := it.Step(dt)

The right hand side is independent of the integrator. Examples:

    go run ./example/advection_1d    # advection, rk4 -> data/advection_1d
    go run ./example/lorenz          # Lorenz system (0D), rk45 -> data/lorenz
    go run ./example/euler_1d        # 1D Euler atmosphere with gravity, rk45
                                     # -> data/euler_1d, plot: python3 example/euler_1d/plot.py

build
=====

Pure Go except `mol/ncout` (used by the examples advection_1d and
euler_1d), which needs the NetCDF C library via cgo: on macOS
`brew install netcdf`, otherwise `libnetcdf-dev`.

references
==========

Dissertation and own papers (the code follows the thesis; "thesis sec./eq."
in comments and configs refers to it):

- M. Thierfelder, *Numerical Simulations of Neutron Stars in General
  Relativistic Hydrodynamics*, PhD thesis, Friedrich-Schiller-Universität
  Jena (2011).
- [MTH1] M. Thierfelder, S. Bernuzzi, D. Hilditch, B. Brügmann, L. Rezzolla,
  *Trumpet solution from spherical gravitational collapse with puncture
  gauges*, Phys. Rev. D 83, 064022 (2011), arXiv:1012.3703.
- M. Thierfelder, S. Bernuzzi, B. Brügmann, *Numerical relativity
  simulations of binary neutron stars*, Phys. Rev. D 84, 044012 (2011),
  arXiv:1104.4751.

Spacetime evolution (BSSN, gauge, punctures):

- M. Shibata, T. Nakamura, Phys. Rev. D 52, 5428 (1995); T. W. Baumgarte,
  S. L. Shapiro, Phys. Rev. D 59, 024007 (1998), gr-qc/9810065 (BSSNOK).
- B. Brügmann, J. A. González, M. Hannam, S. Husa, U. Sperhake, W. Tichy,
  *Calibration of moving puncture simulations*, Phys. Rev. D 77, 024027
  (2008), gr-qc/0610128 (the Bam code).
- M. Campanelli, C. O. Lousto, P. Marronetti, Y. Zlochower, Phys. Rev. Lett.
  96, 111101 (2006), gr-qc/0511048; J. G. Baker, J. Centrella, D.-I. Choi,
  M. Koppitz, J. van Meter, Phys. Rev. Lett. 96, 111102 (2006),
  gr-qc/0511103 (moving punctures).
- M. Alcubierre et al., *Gauge conditions for long-term numerical black
  hole evolutions without excision*, Phys. Rev. D 67, 084023 (2003),
  gr-qc/0206072 (1+log slicing, Gamma-driver).
- E. Schnetter, *Time step size limitation introduced by the BSSN Gamma
  Driver*, Class. Quantum Grav. 27, 167001 (2010), arXiv:1003.0859.
- M. Hannam et al., *Wormholes and trumpets: the Schwarzschild spacetime
  for the moving-puncture generation*, Phys. Rev. D 78, 064020 (2008),
  arXiv:0804.0628; B. Brügmann, *Schwarzschild black hole as moving
  puncture in isotropic coordinates*, Gen. Rel. Grav. 41, 2131 (2009),
  arXiv:0904.4418 (stationary trumpet).

Initial data:

- J. M. Bowen, J. W. York, Phys. Rev. D 21, 2047 (1980) (Bowen-York
  extrinsic curvature).
- S. Brandt, B. Brügmann, *A simple construction of initial data for
  multiple black holes*, Phys. Rev. Lett. 78, 3606 (1997), gr-qc/9703066
  (punctures).
- G. B. Cook, *Initial data for numerical relativity*, Living Rev. Rel. 3,
  5 (2000), gr-qc/0007085 (conformal transverse-traceless decomposition).
- T. Damour, P. Jaranowski, G. Schäfer, Phys. Rev. D 62, 084011 (2000),
  gr-qc/0005034 (ADM Hamiltonian, quasi-circular momentum).

Mesh refinement and numerics:

- M. J. Berger, J. Oliger, J. Comput. Phys. 53, 484 (1984).
- H.-O. Kreiss, J. Oliger, *Methods for the approximate solution of time
  dependent problems*, GARP Publ. Ser. 10 (1973) (dissipation).
- G.-S. Jiang, C.-W. Shu, J. Comput. Phys. 126, 202 (1996) (WENO).

Hydrodynamics:

- F. Banyuls, J. A. Font, J. M. Ibáñez, J. M. Martí, J. A. Miralles,
  Astrophys. J. 476, 221 (1997) (Valencia formulation).
- A. Harten, P. D. Lax, B. van Leer, SIAM Rev. 25, 35 (1983); B. Einfeldt,
  SIAM J. Numer. Anal. 25, 294 (1988) (HLLE flux).
- B. van Leer, J. Comput. Phys. 23, 276 (1977) (MC limiter); X.-D. Liu,
  S. Osher, J. Comput. Phys. 142, 304 (1998) (CENO).
- J. A. Font et al., *Three-dimensional numerical general relativistic
  hydrodynamics II: long-term dynamics of single relativistic stars*,
  Phys. Rev. D 65, 084024 (2002), gr-qc/0110047 (migration test).

Gravitational waves:

- J. N. Goldberg et al., J. Math. Phys. 8, 2155 (1967) (spin-weighted
  spherical harmonics).
- C. Reisswig, D. Pollney, *Notes on the integration of numerical
  relativity waveforms*, Class. Quantum Grav. 28, 195015 (2011),
  arXiv:1006.1632 (fixed-frequency integration).
- M. Ruiz, M. Alcubierre, D. Núñez, R. Takahashi, *Multipole expansions for
  energy and momenta carried by gravitational waves*, Gen. Rel. Grav. 40,
  1705 (2008), arXiv:0707.4654 (radiated energy, momentum, kick).

Binary neutron star initial data (state of the art, for the next step
beyond initial_data = bns):

- N. Moldenhauer, C. M. Markakis, N. K. Johnson-McDaniel, W. Tichy,
  B. Brügmann, *Initial data for binary neutron stars with adjustable
  eccentricity*, arXiv:1408.4136.
- *New code for quasiequilibrium initial data of binary neutron stars:
  corotating, irrotational and slowly spinning systems*, arXiv:1502.05674.
- *Binary neutron stars with generic spin, eccentricity, mass ratio, and
  compactness*, arXiv:1507.07100.
- *Elliptica: a new pseudo-spectral code for the construction of initial
  data*, arXiv:2109.14511.
- *Celephaïs: efficient spectral initial data code for precessing compact
  binaries*, arXiv:2608.07653.
- *The error budget of binary neutron star merger simulations*,
  arXiv:2506.02115.
