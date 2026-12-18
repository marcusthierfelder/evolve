package main

import (
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"fmt"
	"os"
	"os/exec"
	"os/signal"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/marcusthierfelder/evolve/nr/par"
)

// Remote runs (-ssh user@host[:port]): the simulation runs on another
// machine, the data directory stays local and is kept up to date.
//
//   - preflight: ssh with key authentication (BatchMode, no password
//     prompts), remote OS/architecture, rsync on both sides, CPUs, disk,
//   - nr is cross-compiled for the remote machine (no Go needed there) and
//     copied to <ssh-dir>/bin (default /tmp/evolve-remote) together with
//     the parameter file; the runs are in <ssh-dir>/data,
//   - the run is started there with nohup (it survives a lost connection or
//     a closed laptop), its output is followed here and the run directory
//     is mirrored to <datadir>/<name> every -ssh-sync (without the large
//     checkpoint unless -ssh-checkpoint),
//   - Ctrl-C here only detaches (the remote run continues): -ssh-attach
//     follows it again, -ssh-stop stops it with a checkpoint.

type remoteOpts struct {
	Target     string // user@host[:port]
	Dir        string // directory below the remote home
	Sync       time.Duration
	Checkpoint bool   // also mirror the checkpoint
	SSHOpts    string // extra ssh options, comma separated (-o ...)
	Attach     bool
	Stop       bool
	Workers    int
	Start      string
}

type remote struct {
	host, port string
	dir        string
	opts       []string
	ctl        string
}

func newRemote(o remoteOpts) (*remote, error) {
	r := &remote{host: o.Target, dir: strings.TrimSuffix(o.Dir, "/")}
	if i := strings.LastIndex(o.Target, ":"); i > 0 && !strings.Contains(o.Target[i:], "]") {
		if _, err := strconv.Atoi(o.Target[i+1:]); err == nil {
			r.host, r.port = o.Target[:i], o.Target[i+1:]
		}
	}
	if r.host == "" {
		return nil, fmt.Errorf("-ssh: kein Rechner angegeben")
	}
	if r.dir == "" || r.dir == "/" || r.dir == "/tmp" {
		return nil, fmt.Errorf("-ssh-dir: ungültiges Verzeichnis %q", o.Dir)
	}
	for _, s := range strings.Split(o.SSHOpts, ",") {
		if s = strings.TrimSpace(s); s != "" {
			r.opts = append(r.opts, "-o", s)
		}
	}
	r.ctl = "/tmp/evolve-%C" // short: Unix socket paths are limited to ~100 bytes
	return r, nil
}

// sshBase are the options of every ssh call: key authentication only,
// connection sharing (one TCP/authentication for all calls).
func (r *remote) sshBase() []string {
	a := []string{"-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "-o", "ServerAliveInterval=30",
		"-o", "ControlMaster=auto", "-o", "ControlPath=" + r.ctl, "-o", "ControlPersist=120"}
	a = append(a, r.opts...)
	if r.port != "" {
		a = append(a, "-p", r.port)
	}
	return a
}

// run executes a shell command on the remote machine.
func (r *remote) run(cmd string) (string, error) {
	args := append(r.sshBase(), r.host, cmd)
	c := exec.Command("ssh", args...)
	var out, errb bytes.Buffer
	c.Stdout, c.Stderr = &out, &errb
	err := c.Run()
	if err != nil {
		return out.String(), fmt.Errorf("ssh %s: %v: %s", r.host, err, strings.TrimSpace(errb.String()))
	}
	return out.String(), nil
}

// rsync copies src to dst (one of them remote: "host:path").
func (r *remote) rsync(src, dst string, extra ...string) error {
	e := "ssh " + strings.Join(r.sshBase(), " ")
	args := append([]string{"-az", "-e", e}, extra...)
	args = append(args, src, dst)
	c := exec.Command("rsync", args...)
	var errb bytes.Buffer
	c.Stderr = &errb
	if err := c.Run(); err != nil {
		return fmt.Errorf("rsync %s -> %s: %v: %s", src, dst, err, strings.TrimSpace(errb.String()))
	}
	return nil
}

// path returns a remote path below the remote directory (absolute, or
// relative to the remote home), shell-quoted.
func (r *remote) path(p ...string) string {
	return shq(filepath.Join(append([]string{r.dir}, p...)...))
}

func (r *remote) spec(p ...string) string {
	return r.host + ":" + filepath.Join(append([]string{r.dir}, p...)...)
}

func shq(s string) string { return "'" + strings.ReplaceAll(s, "'", `'\''`) + "'" }

// preflight tests the connection and the remote machine and returns its
// GOOS/GOARCH and number of CPUs.
func (r *remote) preflight() (goos, goarch string, err error) {
	if _, err := exec.LookPath("rsync"); err != nil {
		return "", "", fmt.Errorf("rsync fehlt auf diesem Rechner")
	}
	fmt.Printf("ssh-Verbindung zu %s testen (nur Schlüssel, ohne Passwortabfrage) ... ", r.host)
	if _, err := r.run("true"); err != nil {
		fmt.Println("fehlgeschlagen")
		msg := err.Error()
		hint := "  Schlüssel einrichten:   ssh-copy-id " + r.host + "\n" +
			"  oder prüfen:           ssh " + r.host + "   (muss ohne Passwort gehen)"
		switch {
		case strings.Contains(msg, "Host key verification failed"):
			hint = "  Der Rechner ist noch nicht in ~/.ssh/known_hosts. Einmal von Hand verbinden\n" +
				"  und den Fingerprint prüfen:   ssh " + r.host
		case strings.Contains(msg, "Permission denied"):
			hint = "  Der Schlüssel wird nicht akzeptiert (oder ist nicht im ssh-agent).\n" + hint
		case strings.Contains(msg, "timed out"), strings.Contains(msg, "No route"), strings.Contains(msg, "Connection refused"),
			strings.Contains(msg, "Could not resolve"):
			hint = "  Rechner nicht erreichbar: Adresse, Port und ob sshd dort läuft prüfen."
		}
		return "", "", fmt.Errorf("%s\n%s", msg, hint)
	}
	fmt.Println("ok")
	out, err := r.run(`uname -sm; command -v rsync >/dev/null && echo rsync || echo norsync; ` +
		`(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo ?); df -Pk . | tail -1 | awk '{print $4}'`)
	if err != nil {
		return "", "", err
	}
	l := strings.Split(strings.TrimSpace(out), "\n")
	if len(l) < 4 {
		return "", "", fmt.Errorf("unerwartete Antwort von %s: %q", r.host, out)
	}
	f := strings.Fields(l[0])
	if len(f) != 2 {
		return "", "", fmt.Errorf("uname: %q", l[0])
	}
	switch f[0] {
	case "Linux":
		goos = "linux"
	case "Darwin":
		goos = "darwin"
	case "FreeBSD":
		goos = "freebsd"
	default:
		return "", "", fmt.Errorf("Betriebssystem %s wird nicht unterstützt", f[0])
	}
	switch f[1] {
	case "x86_64", "amd64":
		goarch = "amd64"
	case "aarch64", "arm64":
		goarch = "arm64"
	default:
		return "", "", fmt.Errorf("Architektur %s wird nicht unterstützt", f[1])
	}
	if l[1] != "rsync" {
		return "", "", fmt.Errorf("rsync fehlt auf %s (z.B. apt install rsync)", r.host)
	}
	freeGB := 0.0
	if k, err := strconv.ParseFloat(strings.TrimSpace(l[3]), 64); err == nil {
		freeGB = k / (1 << 20)
	}
	fmt.Printf("%s: %s/%s, %s CPUs, %.0f GB frei, rsync vorhanden\n", r.host, goos, goarch, strings.TrimSpace(l[2]), freeGB)
	return goos, goarch, nil
}

// binary builds nr for the remote machine and uploads it (once per
// version); returns the remote path relative to the remote directory.
func (r *remote) binary(goos, goarch string) (string, error) {
	local := ""
	if root := moduleRoot(); root != "" {
		tmp := fmt.Sprintf("/tmp/evolve-nr-%s-%s", goos, goarch)
		fmt.Printf("nr für %s/%s bauen ... ", goos, goarch)
		c := exec.Command("go", "build", "-trimpath", "-o", tmp, "./cmd/nr")
		c.Dir = root
		c.Env = append(os.Environ(), "GOOS="+goos, "GOARCH="+goarch, "CGO_ENABLED=0")
		if out, err := c.CombinedOutput(); err != nil {
			fmt.Println("fehlgeschlagen")
			return "", fmt.Errorf("go build: %v\n%s", err, out)
		}
		fmt.Println("ok")
		local = tmp
	} else if goos == runtime.GOOS && goarch == runtime.GOARCH {
		exe, err := os.Executable()
		if err != nil {
			return "", err
		}
		local = exe
	} else {
		return "", fmt.Errorf("Quelltext (go.mod) nicht gefunden: zum Bauen für %s/%s im Repository starten", goos, goarch)
	}
	data, err := os.ReadFile(local)
	if err != nil {
		return "", err
	}
	sum := sha256.Sum256(data)
	name := "bin/nr-" + hex.EncodeToString(sum[:6])
	if _, err := r.run("test -x " + r.path(name)); err == nil {
		return name, nil
	}
	if _, err := r.run("mkdir -p " + r.path("bin") + " " + r.path("configs") + " " + r.path("data")); err != nil {
		return "", err
	}
	fmt.Printf("Programm nach %s:%s kopieren (%.0f MB) ...\n", r.host, r.show(name), float64(len(data))/(1<<20))
	if err := r.rsync(local, r.spec(name)); err != nil {
		return "", err
	}
	_, err = r.run("chmod +x " + r.path(name))
	return name, err
}

// moduleRoot finds the source of this program (for cross-compiling).
func moduleRoot() string {
	if _, err := exec.LookPath("go"); err != nil {
		return ""
	}
	d, err := os.Getwd()
	if err != nil {
		return ""
	}
	for {
		b, err := os.ReadFile(filepath.Join(d, "go.mod"))
		if err == nil && bytes.Contains(b, []byte("module github.com/marcusthierfelder/evolve")) {
			return d
		}
		p := filepath.Dir(d)
		if p == d {
			return ""
		}
		d = p
	}
}

// probe reports whether run <name> exists locally or remotely and where
// its checkpoint is.
func (r *remote) probe(datadir string) func(name string) runProbe {
	return func(name string) runProbe {
		pr := localProbe(datadir)(name)
		out, err := r.run(fmt.Sprintf(`test -d %s && echo dir; test -f %s && { echo ck; cat %s 2>/dev/null; }; test -f %s && kill -0 $(cat %s) 2>/dev/null && echo running; true`,
			r.path("data", name), r.path("data", name, "checkpoint", "checkpoint.bin"),
			r.path("data", name, "checkpoint", "info.txt"), r.path("data", name+".pid"), r.path("data", name+".pid")))
		if err != nil {
			pr.err = err
			return pr
		}
		lines := strings.Split(strings.TrimSpace(out), "\n")
		for i, l := range lines {
			switch l {
			case "dir":
				pr.exists = true
			case "ck":
				pr.remoteCk = true
				pr.hasCk = true
				var info []string
				for _, x := range lines[i+1:] {
					if x == "running" {
						break
					}
					info = append(info, x)
				}
				if len(info) > 0 {
					pr.info = "auf " + r.host + ": " + strings.Join(info, ", ")
				}
			case "running":
				pr.running = true
			}
		}
		return pr
	}
}

// runRemote runs, follows or stops the run of the parameter file on the
// remote machine.
func runRemote(o remoteOpts, p *par.File, parfile string, args []string) error {
	name := p.String("name", strings.TrimSuffix(filepath.Base(parfile), filepath.Ext(parfile)))
	datadir := p.String("datadir", "data")
	r, err := newRemote(o)
	if err != nil {
		return err
	}
	goos, goarch, err := r.preflight()
	if err != nil {
		return err
	}
	if o.Attach || o.Stop {
		pr := r.probe(datadir)(name)
		if pr.err != nil {
			return pr.err
		}
		if !pr.exists {
			return fmt.Errorf("auf %s gibt es keinen Lauf %s (in %s)", r.host, name, r.show("data"))
		}
		local := filepath.Join(datadir, name)
		if err := os.MkdirAll(local, 0o755); err != nil {
			return err
		}
		if o.Stop {
			if !pr.running {
				fmt.Printf("%s läuft auf %s nicht (mehr); Daten abgleichen\n", name, r.host)
				return r.sync(name, local, o.Checkpoint)
			}
			fmt.Printf("%s auf %s stoppen (Checkpoint wird geschrieben) ...\n", name, r.host)
			if _, err := r.run("pkill -TERM -P $(cat " + r.path("data", name+".pid") + ")"); err != nil {
				return err
			}
		}
		return r.follow(name, local, o)
	}

	bin, err := r.binary(goos, goarch)
	if err != nil {
		return err
	}
	dir, mode, err := chooseRunDirProbe(datadir, name, o.Start, r.probe(datadir))
	if err != nil {
		return err
	}
	name = filepath.Base(dir)
	if mode == "continue" {
		pr := r.probe(datadir)(name)
		if pr.running {
			return fmt.Errorf("%s läuft auf %s noch: -ssh-attach zum Verfolgen, -ssh-stop zum Stoppen", name, r.host)
		}
		if !pr.remoteCk {
			fmt.Printf("Checkpoint nach %s hochladen ...\n", r.host)
			if _, err := r.run("mkdir -p " + r.path("data", name)); err != nil {
				return err
			}
			if err := r.rsync(dir+"/", r.spec("data", name)+"/"); err != nil {
				return err
			}
		}
	}
	// parameter file and command line
	rpar := "configs/" + filepath.Base(parfile)
	if err := r.rsync(parfile, r.spec(rpar)); err != nil {
		return err
	}
	var kv []string
	for _, a := range args {
		if strings.HasPrefix(a, "name=") || strings.HasPrefix(a, "datadir=") {
			continue
		}
		kv = append(kv, shq(a))
	}
	kv = append(kv, shq("name="+name), "datadir=data")
	start := "new"
	if mode == "continue" {
		start = "continue"
	}
	cmd := fmt.Sprintf("./%s -workers=%d -start=%s %s %s", bin, o.Workers, start, shq(rpar), strings.Join(kv, " "))
	outf, pidf, exitf := "data/"+name+".out", "data/"+name+".pid", "data/"+name+".exit"
	// sh wrapper (its pid is stored; nr is its child) records the exit status
	launch := fmt.Sprintf("cd %s || exit 1; mkdir -p data; rm -f %s; nohup sh -c %s > /dev/null 2>&1 < /dev/null & echo $! > %s; cat %s",
		shq(r.dir), shq(exitf), shq(cmd+" > "+outf+" 2>&1; echo $? > "+exitf), shq(pidf), shq(pidf))
	out, err := r.run(launch)
	if err != nil {
		return err
	}
	pid := strings.TrimSpace(out)
	fmt.Printf("Lauf %s auf %s gestartet (pid %s, %s)\n", name, r.host, pid, r.show("data", name))
	os.WriteFile(filepath.Join(dir, "remote.txt"), []byte(fmt.Sprintf(
		"host      %s\ndirectory %s\ncommand   %s\nstarted   %s\n",
		o.Target, r.show("data", name), cmd, time.Now().Format("2006-01-02 15:04:05"))), 0o644)
	return r.follow(name, dir, o)
}

// sync mirrors the remote run directory to local.
func (r *remote) sync(name, local string, withCk bool) error {
	var ex []string
	if !withCk {
		ex = []string{"--exclude", "checkpoint/"}
	}
	return r.rsync(r.spec("data", name)+"/", local+"/", ex...)
}

// follow shows the output of the remote run and mirrors its directory
// until it ends; Ctrl-C detaches.
func (r *remote) follow(name, local string, o remoteOpts) error {
	tail := exec.Command("ssh", append(r.sshBase(), r.host, "tail -n +1 -F "+r.path("data", name+".out")+" 2>/dev/null")...)
	tail.Stdout = os.Stdout
	if err := tail.Start(); err != nil {
		return err
	}
	defer func() {
		tail.Process.Kill()
		tail.Wait()
	}()
	sig := make(chan os.Signal, 1)
	signal.Notify(sig, os.Interrupt, syscall.SIGTERM)
	defer signal.Stop(sig)
	tick := time.NewTicker(o.Sync)
	defer tick.Stop()
	check := time.NewTicker(5 * time.Second)
	defer check.Stop()
	syncErrs := 0
	doSync := func() {
		if err := r.sync(name, local, o.Checkpoint); err != nil {
			syncErrs++
			fmt.Fprintf(os.Stderr, "  [sync] %v\n", err)
			return
		}
		syncErrs = 0
	}
	for {
		select {
		case <-sig:
			doSync()
			fmt.Printf("\nlokal getrennt; der Lauf geht auf %s weiter.\n", r.host)
			fmt.Printf("  wieder verbinden:  nr -ssh %s -ssh-attach <parfile>\n", o.Target)
			fmt.Printf("  stoppen:           nr -ssh %s -ssh-stop <parfile>   (mit Checkpoint)\n", o.Target)
			return nil
		case <-tick.C:
			doSync()
		case <-check.C:
			out, err := r.run(fmt.Sprintf("kill -0 $(cat %s) 2>/dev/null && echo running || cat %s 2>/dev/null",
				r.path("data", name+".pid"), r.path("data", name+".exit")))
			if err != nil {
				fmt.Fprintf(os.Stderr, "  [ssh] %v (neuer Versuch)\n", err)
				continue
			}
			st := strings.TrimSpace(out)
			if st == "running" {
				continue
			}
			time.Sleep(time.Second) // last lines of the log
			doSync()
			if syncErrs > 0 {
				return fmt.Errorf("letzter Abgleich fehlgeschlagen")
			}
			code, err := strconv.Atoi(st)
			if err != nil {
				return fmt.Errorf("Lauf auf %s beendet, Exit-Status unbekannt (%q)", r.host, st)
			}
			if code == exitStopped {
				fmt.Printf("Lauf auf %s mit Checkpoint gestoppt, Daten in %s\n  weiterrechnen:  nr -ssh %s -start=continue <parfile> [tend=...]\n",
					r.host, local, o.Target)
				return nil
			}
			if code != 0 {
				return fmt.Errorf("Lauf auf %s mit Status %d beendet (Ausgabe oben, %s/run.log)", r.host, code, local)
			}
			fmt.Printf("Lauf auf %s beendet, Daten in %s\n", r.host, local)
			return nil
		}
	}
}

// show returns a remote path for messages.
func (r *remote) show(p ...string) string {
	q := filepath.Join(append([]string{r.dir}, p...)...)
	if !strings.HasPrefix(q, "/") {
		q = "~/" + q
	}
	return q
}
