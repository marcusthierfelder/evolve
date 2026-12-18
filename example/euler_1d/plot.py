#!/usr/bin/env python3
"""
Visualisierung der 1D-Euler-Atmosphaere (Zeitentwicklung) aus euler_1d.dat.

Erzeugt:
  euler_1d.gif            - Animation: rho, u, p ueber die Hoehe, durchlaufende Zeit
  euler_1d_spacetime.png  - Raum-Zeit-Bild (Hoehe x Zeit, Farbe = u) auf einen Blick
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")  # headless, kein X11
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

DAT = "data/euler_1d/euler_1d.dat"  # relativ zum Repository


def read_dat(path):
    times, frames = [], []
    cur = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("Time ="):
                if cur:
                    frames.append(np.array(cur))
                    cur = []
                times.append(float(line.split("=")[1]))
            elif line:
                cur.append([float(x) for x in line.split()])
    if cur:
        frames.append(np.array(cur))
    data = np.stack(frames)            # (nt, nz, 4): z, rho, u, p
    return np.array(times), data


def main():
    times, data = read_dat(DAT)
    z = data[0, :, 0] / 1000.0          # Hoehe in km
    rho, u, p = data[:, :, 1], data[:, :, 2], data[:, :, 3]
    nt = len(times)
    print(f"{nt} Zeitschritte, {len(z)} Hoehenpunkte, t=0..{times[-1]:.1f}s")

    # --- Raum-Zeit-Bild von u ---------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    im = ax.pcolormesh(times, z, u.T, shading="auto", cmap="RdBu_r")
    ax.set_xlabel("Zeit [s]")
    ax.set_ylabel("Hoehe [km]")
    ax.set_title("Vertikalgeschwindigkeit u(z,t) - Welle laeuft und reflektiert")
    fig.colorbar(im, ax=ax, label="u [m/s]")
    fig.tight_layout()
    fig.savefig("data/euler_1d/euler_1d_spacetime.png", dpi=120)
    print("-> euler_1d_spacetime.png")

    # --- Animation: rho, u, p ueber Hoehe ---------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(12, 5))
    titles = ["Dichte rho [kg/m^3]", "Geschwindigkeit u [m/s]", "Druck p [Pa]"]
    fields = [rho, u, p]
    lines = []
    for ax, title, fld in zip(axs, titles, fields):
        (ln,) = ax.plot(fld[0], z)
        ax.set_xlim(fld.min(), fld.max())
        ax.set_ylim(z.min(), z.max())
        ax.set_xlabel(title)
        ax.set_ylabel("Hoehe [km]")
        ax.grid(True, alpha=0.3)
        lines.append(ln)
    sup = fig.suptitle("")
    fig.tight_layout()

    def update(k):
        for ln, fld in zip(lines, fields):
            ln.set_xdata(fld[k])
        sup.set_text(f"t = {times[k]:7.2f} s   (Frame {k+1}/{nt})")
        return lines

    # jeden 2. Frame -> ~100 Frames, fluessig und kleine Datei
    frames = range(0, nt, 2)
    anim = FuncAnimation(fig, update, frames=frames, interval=80, blit=False)
    anim.save("data/euler_1d/euler_1d.gif", writer=PillowWriter(fps=12))
    print("-> euler_1d.gif")


if __name__ == "__main__":
    main()
