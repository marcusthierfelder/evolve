#!/usr/bin/env python3
"""Compare the lapse/extrinsic-curvature relation of a puncture run with the
stationary 1+log trumpet (thesis sec. 6.2, Hannam et al. 2008, Brügmann 2009).

The relation K(alpha) is coordinate independent, so all grid points of all
levels can be used.  Only the python standard library is needed.

    python3 analysis/trumpet.py data/<run> <time> [M]
"""
import glob
import math
import os
import sys


def load_time(fname, time):
    """Return (t, [(x, value)]) of the block with the time closest to `time`."""
    blocks, cur = {}, None
    with open(fname) as f:
        for line in f:
            if line.startswith('"Time'):
                t = float(line.split("=")[1].strip().strip('"'))
                cur = blocks.setdefault(t, [])
            elif line.strip() and cur is not None:
                x, v = line.split()[:2]
                cur.append((float(x), float(v)))
    tb = min(blocks, key=lambda s: abs(s - time))
    return tb, blocks[tb]


# stationary 1+log trumpet, M = 1:  alpha^2 = 1 - 2/R + C^2 e^alpha / R^4
X = (-1.5 + math.sqrt(2.25 + 0.25)) * 8      # M/R at the critical point
RC = 1 / X
AC = X / 4
C2 = RC**3 * math.exp(-AC) / 2
C = math.sqrt(C2)


def F(R, a):
    return a * a - 1 + 2 / R - C2 * math.exp(a) / R**4


def K_trumpet(a):
    """Trace of the extrinsic curvature on the trumpet as function of alpha."""
    if a < AC:
        lo, hi = 1.0, RC
    else:
        lo, hi = RC, 1e8
    flo = F(lo, a)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = F(mid, a)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    R = 0.5 * (lo + hi)
    FR = -2 / R**2 + 4 * C2 * math.exp(a) / R**5
    Fa = 2 * a - C2 * math.exp(a) / R**4
    dadR = -FR / Fa
    return C * math.exp(a / 2) * dadR / (2 * R * R)


def main():
    d = sys.argv[1]
    T = float(sys.argv[2])
    M = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    pts, ta = [], None
    for fa in sorted(glob.glob(os.path.join(d, "alpha.x*"))):
        lev = fa.rsplit(".x", 1)[1]
        fk = os.path.join(d, "bssn_K.x" + lev)
        ta, A = load_time(fa, T)
        _, Kv = load_time(fk, T)
        pts += [(a, k * M) for (_, a), (_, k) in zip(A, Kv)]
    print(f"# t = {ta}  (C = {C:.6f} M^2, alpha_c = {AC:.5f}, K(0) = {K_trumpet(0.0):.6f}/M)")
    print("#  alpha        K*M (num)     K*M (trumpet)   rel.diff")
    pts.sort()
    shown = set()
    for a, k in pts:
        if not 0 < a < 0.999 or abs(a - AC) < 2e-3:
            continue
        key = round(a, 2)
        if key in shown:
            continue
        shown.add(key)
        kt = K_trumpet(a)
        print(f"{a:10.5f}  {k:14.8f}  {kt:14.8f}  {abs(k / kt - 1):10.3e}")
    # linear fit K = c0 + c1 alpha close to the puncture (cf. eq. 6.5/6.6)
    near = [(a, k) for a, k in pts if 0 < a < 0.15]
    if len(near) > 2:
        n = len(near)
        sa = sum(a for a, _ in near); sk = sum(k for _, k in near)
        saa = sum(a * a for a, _ in near); sak = sum(a * k for a, k in near)
        c1 = (n * sak - sa * sk) / (n * saa - sa * sa)
        c0 = (sk - c1 * sa) / n
        print(f"# fit alpha<0.15:  K M = {c0:.4f} {c1:+.4f} alpha"
              f"   (analytic 0.300937 - 0.930916 alpha, thesis 0.30 - 0.92 alpha)")


if __name__ == "__main__":
    main()
