#!/usr/bin/env python3
"""Five loaded road wheels rolling over a taut track on ground that yields.

Where the numbers in models/m113_ale.mech's belts come from: 'bend', and where
'ale wheels' puts the nodes. The track is either a CHAIN of rigid shoes, pins on
its material, or a BEAM in the same tension with bending stiffness EI. Same
wheels, same soil, and no vehicle. The EI at which the two leave the same rut is
what a belt without shoes needs to press the ground as shoes do.

    python tools/track_strip.py             EI on three soils at two tensions
    python tools/track_strip.py nodes       how the rut depends on where nodes are
    python tools/track_strip.py passes      what a second and third pass add

Plane, quasi-static, small slopes. The soil is Bekker's with a stiff unloading
line, as in src/contact/soil.h; there is no shear. Needs numpy and scipy.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl

WIDTH, PITCH, KU = .36, .154, 4e7               # track width and shoe pitch, m; unloading, N/m^3
KFACE = 2.5e6 / PITCH                           # wheel on track, N/m per m of track
RADIUS = .335                                   # road wheel and the track's thickness over the pins
WHEEL = np.array([0, -.66, -1.33, -1.995, -2.665])
LOAD = np.array([7.2, 12.1, 15.2, 12.8, 11.0]) * 1e3    # on the ground under each: m113 at 1500 N.m
ENDS = ((.61, .34), (-3.34, .215))              # where the track leaves for the sprocket and the idler: x, height
SOIL = {'loam': (5.27e3 / WIDTH + 1515.04e3, .7),       # kc / b + kphi, n: models/courses/*.ground
        'clay': (13.19e3 / WIDTH + 692.15e3, .5),
        'sand': (.99e3 / WIDTH + 1528.43e3, 1.1)}


def node_curve(x, X, T, EI):
    """Belt between nodes X as src/belt/belt_geom.hpp draws it: shape matrix on x, and stiffness."""
    M, h, I = len(X), np.diff(X), np.eye(len(X))
    S = np.zeros((M, M))                        # slopes at the nodes
    for k in range(1, M - 1):
        l, r = h[k-1], h[k]
        S[k, k-1:k+2] = np.array([-r / l, r / l - l / r, l / r]) / (l + r)
    S[0, :2], S[-1, -2:] = np.array([-1, 1]) / h[0], np.array([-1, 1]) / h[-1]

    def at(k, t, d):
        c = [(2*t**3 - 3*t**2 + 1, t**3 - 2*t**2 + t, 3*t**2 - 2*t**3, t**3 - t**2),
             (6*t**2 - 6*t, 3*t**2 - 4*t + 1, 6*t - 6*t**2, 3*t**2 - 2*t),
             (12*t - 6, 6*t - 4, 6 - 12*t, 6*t - 2)][d]
        return (c[0]*I[k] + c[1]*h[k]*S[k] + c[2]*I[k+1] + c[3]*h[k]*S[k+1]) / h[k]**d

    A = np.zeros((len(x), M))
    for i, xx in enumerate(x):
        k = min(max(int(np.searchsorted(X, xx)) - 1, 0), M - 2)
        A[i] = at(k, min(max((xx - X[k]) / h[k], 0), 1), 0)
    K = np.zeros((M, M))
    for k in range(M - 1):
        for t in (.5 - .28867513459481287, .5 + .28867513459481287):
            D, C = at(k, t, 1), at(k, t, 2)
            K += .5 * h[k] * (T * np.outer(D, D) + EI * np.outer(C, C))
    return sp.csr_matrix(A), sp.csr_matrix(K)


def roll(kind, soil='loam', T=17.8e3, EI=0., nodes=None, passes=1, m=14):
    """Rut in mm for each pass, and its compaction work in J/m^2.

    kind 'chain', 'beam', or 'nodes' with their places relative to every wheel.
    """
    B, n = SOIL[soil]
    dx = PITCH / m
    x = np.arange(-3.9, 1.2, dx)
    N = len(x)
    one = np.ones(N)
    D1 = sp.diags([-one[1:], one[1:]], [0, 1], shape=(N-1, N)) / dx
    D2 = sp.diags([one[2:], -2*one[2:], one[2:]], [0, 1, 2], shape=(N-2, N)) / dx**2

    # In the wheels' frame the ground runs backward. Unknowns: how far down the
    # track is at each x (or node, or pin), and each wheel's bottom.
    W, hold, want = LOAD.copy(), np.zeros(N), np.zeros(N)
    A = None
    if kind == 'nodes':                         # laid flat ahead and behind: its nodes stop at the ends
        X = sorted(c + o for c in WHEEL for o in nodes)
        while X[0] > -3.7: X.insert(0, X[0] - PITCH * 1.44)
        while X[-1] < 1.1: X.append(X[-1] + PITCH * 1.44)
        A, K = node_curve(x, np.array(X), T, EI)
    else:
        (xf, hf), (xr, hr) = ENDS
        for xe, he in ENDS:
            i = np.argmin(abs(x - xe)); hold[i] = 1e8; want[i] = -he
        W[0] += T * hf / (xf - WHEEL[0]); W[-1] += T * hr / (WHEEL[-1] - xr)
        s1 = ((x[:-1] >= xr - dx/2) & (x[:-1] < xf - dx/2)).astype(float)
        s2 = ((x[1:-1] > xr + dx/2) & (x[1:-1] < xf - dx/2)).astype(float)
        K = dx * (T * D1.T @ sp.diags(s1) @ D1 + EI * D2.T @ sp.diags(s2) @ D2) + 1e-3 * sp.identity(N)

    def curve(z):                               # yield pressure and its slope
        z = np.maximum(z, 1e-12)
        c, k = B * z**n, KU * z
        return np.where(c < k, c, k), np.where(c < k, n * B * z**(n-1), KU)

    d = x[:, None] - WHEEL[None, :]
    lift = np.where(abs(d) < .3, RADIUS - np.sqrt(np.maximum(RADIUS**2 - d*d, 1e-6)), 9.)
    see = np.searchsorted(x, WHEEL[-1] - .5)    # behind the last wheel
    zm, zp, w, H = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(5)
    ruts, work, feed = [], [], np.zeros((2, 3*m))
    for ps in range(passes):
        tile = np.arange(N) % (3*m)             # start on the last pass's ground, everywhere
        zm, zp = feed[0][tile].copy(), feed[1][tile].copy()
        if ps: w, H = np.maximum(zp, 0), H*0 + zp.mean()
        trail = []
        for st in range(int((-WHEEL[-1] + 1.4) / dx)):
            if st:
                for v, f in ((zm, feed[0]), (zp, feed[1])):
                    v[:-1] = v[1:].copy(); v[-1] = f[(N - 1 + st) % (3*m)]
                if kind != 'nodes': w[:-1] = w[1:].copy()
            if kind == 'chain':                 # pins on the ground they lie on
                r = np.arange(N) + st % m
                A = sp.csr_matrix((np.r_[1 - r % m / m, r % m / m], (np.r_[:N, :N], np.r_[r // m, r // m + 1])))
                A = A[:, np.asarray(abs(A).sum(0)).ravel() > 0]
            Q = A if A is not None else sp.identity(N, format='csr')
            a = sl.spsolve((Q.T @ Q + 1e-9 * sp.identity(Q.shape[1])).tocsc(), Q.T @ w)
            KQ = K if kind == 'nodes' else Q.T @ K @ Q

            def state(a, H):
                w = Q @ a
                y, dy = curve(w)
                p = np.where(w > zm, y, KU * np.maximum(w - zp, 0))
                dp = np.where(w > zm, dy, np.where(w > zp, KU, 0))
                de = np.maximum(H[None, :] - lift - w[:, None], 0)
                ga = KQ @ a + Q.T @ (dx * (WIDTH * p - KFACE * de.sum(1)) + hold * (w - want))
                return w, dp, de > 0, ga, KFACE * dx * de.sum(0) - W

            for _ in range(80):
                w, dp, on, ga, gH = state(a, H)
                if max(abs(ga).max(), abs(gH).max()) < .05: break
                J11 = KQ + Q.T @ sp.diags(dx * (WIDTH * dp + KFACE * on.sum(1)) + hold + 1e-3) @ Q
                J12 = sp.csr_matrix(-KFACE * dx * (Q.T @ on.astype(float)))
                J = sp.bmat([[J11, J12], [J12.T, sp.diags(KFACE * dx * on.sum(0) + 1e3)]], format='csc')
                u = sl.spsolve(J, -np.r_[ga, gH])
                f, r0 = 1., np.hypot(np.linalg.norm(ga), np.linalg.norm(gH))
                for _ in range(12):
                    q = state(a + f*u[:-5], H + f*u[-5:])
                    if np.hypot(np.linalg.norm(q[3]), np.linalg.norm(q[4])) < r0 * (1 - .1*f): break
                    f *= .5
                a, H = a + f*u[:-5], H + f*u[-5:]
            else:
                sys.exit('track_strip: no equilibrium found (%s, %s, EI %g)' % (kind, soil, EI))
            new = np.maximum(zm, w)
            zp = np.where(new > zm, new - curve(new)[0] / KU, zp)
            zm = new
            trail.append((zm[see], zp[see]))
        feed = np.array(trail)[-3*m:].T
        ruts.append(feed[1].mean() * 1e3)
        zz = np.linspace(0, 1, 400)[:, None] * feed[0][None, :]
        yy = curve(zz)[0]
        work.append(np.mean(np.trapezoid(yy, zz, axis=0) - yy[-1]**2 / 2 / KU))
    return ruts, work


def match(a):
    soil, T = a
    chain, lo, hi = roll('chain', soil, T)[0][0], 1., 1000.
    for _ in range(9):
        mid = (lo * hi) ** .5
        if roll('beam', soil, T, mid)[0][0] > chain: lo = mid
        else: hi = mid
    return soil, T, chain, roll('beam', soil, T)[0][0], (lo * hi) ** .5


def placed(a):
    return a, roll('nodes', a[0], EI=75., nodes=a[1])[0][0]


def passes(a):
    return a, roll(a[1], a[0], EI=a[2], passes=3)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'match'
    with ProcessPoolExecutor() as ex:
        if what == 'match':
            print('soil  tension   shoes\' rut   no stiffness   EI that matches the shoes   T P^2/9')
            for s, T, c, b, e in ex.map(match, [(s, T) for s in SOIL for T in (17.8e3, 23.8e3)]):
                print('%-5s %5.1f kN  %6.1f mm  %8.1f mm  %12.0f N m^2  %16.0f' % (s, T/1e3, c, b, e, T * PITCH**2 / 9))
        elif what == 'nodes':
            P = [(-d, 0., d) for d in (.10, .12, .14, .16, .18)] + [(-.186, -.046, .094), (-.094, .046, .186)]
            print('three nodes a wheel, by their places from it; rut in mm')
            for (s, p), r in ex.map(placed, [(s, p) for s in SOIL for p in P]):
                print('%-5s %+.3f %+.3f %+.3f  %6.1f' % ((s,) + p + (r,)))
        elif what == 'passes':
            for (s, k, e), (r, w) in ex.map(passes, [(s, k, e) for s in SOIL for k, e in (('chain', 0.), ('beam', 75.))]):
                print('%-5s %-5s ruts %s mm; passes 2 and 3 add %.0f%% and %.0f%% of the first\'s work' % (
                    s, k, ', '.join('%.1f' % v for v in r), 100 * (w[1] - w[0]) / w[0], 100 * (w[2] - w[1]) / w[0]))
        else:
            sys.exit(__doc__)
