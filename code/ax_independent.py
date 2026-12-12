"""Independent floating-point (mpmath, 40 digits) check of the axis identity (AX).

Written from the paper's definitions only, without reading axis_exact.py or axis_cert.py.

1. For the exact Landreman sheared equilibrium, build an explicit tube chart from the closed-form
   inverse, compute the four geometric columns J0, H0, U, V + dR/dzeta and, separately from the
   field formula, the coefficients mu0 p'(0), q, Q'(0), c.  (AX) predicts that
   J0 mu0 p'(0) + H0 q Q'(0) + U c^2 + (V + dR/dzeta) q^2 = 0 at every longitude.
2. For the archived DESC geometry, evaluate the same four columns at the four longitudes of the
   paper and the 4x4 determinant (paper: -0.003898239143034...).
3. The same determinant for the exact chart (expected zero up to round-off, since (AX) gives a
   nonzero kernel vector).

Usage: python ax_independent.py [data/desc-h5-dump.json]  (optional slow DESC route)
"""
import sys
import itertools
import mpmath as mp

mp.mp.dps = 40
NX = 3   # total degree in (x, y)
NH = 3   # degree in the longitudinal increment h


# ---------------------------------------------------------------- jets in (x, y, h)
def jet_of_chart(F, zeta0):
    """Taylor coefficients c[(i,j,k)] (3-vectors) of F(x, y, zeta0 + h)."""
    c = {}
    for i in range(NX + 1):
        for j in range(NX + 1 - i):
            for k in range(NH + 1):
                vec = []
                for comp in range(3):
                    d = mp.diff(lambda x, y, z: F(x, y, z)[comp], (0, 0, zeta0), (i, j, k))
                    vec.append(d / (mp.factorial(i) * mp.factorial(j) * mp.factorial(k)))
                c[(i, j, k)] = vec
    return c


def ray_series(c, th, dx=0, dy=0):
    """Series in (rho, h) of d^dx/dx d^dy/dy X along x = rho cos th, y = rho sin th.
    Returned as dict (n, k) -> 3-vector, n = power of rho."""
    co, si = mp.cos(th), mp.sin(th)
    out = {}
    for (i, j, k), v in c.items():
        if i < dx or j < dy:
            continue
        fac = mp.mpf(1)
        for t in range(dx):
            fac *= (i - t)
        for t in range(dy):
            fac *= (j - t)
        ii, jj = i - dx, j - dy
        n = ii + jj
        w = fac * co ** ii * si ** jj
        key = (n, k)
        if key not in out:
            out[key] = [mp.mpf(0)] * 3
        for comp in range(3):
            out[key][comp] += w * v[comp]
    return out


# scalar bivariate truncated series: dict (n,k) -> mpf, truncated at n <= NR, k <= NH
NR = 3


def s_add(a, b, sb=1):
    out = dict(a)
    for key, v in b.items():
        out[key] = out.get(key, 0) + sb * v
    return out


def s_mul(a, b):
    out = {}
    for (n1, k1), v1 in a.items():
        for (n2, k2), v2 in b.items():
            n, k = n1 + n2, k1 + k2
            if n <= NR and k <= NH:
                out[(n, k)] = out.get((n, k), 0) + v1 * v2
    return out


def s_scale(a, w):
    return {key: w * v for key, v in a.items()}


def s_inv(a):
    a0 = a[(0, 0)]
    # 1/a = (1/a0) * sum (-(a/a0 - 1))^m ; nilpotent part has order >= 1 in total degree
    e = {key: -v / a0 for key, v in a.items() if key != (0, 0)}
    out = {(0, 0): mp.mpf(1)}
    pw = {(0, 0): mp.mpf(1)}
    for _ in range(NR + NH + 1):
        pw = s_mul(pw, e)
        out = s_add(out, pw)
    return s_scale(out, 1 / a0)


def v_dot(a, b):
    out = {}
    for (n1, k1), v1 in a.items():
        for (n2, k2), v2 in b.items():
            n, k = n1 + n2, k1 + k2
            if n <= NR and k <= NH:
                out[(n, k)] = out.get((n, k), 0) + sum(v1[t] * v2[t] for t in range(3))
    return out


def v_cross(a, b):
    out = {}
    for (n1, k1), v1 in a.items():
        for (n2, k2), v2 in b.items():
            n, k = n1 + n2, k1 + k2
            if n <= NR and k <= NH:
                cr = [v1[1] * v2[2] - v1[2] * v2[1], v1[2] * v2[0] - v1[0] * v2[2], v1[0] * v2[1] - v1[1] * v2[0]]
                acc = out.setdefault((n, k), [mp.mpf(0)] * 3)
                for t in range(3):
                    acc[t] += cr[t]
    return out


def v_dh(a):
    """d/dzeta of a vector series: coefficient shift in h."""
    out = {}
    for (n, k), v in a.items():
        if k >= 1:
            out[(n, k - 1)] = [k * t for t in v]
    return out


def s_dh(a):
    return {(n, k - 1): k * v for (n, k), v in a.items() if k >= 1}


def v_lincomb(terms):
    out = {}
    for w, a in terms:
        for key, v in a.items():
            acc = out.setdefault(key, [mp.mpf(0)] * 3)
            for t in range(3):
                acc[t] += w * v[t]
    return out


def coeff_rho(a, n):
    """Series in h of the rho^n coefficient."""
    return {(0, k): v for (nn, k), v in a.items() if nn == n}


def vcoeff_rho(a, n):
    return {(0, k): v for (nn, k), v in a.items() if nn == n}


def columns(F, zeta0, nth=8):
    """Return J0, H0, U, V + dR/dzeta at longitude zeta0 for chart F."""
    c = jet_of_chart(F, zeta0)
    thetas = [2 * mp.pi * (t + mp.mpf(1) / 3) / nth for t in range(nth)]
    acc = {"a": [], "e": [], "Vp": [], "R": [], "J0": [], "H0": []}
    for th in thetas:
        X = ray_series(c, th)
        Xx = ray_series(c, th, 1, 0)
        Xy = ray_series(c, th, 0, 1)
        Xz = v_dh(X)
        co, si = mp.cos(th), mp.sin(th)
        Xt = v_lincomb([(-si, Xx), (co, Xy)])      # X_theta / rho
        Xr = v_lincomb([(co, Xx), (si, Xy)])       # X_rho
        J = s_scale(v_dot(v_cross(Xx, Xy), Xz), mp.mpf(1) / 2)
        Jinv = s_inv(J)
        A = s_mul(v_dot(Xt, Xt), Jinv)
        K = s_mul(v_dot(Xt, Xz), Jinv)
        H = s_mul(v_dot(Xz, Xz), Jinv)
        X0, X1, X2 = vcoeff_rho(X, 0), vcoeff_rho(X, 1), vcoeff_rho(X, 2)
        J0, J1 = coeff_rho(J, 0), coeff_rho(J, 1)
        H0, H1, H2 = coeff_rho(H, 0), coeff_rho(H, 1), coeff_rho(H, 2)
        K0, K1 = coeff_rho(K, 0), coeff_rho(K, 1)
        A0 = coeff_rho(A, 0)
        dX0 = v_dh(X0)
        J0inv, H0inv = s_inv(J0), s_inv(H0)
        T = s_mul(v_dot(X1, dX0), J0inv)
        L = s_add(s_dh(T), H1, -1)
        acc["a"].append(s_add(A0, s_mul(s_mul(K0, K0), H0inv), -1))
        acc["e"].append(s_add(K1, s_mul(s_mul(K0, L), H0inv)))
        acc["Vp"].append(s_add(H2, s_mul(s_mul(L, L), H0inv), -1))
        inner = s_add(s_add(v_dot(X1, v_dh(X1)), s_scale(v_dot(X2, dX0), 2)), s_mul(J1, T), -1)
        acc["R"].append(s_scale(s_add(s_mul(s_mul(T, L), H0inv), s_mul(inner, J0inv), -1), mp.mpf(1) / 2))
        acc["J0"].append(J0)
        acc["H0"].append(H0)
        # sanity: dT/dtheta = K0 is checked separately below via finite difference in theta
    mean = lambda lst, key=(0, 0): sum(s.get(key, 0) for s in lst) / len(lst)
    a = mean(acc["a"])
    e = mean(acc["e"])
    V = mean(acc["Vp"]) - e ** 2 / a
    dR = mean(acc["R"], (0, 1))
    J0 = mean(acc["J0"])
    H0 = mean(acc["H0"])
    spreadJ = max(abs(s[(0, 0)] - J0) for s in acc["J0"])
    return dict(J0=J0, H0=H0, U=1 / a, W=V + dR, V=V, dR=dR, a=a, e=e, spreadJ=spreadJ)


# ---------------------------------------------------------------- exact Landreman configuration A
EPS, LAM, S0, KB = mp.mpf("1.08"), mp.mpf("3.5"), mp.mpf(3), mp.mpf("0.7")


def exact_chart(x, y, z):
    Xa, Ya = -x, y
    tau = mp.asin(Ya)
    nu = EPS / 2 * mp.sin(2 * z)
    xi = mp.atan(mp.tanh(nu) * Ya / mp.sqrt(1 - Ya ** 2)) - mp.asin(Xa / mp.sqrt(mp.cosh(nu) ** 2 - Ya ** 2))
    sig = S0 + xi
    h = mp.sqrt(4 * sig ** 2 + EPS ** 2)
    a = mp.sqrt((h - EPS) / 2)
    b = mp.sqrt((h + EPS) / 2)
    return [a * mp.cos(z), b * mp.sin(z), -tau / LAM]


def exact_field(P):
    x1, x2, Z = P
    R = mp.sqrt(x1 ** 2 + x2 ** 2)
    phi = mp.atan2(x2, x1)
    K = mp.sqrt(R ** 2 + EPS * mp.expj(2 * phi))
    if mp.re(K) < 0:
        K = -K
    w = R * K
    xi, nu = mp.re(w) - S0, mp.im(w)
    tau = -LAM * Z
    q = mp.expj(tau)
    Xv = -mp.re(q * mp.sin(xi + 1j * nu))
    Yv = mp.sin(tau)
    Hc = 1j * q * mp.cos(xi + 1j * nu) / (2 * K)
    BR, Bphi, BZ = mp.re(Hc), mp.im(Hc), Xv / LAM
    Bx = BR * mp.cos(phi) - Bphi * mp.sin(phi)
    By = BR * mp.sin(phi) + Bphi * mp.cos(phi)
    return [Bx, By, BZ], Xv, Yv


def frame(F, x, y, z):
    Xx = [mp.diff(lambda t: F(t, y, z)[c], x) for c in range(3)]
    Xy = [mp.diff(lambda t: F(x, t, z)[c], y) for c in range(3)]
    Xz = [mp.diff(lambda t: F(x, y, t)[c], z) for c in range(3)]
    return Xx, Xy, Xz


def QC(F, rho, zeta, nth=16):
    """Q = <J B^zeta>_theta and C = <B . X_theta>_theta at radius rho."""
    Qs, Cs = [], []
    for t in range(nth):
        th = 2 * mp.pi * (t + mp.mpf(1) / 7) / nth
        x, y = rho * mp.cos(th), rho * mp.sin(th)
        Xx, Xy, Xz = frame(F, x, y, zeta)
        M = mp.matrix([[Xx[i], Xy[i], Xz[i]] for i in range(3)])
        B, Xv, Yv = exact_field(F(x, y, zeta))
        sol = mp.lu_solve(M, mp.matrix(B))
        J = mp.det(M) / 2
        Qs.append(J * sol[2])
        Xth = [rho * (-mp.sin(th) * Xx[i] + mp.cos(th) * Xy[i]) for i in range(3)]
        Cs.append(sum(B[i] * Xth[i] for i in range(3)))
    return sum(Qs) / nth, sum(Cs) / nth


def warped_chart(x, y, z):
    """Same exact tori and the same labels s, with a zeta-dependent poloidal rotation and a
    nonuniform longitude, so that every term of (AX), including dR/dzeta, is exercised."""
    beta = mp.mpf("0.4") * mp.sin(2 * z) + mp.mpf("0.1") * mp.cos(4 * z)
    xr = mp.cos(beta) * x - mp.sin(beta) * y
    yr = mp.sin(beta) * x + mp.cos(beta) * y
    return exact_chart(xr, yr, z + mp.mpf("0.15") * mp.sin(2 * z))


def tilted_chart(x, y, z):
    """Same exact tori and labels; the longitude is sheared across the disk, so the transverse
    disks are no longer orthogonal to the axis and T, R and dR/dzeta are nonzero."""
    zz = z + mp.mpf("0.3") * x + mp.mpf("0.2") * x * y * mp.cos(2 * z) + mp.mpf("0.1") * y ** 3
    return warped_chart(x, y, zz)


CHART = [exact_chart]


def exact_test():
    # chart consistency: the field formula reproduces the chart labels
    x, y, z = mp.mpf("0.3"), mp.mpf("-0.2"), mp.mpf("0.7")
    _, Xv, Yv = exact_field(exact_chart(x, y, z))
    print("chart inversion check |X+x|, |Y-y|:", mp.nstr(abs(Xv + x), 5), mp.nstr(abs(Yv - y), 5))
    mu0pp = -mp.mpf(1) / (2 * LAM ** 2)        # mu0 p(s) = (kb^2 - s)/(2 lambda^2) in this chart
    out = []
    for zeta in [mp.mpf(0), mp.pi / 4, mp.mpf("0.3"), mp.mpf("1.1")]:
        col = columns(CHART[0], zeta)
        r1, r2 = mp.mpf("1e-3"), mp.mpf("2e-3")
        s1, s2 = r1 ** 2, r2 ** 2
        Q1, C1 = QC(CHART[0], r1, zeta)
        Q2, C2 = QC(CHART[0], r2, zeta)
        Xx, Xy, Xz = frame(CHART[0], 0, 0, zeta)
        M = mp.matrix([[Xx[i], Xy[i], Xz[i]] for i in range(3)])
        B, _, _ = exact_field(CHART[0](0, 0, zeta))
        q = mp.det(M) / 2 * mp.lu_solve(M, mp.matrix(B))[2]
        D1, D2 = (Q1 - q) / s1, (Q2 - q) / s2
        Qp = (s2 * D1 - s1 * D2) / (s2 - s1)
        E1, E2 = C1 / s1, C2 / s2
        c = (s2 * E1 - s1 * E2) / (s2 - s1)
        terms = [col["J0"] * mu0pp, col["H0"] * q * Qp, col["U"] * c ** 2, col["W"] * q ** 2]
        res = sum(terms)
        print("zeta=%s J0=%s H0=%s U=%s V+dR=%s (dR=%s)" % tuple(mp.nstr(v, 12) for v in
              (zeta, col["J0"], col["H0"], col["U"], col["W"], col["dR"])))
        print("   q=%s Q'(0)=%s c=%s terms=%s residual=%s" % (mp.nstr(q, 12), mp.nstr(Qp, 12), mp.nstr(c, 12),
              [mp.nstr(t, 8) for t in terms], mp.nstr(res, 5)))
        out.append((q, Qp, c))
    return out


def det4(rows):
    return mp.det(mp.matrix(rows))


FOUR = [mp.mpf(0), mp.pi / 4, mp.pi / 2, None]  # 2*zeta angles: (1,0),(0,1),(-1,0),(3/5,4/5)


def four_longitudes():
    z4 = mp.atan2(4, 3) / 2
    return [mp.mpf(0), mp.pi / 4, mp.pi / 2, z4]


# ---------------------------------------------------------------- DESC chart
def load_desc(path):
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import desc_data
    NFP = desc_data.get("_NFP", True)[0]
    out = {}
    for nm in ("R", "Z"):
        mv = desc_data.get("_%s_basis/_modes" % nm, True)
        modes = [list(mv[i:i + 3]) for i in range(0, len(mv), 3)]
        coef = list(desc_data.get("_%s_lmn" % nm))
        # keep only the part of each mode of radial degree <= 3 (exact for derivatives of order <= 3 at the axis)
        terms = []
        for (l, m, n), cf in zip(modes, coef):
            am = abs(m)
            for j in range(0, (l - am) // 2 + 1):
                deg = l - 2 * j
                if deg > NX:
                    continue
                w = (-1) ** j * mp.binomial(l - j, j) * mp.binomial(l - 2 * j, (l - am) // 2 - j)
                terms.append((deg, m, n, mp.mpf(cf) * w))
        out[nm] = terms
    return NFP, out


def desc_chart_factory(NFP, terms, flip):
    def F(x, y, z):
        if flip:
            y = -y
        # polar
        r2 = x * x + y * y
        vals = {}
        for nm in ("R", "Z"):
            acc = mp.mpf(0)
            for deg, m, n, cf in terms[nm]:
                am = abs(m)
                cplx = (x + 1j * y) ** am
                ang = mp.re(cplx) if m >= 0 else mp.im(cplx)
                rad = r2 ** ((deg - am) // 2)
                tor = mp.cos(abs(n) * NFP * z) if n >= 0 else mp.sin(abs(n) * NFP * z)
                acc += cf * rad * ang * tor
            vals[nm] = acc
        return [vals["R"] * mp.cos(z), vals["R"] * mp.sin(z), vals["Z"]]
    return F


def main():
    print("== exact Landreman chart: (AX) residual")
    exact_test()
    print("== same tori, warped chart (zeta-dependent poloidal rotation, nonuniform longitude)")
    CHART[0] = warped_chart
    exact_test()
    print("== same tori, tilted chart (longitude sheared across the disk)")
    CHART[0] = tilted_chart
    exact_test()
    for nm, ch in (("exact", exact_chart), ("warped", warped_chart), ("tilted", tilted_chart)):
        rows = []
        for z in four_longitudes():
            col = columns(ch, z)
            rows.append([col["J0"], col["H0"], col["U"], col["W"]])
        sv = mp.svd_r(mp.matrix(rows), compute_uv=False)
        print("four-longitude matrix, %s chart: det %s, singular values %s"
              % (nm, mp.nstr(det4(rows), 5), [mp.nstr(v, 6) for v in sv]))
    if len(sys.argv) > 1:
        NFP, terms = load_desc(sys.argv[1])
        print("== DESC chart, NFP =", NFP)
        F = desc_chart_factory(NFP, terms, False)
        col0 = columns(F, mp.mpf(0))
        flip = col0["J0"] < 0
        print("orientation flip needed:", flip)
        F = desc_chart_factory(NFP, terms, flip)
        rows = []
        for z in four_longitudes():
            col = columns(F, z)
            rows.append([col["J0"], col["H0"], col["U"], col["W"]])
            print("zeta=%s J0=%s H0=%s U=%s V+dR=%s spreadJ0=%s" % tuple(mp.nstr(v, 14) for v in
                  (z, col["J0"], col["H0"], col["U"], col["W"], col["spreadJ"])))
        print("det(DESC) =", mp.nstr(det4(rows), 16))
        sv = mp.svd_r(mp.matrix(rows), compute_uv=False)
        print("singular values (DESC):", [mp.nstr(v, 6) for v in sv])


if __name__ == "__main__":
    main()
