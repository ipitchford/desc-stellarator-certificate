"""Reusable axis-compatibility diagnostic for a DESC fixed-boundary output (floating point, mpmath).

For a DESC equilibrium (HDF5 file exported to text with `python code/desc_data.py export FILE.h5 OUT.json`) this computes, from the stored R_lmn, Z_lmn only, the four
geometric axis functions J0, H0, U, V + dR/dzeta of the paper's axis identity (AX) along the
magnetic axis, then
  * the 4x4 four-longitude matrix, its determinant and normalized singular values;
  * the pointwise (AX) residual obtained by inserting the file's own profiles
      mu0 p'(0), q = Psi/(2 pi), Q'(0) = 0, c = mu0 I'(0)/(2 pi)
    (valid for DESC files whose stored profiles are pressure and current power series in s),
    relative to the size of the individual terms;
  * the longitudinal mean of (AX) and the pressure-slope change that would repair it.

This is a floating-point diagnostic.  The rigorous sign certificate for the benchmark file is
code/axis_exact.py (exact rationals).  Usage:
    python ax_columns.py EXPORT.json [npoints]      (data/desc-h5-dump.json for the benchmark)
"""
import sys
import math
import mpmath as mp
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import desc_data
import ax_independent as AXI  # jet algebra and column formulas written from the paper's definitions

mp.mp.dps = 30
MU0 = mp.mpf("1.25663706127e-6")


def xy_poly(deg, m):
    """Monomial dict {(i,j): coeff} of rho^deg * (cos|m|th or sin|m|th) in Cartesian x, y."""
    am = abs(m)
    # (x + i y)^am
    z = {}
    for k in range(am + 1):
        c = math.comb(am, k) * (1j) ** k
        z[(am - k, k)] = c
    ang = {key: (v.real if m >= 0 else v.imag) for key, v in z.items()}
    # (x^2 + y^2)^p
    p = (deg - am) // 2
    rad = {}
    for k in range(p + 1):
        rad[(2 * (p - k), 2 * k)] = math.comb(p, k)
    out = {}
    for (a1, b1), v1 in ang.items():
        if v1 == 0:
            continue
        for (a2, b2), v2 in rad.items():
            key = (a1 + a2, b1 + b2)
            out[key] = out.get(key, 0) + v1 * v2
    return out


def trig_taylor(freq, kind, zeta, nh):
    """Taylor coefficients in h of cos(freq*(zeta+h)) (kind 0) or sin (kind 1)."""
    out = []
    for k in range(nh + 1):
        # k-th derivative
        ph = freq * zeta + k * mp.pi / 2
        val = mp.cos(ph) if kind == 0 else mp.sin(ph)
        out.append(val * mp.mpf(freq) ** k / mp.factorial(k))
    return out


class DescFile:
    def __init__(self, path):
        desc_data.use(path)
        self.NFP = desc_data.get("_NFP", True)[0]
        self.Psi = mp.mpf(desc_data.get("_Psi")[0])
        self.terms = {}
        for nm in ("R", "Z"):
            mv = desc_data.get("_%s_basis/_modes" % nm, True)
            modes = [mv[i:i + 3] for i in range(0, len(mv), 3)]
            coef = list(desc_data.get("_%s_lmn" % nm))
            acc = {}
            for (l, m, n), cf in zip(modes, coef):
                am = abs(m)
                for j in range(0, (l - am) // 2 + 1):
                    deg = l - 2 * j
                    if deg > AXI.NX:
                        continue
                    w = (-1) ** j * math.comb(l - j, j) * math.comb(l - 2 * j, (l - am) // 2 - j)
                    key = (deg, m, n)
                    acc[key] = acc.get(key, 0) + mp.mpf(cf) * w
            self.terms[nm] = acc
        self.profiles = {}
        for nm in ("_pressure", "_current", "_iota"):
            if desc_data.has(nm + "/_params"):
                self.profiles[nm] = list(desc_data.get(nm + "/_params"))
                pass

    def jet(self, zeta, flip=False):
        nh = AXI.NH
        scal = {}
        for nm in ("R", "Z"):
            out = {}
            for (deg, m, n), cf in self.terms[nm].items():
                tor = trig_taylor(abs(n) * self.NFP, 0 if n >= 0 else 1, zeta, nh)
                for (i, j), v in xy_poly(deg, m).items():
                    sgn = (-1) ** j if flip else 1
                    for k in range(nh + 1):
                        key = (i, j, k)
                        out[key] = out.get(key, 0) + cf * v * sgn * tor[k]
            scal[nm] = out
        cz, sz = trig_taylor(1, 0, zeta, nh), trig_taylor(1, 1, zeta, nh)
        c = {}
        for (i, j, k), v in scal["R"].items():
            for k2 in range(nh + 1 - k):
                key = (i, j, k + k2)
                vec = c.setdefault(key, [mp.mpf(0)] * 3)
                vec[0] += v * cz[k2]
                vec[1] += v * sz[k2]
        for key, v in scal["Z"].items():
            vec = c.setdefault(key, [mp.mpf(0)] * 3)
            vec[2] += v
        return c


def columns_from_jet(c, nth=8):
    saved = AXI.jet_of_chart
    AXI.jet_of_chart = lambda F, z: c
    try:
        return AXI.columns(None, None, nth)
    finally:
        AXI.jet_of_chart = saved


def main():
    path = sys.argv[1]
    npts = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    D = DescFile(path)
    flip = columns_from_jet(D.jet(mp.mpf(0)))["J0"] < 0
    print("NFP", D.NFP, "Psi", D.Psi, "orientation flip", flip)
    p = D.profiles.get("_pressure")
    cur = D.profiles.get("_current")
    coeffs = None
    if p is not None and cur is not None:
        q = D.Psi / (2 * mp.pi)
        mu0pp = MU0 * mp.mpf(p[1])
        c = MU0 * mp.mpf(cur[1]) / (2 * mp.pi)
        coeffs = (mu0pp, mp.mpf(0), c ** 2, q ** 2)
        print("file profile coefficients mu0 p'(0), q Q'(0), c^2, q^2:", [mp.nstr(v, 10) for v in coeffs])
    z4 = [mp.mpf(0), mp.pi / 4 / D.NFP * 2 / 2, mp.pi / 2 / D.NFP * 2 / 2, mp.atan2(4, 3) / D.NFP]
    # four longitudes with (cos NFP zeta, sin NFP zeta) = (1,0),(0,1),(-1,0),(3/5,4/5)
    z4 = [mp.mpf(0), mp.pi / (2 * D.NFP), mp.pi / D.NFP, mp.atan2(4, 3) / D.NFP]
    rows = []
    for z in z4:
        col = columns_from_jet(D.jet(z, flip))
        row = [col["J0"], col["H0"], col["U"], col["W"]]
        rows.append(row)
        line = "zeta=%s J0=%s H0=%s U=%s V+dR=%s" % tuple(mp.nstr(v, 12) for v in [z] + row)
        if coeffs:
            terms = [row[i] * coeffs[i] for i in range(4)]
            res = sum(terms)
            line += "  AX residual %s relative %s" % (mp.nstr(res, 4), mp.nstr(abs(res) / max(abs(t) for t in terms), 4))
        print(line)
    Mx = mp.matrix(rows)
    print("four-longitude determinant", mp.nstr(mp.det(Mx), 16))
    # column-normalized singular values (scale-free)
    norms = [mp.norm(mp.matrix([r[i] for r in rows])) for i in range(4)]
    Mn = mp.matrix([[rows[a][b] / norms[b] for b in range(4)] for a in range(4)])
    sv = mp.svd_r(Mn, compute_uv=False)
    print("column-normalized singular values", [mp.nstr(v, 6) for v in sv])
    if npts:
        print("profile along the axis (zeta, J0, H0, U, V+dR, residual/term-scale)")
        for t in range(npts):
            z = 2 * mp.pi * t / (npts * D.NFP)
            col = columns_from_jet(D.jet(z, flip))
            row = [col["J0"], col["H0"], col["U"], col["W"]]
            rel = ""
            if coeffs:
                terms = [row[i] * coeffs[i] for i in range(4)]
                rel = mp.nstr(sum(terms) / max(abs(x) for x in terms), 6)
            print(mp.nstr(z, 8), *[mp.nstr(v, 10) for v in row], rel)


if __name__ == "__main__":
    main()
