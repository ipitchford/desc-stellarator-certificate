"""Figures for the manuscript (floating-point illustration; the certified bounds come from the replay).

Usage: python figures.py data/desc-h5-dump.json AX_COLUMNS_LOG OUTDIR
"""
import sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

path, axlog, out = sys.argv[1], sys.argv[2], sys.argv[3]
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import desc_data
desc_data.use(path)
NFP = desc_data.get("_NFP", True)[0]
mu = 1.25663706127e-6
eps, lam = 1.08, 3.5
p = np.array(desc_data.get("_pressure/_params"))
cu = np.array(desc_data.get("_current/_params"))
Psi = desc_data.get("_Psi")[0]


def series(nm):
    return np.array(desc_data.get("_%s_lmn" % nm)), np.array(desc_data.get("_%s_basis/_modes" % nm, True)).reshape(-1, 3)


def radial(l, m):
    m = abs(m)
    c = np.zeros(l + 1)
    for k in range((l - m) // 2 + 1):
        c[l - 2 * k] += (-1) ** k * math.comb(l - k, k) * math.comb(l - 2 * k, (l - m) // 2 - k)
    return np.polynomial.Polynomial(c)


def ang(m, x, d=0):
    a = abs(m)
    arg = a * x + d * np.pi / 2
    return (a ** d) * (np.cos(arg) if m >= 0 else np.sin(arg))


def ev(nm, r, th, ph, dr=0, dth=0, dph=0):
    co, mo = series(nm)
    out = np.zeros(np.broadcast(r, th, ph).shape)
    for c, (l, m, n) in zip(co, mo):
        P = radial(l, m)
        for _ in range(dr):
            P = P.deriv()
        out = out + c * P(r) * ang(m, th, dth) * ang(n, NFP * ph, dph) * NFP ** dph
    return out


def analytic(R, Z, ph):
    K = np.sqrt(R * R + eps * np.exp(2j * ph))
    K = np.where(K.real < 0, -K, K)
    w = R * K
    xi, nu = w.real - 3, w.imag
    q = np.exp(-1j * lam * Z)
    X = -(q * np.sin(xi + 1j * nu)).real
    Y = q.imag
    H = 1j * q * np.cos(xi + 1j * nu) / (2 * K)
    return X, Y, np.array([H.real, H.imag, X / lam])


# ---------------- Figure 1: cross-sections and coordinate discrepancy
fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.2), gridspec_kw={"width_ratios": [1, 1, 1.15]})
th = np.linspace(0, 2 * np.pi, 400)
for ax, ph0, ttl in ((axs[0], 0.0, r"$\phi=0$"), (axs[1], np.pi / 4, r"$\phi=\pi/4$")):
    for rr in [0.25, 0.5, 0.75, 1.0]:
        R = ev("R", rr, th, ph0)
        Z = ev("Z", rr, th, ph0)
        ax.plot(R, Z, color="#1f4e79", lw=1.6)
    # exact surfaces: level sets of X^2+Y^2 at the matched label t(s), drawn by contouring
    Rg, Zg = np.meshgrid(np.linspace(1.25, 2.15, 500), np.linspace(-0.26, 0.26, 300))
    X, Y, _ = analytic(Rg, Zg, ph0)
    S = X ** 2 + Y ** 2
    ap1 = -2 * lam ** 2 * mu * np.polynomial.polynomial.polyval(1.0, p[1:])
    levels = []
    for rr in [0.25, 0.5, 0.75, 1.0]:
        s = rr * rr
        ap = -2 * lam ** 2 * mu * np.polynomial.polynomial.polyval(s, p[1:])
        levels.append(s * (ap + 0.49 - ap1))
    ax.contour(Rg, Zg, S, levels=sorted(levels), colors="#e07b00", linestyles="--", linewidths=1.2)
    R0 = ev("R", 0.0, 0.0, ph0)
    Z0 = ev("Z", 0.0, 0.0, ph0)
    ax.plot([R0], [Z0], "k+", ms=9)
    ax.set_aspect("equal")
    ax.set_xlabel("R (m)")
    ax.set_ylabel("Z (m)")
    ax.set_title("Cross-section at " + ttl)
axs[0].plot([], [], color="#1f4e79", lw=1.6, label="DESC surfaces")
axs[0].plot([], [], color="#e07b00", ls="--", lw=1.2, label="exact surfaces (matched labels)")
fig.legend(*axs[0].get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.06, 0.04), ncol=2, fontsize=8, frameon=False)
# discrepancy map at phi=0
rr = np.linspace(0, 1, 121)[:, None]
tt = np.linspace(0, 2 * np.pi, 241)[None, :]
R = ev("R", rr, tt, 0.0)
Z = ev("Z", rr, tt, 0.0)
X, Y, _ = analytic(R, Z, 0.0)
s = rr ** 2
ap = -2 * lam ** 2 * mu * np.polynomial.polynomial.polyval(s, p[1:])
kh = rr * np.sqrt(ap)
d = np.hypot(X + kh * np.cos(tt), Y - kh * np.sin(tt)) * 1e6
pc = axs[2].pcolormesh(rr * np.cos(tt), rr * np.sin(tt), d, shading="auto", cmap="viridis")
axs[2].set_aspect("equal")
axs[2].set_xlabel(r"$\rho\cos\theta$")
axs[2].set_ylabel(r"$\rho\sin\theta$")
axs[2].set_title("Coordinate discrepancy at $\\phi=0$\n(millionths; certified bound 34.5 and 19.6\nper coordinate over the whole solid)", fontsize=9)
cb = fig.colorbar(pc, ax=axs[2], fraction=0.046)
cb.set_label(r"$|(X+\hat k\cos\theta,\ Y-\hat k\sin\theta)|\times10^{6}$")
fig.tight_layout()
fig.savefig(out + "/fig1_sections.pdf")
print("fig1 max sampled coordinate discrepancy (millionths) at phi=0:", d.max())

# ---------------- Figure 2: certified bounds versus sampled maxima
rng = np.random.default_rng(7)
N = 60000
r = np.sqrt(rng.random(N))
r[:1000] = 1.0
r[1000:2000] = rng.random(1000) * 0.02
th = rng.random(N) * 2 * np.pi
ph = rng.random(N) * 2 * np.pi
s = r * r
R = ev("R", r, th, ph); Z = ev("Z", r, th, ph)
A = ev("R", r, th, ph, dr=1); B = ev("Z", r, th, ph, dr=1)
C = ev("R", r, th, ph, dth=1) / r; Dd = ev("Z", r, th, ph, dth=1) / r
E = ev("R", r, th, ph, dph=1); F = ev("Z", r, th, ph, dph=1)
Lt = ev("L", r, th, ph, dth=1); Lp = ev("L", r, th, ph, dph=1)
J = R * (B * C - A * Dd)
cf = [5.937909367242306, .2638213781050156, .01564497489747604, .000999624445918963, .00006256230363911614,
      -.00001295541931706614, -.0000007535165643765, -.00000003789625318522, .0000000007009693396,
      .0000000008870828884, .00000000004001437284, .00000000000206293319]
g = np.polynomial.chebyshev.chebval(2 * s - 1, cf)
M = Psi / np.pi
u = 1 + Lt
Bn = np.array([M * (r * (g - Lp) * C + u * E), M * u * R, M * (r * (g - Lp) * Dd + u * F)]) / J
X, Y, Bs = analytic(R, Z, ph)
ap = -2 * lam ** 2 * mu * np.polynomial.polynomial.polyval(s, p[1:])
kh = r * np.sqrt(ap)
mup = mu * np.polynomial.polynomial.polyval(s, p)
vals = [
    (r"$X+\hat k\cos\theta$", abs(X + kh * np.cos(th)).max(), 34.54e-6),
    (r"$Y-\hat k\sin\theta$", abs(Y - kh * np.sin(th)).max(), 19.63e-6),
    (r"$\mu_0(p-p_*)$", abs(mup - (0.49 - X * X - Y * Y) / (2 * lam ** 2)).max(), 0.609e-6),
    (r"$J\,\Delta\mathcal{B}_R$", abs(J * (Bn[0] - Bs[0])).max(), 4.218e-6),
    (r"$J\,\Delta\mathcal{B}_\phi$", abs(J * (Bn[1] - Bs[1])).max(), 2.880e-6),
    (r"$J\,\Delta\mathcal{B}_Z$", abs(J * (Bn[2] - Bs[2])).max(), 2.457e-6),
]
fig, ax = plt.subplots(figsize=(7.2, 3.6))
x = np.arange(len(vals))
ax.bar(x - 0.2, [v[1] for v in vals], 0.38, color="#9db9d5", label="largest value at 60,000 random points (floating point)")
ax.bar(x + 0.2, [v[2] for v in vals], 0.38, color="#1f4e79", label="certified bound over the whole solid torus")
ax.set_yscale("log")
ax.set_xticks(x)
ax.set_xticklabels([v[0] for v in vals])
ax.set_ylabel("magnitude (SI units, see text)")
ax.set_title("The six discrepancies bounded in the main certificate")
ax.legend(fontsize=8, frameon=False, loc="upper right")
ax.set_ylim(1e-7, 2e-4)
fig.tight_layout()
fig.savefig(out + "/fig2_budget.pdf")
for v in vals:
    print("fig2", v[0], "sampled %.4g bound %.4g ratio %.2f" % (v[1], v[2], v[1] / v[2]))

# ---------------- Figure 3: the axis identity along the axis
rows = []
for line in open(axlog):
    parts = line.split()
    if len(parts) == 6:
        try:
            rows.append([float(t) for t in parts])
        except ValueError:
            pass
a = np.array(rows)
fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.6))
z = a[:, 0] * NFP
for k, nm, col in ((1, "$J_0$", "#1f4e79"), (2, "$H_0$", "#e07b00"), (3, "$U$", "#2a9d5c"), (4, "$V+\\partial_\\zeta R$", "#a23b72")):
    axs[0].plot(z, a[:, k] / np.abs(a[:, k]).max(), color=col, label=nm)
axs[0].set_xlabel(r"$N_{fp}\,\zeta$ (one field period)")
axs[0].set_ylabel("value / max |value|")
axs[0].set_title("The four geometric axis functions of the DESC surfaces")
axs[0].legend(fontsize=8, frameon=False, ncol=2)
axs[1].semilogy(z, np.abs(a[:, 5]), color="#1f4e79", label="DESC surfaces, file profiles")
# exact witness: residuals from ax_independent.log (four longitudes, three charts)
axs[1].semilogy([0, 0.6, 2.2, np.pi / 2], [8.8e-13, 9.4e-13, 1.06e-12, 1.08e-12], "o", color="#e07b00",
                label="exact witness surfaces (any chart)")
axs[1].set_xlabel(r"$N_{fp}\,\zeta$")
axs[1].set_ylabel("|(AX) residual| / largest term")
axs[1].set_title("How nearly the axis identity holds")
axs[1].legend(fontsize=8, frameon=False)
axs[1].set_ylim(1e-14, 1e-1)
fig.tight_layout()
fig.savefig(out + "/fig3_axis.pdf")
print("fig3 max relative residual DESC", np.abs(a[:, 5]).max(), "min", np.abs(a[:, 5]).min())
