"""Plots from files written by zad2.cpp / kappa_beta.cpp (no physics calculated here).
E_<N>.dat     : 120 blocks (one per d) of 5 lines "E_k[meV]  E_k-E_k_exact[meV]", blank line between blocks
psi_11.dat    : "x[nm] psi0 psi1 psi2 psi3 psi4"      (optional)
K_beta_<N>.dat : "beta kappa"  (from kappa_beta.cpp)    (optional)
"""
import glob, os, re
import numpy as np
import matplotlib.pyplot as plt

NK = 5
Eref = 10 * (np.arange(NK) + 0.5)
D_MIN, D_MAX = 1.0, 12.0                      # nm, same grid as in zad2.cpp

# ---------------- E_k(d), dE0(d), dEsum(d) ----------------
Ef = {}
for f in glob.glob("E_*.dat"):
    Ef[int(re.search(r"E_(\d+)\.dat", f).group(1))] = f
Ef = dict(sorted(Ef.items()))

E, dE, dgrid = {}, {}, {}
for N, f in Ef.items():
    raw = np.loadtxt(f).reshape(-1, NK, 2)    # loadtxt skips blank lines
    E[N], dE[N] = raw[:, :, 0], raw[:, :, 1]
    dgrid[N] = np.linspace(D_MIN, D_MAX, raw.shape[0])

if E:
    fig, axs = plt.subplots(1, len(E), figsize=(5 * len(E), 4), sharey=True, squeeze=False)
    for ax, N in zip(axs[0], E):
        for k in range(NK):
            ax.plot(dgrid[N], E[N][:, k], label=f"$E_{k}$")
            ax.axhline(Eref[k], color="gray", ls=":", lw=0.7)
        ax.set_title(f"N = {N}"); ax.set_xlabel("d [nm]"); ax.set_ylim(0, 80)
    axs[0][0].set_ylabel("E [meV]"); axs[0][0].legend()
    fig.tight_layout(); fig.savefig("Ek_d.png", dpi=150)

    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for N in E:
        axs[0].plot(dgrid[N], dE[N][:, 0], label=f"N={N}")
        axs[1].plot(dgrid[N], dE[N].sum(axis=1), label=f"N={N}")   # sum_k E_k - 125
    axs[0].set_ylabel(r"$\Delta E_0$ [meV]"); axs[1].set_ylabel(r"$\Delta E_{sum}$ [meV]")
    for ax in axs:
        ax.set_xlabel("d [nm]"); ax.set_yscale("symlog", linthresh=1e-6)
        ax.grid(alpha=.3); ax.legend()
    fig.tight_layout(); fig.savefig("dE0_dEsum.png", dpi=150)
else:
    print("no E_*.dat files found - skipping energy plots")

# ---------------- kappa(beta), d = 6 nm, all K_beta_<N>.dat ----------------
Kf = {}
for f in glob.glob("K_beta_*.dat"):
    Kf[int(re.search(r"K_beta_(\d+)\.dat", f).group(1))] = f
Kf = dict(sorted(Kf.items()))

if Kf:
    fig, ax = plt.subplots(figsize=(6, 4))
    for N, f in Kf.items():
        beta, kappa = np.loadtxt(f, unpack=True)
        ax.plot(beta, np.abs(kappa), label=f"N={N}")
    ax.set_yscale("log"); ax.set_xlim(0, beta.max())
    ax.set_xlabel(r"$\beta$"); ax.set_ylabel(r"$\kappa(S)$")
    ax.set_title(r"$d=6$ nm,  $\alpha=\beta/d^2$"); ax.grid(alpha=.3); ax.legend()
    fig.tight_layout(); fig.savefig("kappa_beta.png", dpi=150)
else:
    print("no K_beta_*.dat files found - skipping kappa(beta)")

# ---------------- wave functions ----------------
if os.path.exists("psi_11.dat"):
    P = np.loadtxt("psi_11.dat")
    x, psi = P[:, 0], P[:, 1:]
    fig, axs = plt.subplots(NK, 1, figsize=(7, 11), sharex=True)
    for k, ax in enumerate(axs):
        ax.plot(x, psi[:, k])
        ax.axhline(0, color="gray", lw=0.6)
        ax.set_ylabel(rf"$\psi_{k}$ [nm$^{{-1/2}}$]")
        ax.set_title(rf"$k={k}$,  $E_k^{{exact}}={Eref[k]:.0f}$ meV", fontsize=9, loc="right")
        ax.set_xlim(-70, 70); ax.grid(alpha=.3)
        big = np.abs(psi[:, k]) > 1e-3 * np.abs(psi[:, k]).max()
        sg = np.sign(psi[big, k]); nodes = int(np.sum(sg[1:] != sg[:-1]))
        par = "even" if np.allclose(psi[:, k], psi[::-1, k], atol=1e-6) else (
              "odd" if np.allclose(psi[:, k], -psi[::-1, k], atol=1e-6) else "none")
        print(f"psi_{k}: nodes={nodes}, parity={par}")
    axs[-1].set_xlabel("x [nm]")
    fig.tight_layout(); fig.savefig("psi.png", dpi=150)
else:
    print("psi_11.dat not found - skipping wave functions")

plt.show()