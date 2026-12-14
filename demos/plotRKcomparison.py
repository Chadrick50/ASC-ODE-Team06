# plots for comparison of RK methods
# Run from the build directory after ./rk_comparison
import numpy as np
from pathlib import Path
# figures are saved directly into docs/pictures (relative to this script)
PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"
import matplotlib.pyplot as plt

methods = {"RK4": "RK4 (explicit, order 4)",
           "GL2": "Gauss-Legendre 2 (order 4)",
           "Radau3": "Radau IIA 3 (order 5)"}

# part1: energy of mass-spring-system
plt.figure(figsize=(8, 4.5))
for key, label in methods.items():
    d = np.loadtxt(f"cmp_ms_{key}.txt")
    energy = 0.5 * (d[:, 1]**2 + d[:, 2]**2)
    plt.plot(d[:, 0], energy / energy[0], label=label)
    print(f"mass-spring {key:7s}: E(T)/E(0) = {energy[-1] / energy[0]:.6f}")
plt.xlabel("time $t$")
plt.ylabel(r"energy E(t)/E(0)")
plt.title(r"Mass-spring system, 50 periods, tau = 0.5")
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig(PICTURES / "rk_comparison_energy.png", dpi=150)
print("saved rk_comparison_energy.png")

# part2: higher order solvers for stiff RC-ciruit
from matplotlib.ticker import MaxNLocator

omega, RC = 100 * np.pi, 1e-4
lam = omega * RC
exact = lambda t: (np.cos(omega*t) + lam*np.sin(omega*t) - np.exp(-t/RC)) / (1 + lam**2)
tzoom = 0.002                      # 2 ms = 20 time constants RC
tfine = np.linspace(0, tzoom, 2000)
ms = 1e3                           # plot time in milliseconds

fig, axes = plt.subplots(2, 3, figsize=(15, 8))
for col, N in enumerate([50, 100, 200]):
    tau = 0.04 / N
    axSol, axErr = axes[0, col], axes[1, col]

    # top: solution, zoomed to the transient
    axSol.plot(tfine * ms, exact(tfine), "k--", linewidth=1, label="exact")
    for key, label in methods.items():
        d = np.loadtxt(f"cmp_rc_N{N}_{key}.txt")
        unstable = np.max(np.abs(d[:, 1])) > 10
        axSol.plot(d[:, 0] * ms, d[:, 1], "o-", markersize=4,
                   label=label + (" (unstable)" if unstable else ""))
        # bottom: error over the whole time interval, log scale
        err = np.abs(d[:, 1] - exact(d[:, 0]))
        axErr.semilogy(d[:, 0] * ms, np.maximum(err, 1e-16), ".-", markersize=3, label=label)
    axSol.set_xlim(0, tzoom * ms)
    axSol.set_ylim(-0.5, 1.6)
    axSol.set_title(rf"$N = {N}$, $\tau = {tau * ms:.1f}$ ms, $\tau\lambda = {-tau/RC:.0f}$")
    axSol.set_xlabel("time $t$ in ms")
    axSol.grid(alpha=0.3)
    axSol.legend(fontsize=7, loc="lower right")

    axErr.set_xlabel("time $t$ in ms")
    axErr.set_ylim(1e-12, 1e5)
    axErr.grid(True, which="both", alpha=0.3)
    axErr.legend(fontsize=7, loc="upper right")

    for ax in (axSol, axErr):
        ax.xaxis.set_major_locator(MaxNLocator(5))   # at most 5 tick labels
axes[0, 0].set_ylabel("$U_C(t)$")
axes[1, 0].set_ylabel(r"error $|U_C^{num}(t) - U_C(t)|$")
fig.suptitle(r"Stiff RC circuit: $R = 100$, $C = 10^{-6}$, $\lambda = -1/(RC) = -10^4$")
fig.tight_layout()
fig.savefig(PICTURES / "rk_comparison_rc.png", dpi=150)
print("saved rk_comparison_rc.png")