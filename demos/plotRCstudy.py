# Plots for the RC circuit study for ex 17.4.1
# Run from the build directory after ./rc_circuit_study
import numpy as np
from pathlib import Path
# figures are saved directly into docs/pictures (relative to this script)
PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"
import matplotlib.pyplot as plt

omega = 100 * np.pi
sets = {"set1": (1.0, 1.0), "set2": (100.0, 1e-6)}
stepCounts = [50, 100, 200, 1000]
methods = {"explicitEuler": "explicit Euler",
           "implicitEuler": "implicit Euler",
           "crankNicolson": "Crank-Nicolson"}

def exact(t, R, C):
    lam = omega * R * C
    return (np.cos(omega * t) + lam * np.sin(omega * t)
            - np.exp(-t / (R * C))) / (1 + lam**2)

for setname, (R, C) in sets.items():
    amp = 1 / np.sqrt(1 + (omega * R * C)**2)   # amplitude of the exact solution
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    for ax, N in zip(axes.flat, stepCounts):
        tfine = np.linspace(0, 0.04, 2000)
        ax.plot(tfine, exact(tfine, R, C), "k-", linewidth=2, alpha=0.3, label="exact")
        for key, label in methods.items():
            data = np.loadtxt(f"rc_{setname}_{key}_N{N}.txt")
            if np.max(np.abs(data[:, 1])) > 10 * amp:
                label += " (unstable)"
            ax.plot(data[:, 0], data[:, 1], ".-", markersize=3, label=label)
        ax.set_ylim(-2 * amp, 2 * amp)
        ax.set_title(rf"$N = {N}$, $\tau = {0.04 / N:.1e}$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="lower left")
    for ax in axes[1]:
        ax.set_xlabel("time $t$")
    for ax in axes[:, 0]:
        ax.set_ylabel("$U_C(t)$")
    fig.suptitle(rf"RC circuit: $R = {R:g}$, $C = {C:g}$, $RC = {R * C:g}$")
    fig.tight_layout()
    fig.savefig(PICTURES / f"rc_study_{setname}.png", dpi=150)
    print(f"saved rc_study_{setname}.png")