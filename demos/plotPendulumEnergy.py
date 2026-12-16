# for chapter 21: energy of the pendulum over time
# run from the build directory after ./pendulum_energy
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"

methods = {"explicitEuler": "explicit Euler", "implicitEuler": "implicit Euler",
           "crankNicolson": "Crank-Nicolson", "stoermerVerlet": "Stoermer-Verlet"}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.5))
for key, label in methods.items():
    d = np.loadtxt(f"pendulum_energy_{key}.txt")
    if key == "crankNicolson":
        ax1.semilogy(d[:, 0], d[:, 1], linewidth=6, alpha=0.4, label=label)   # wide band below
    else:
        ax1.semilogy(d[:, 0], d[:, 1], linewidth=1.2, label=label)
    if key in ("crankNicolson", "stoermerVerlet"):
        # maximal energy error per period (about 10 output points per period)
        n = 50
        m = len(d) // n * n
        tmax = d[:m, 0].reshape(-1, n).mean(axis=1)
        errmax = np.abs(d[:m, 1] - 1).reshape(-1, n).max(axis=1)
        ax2.semilogy(tmax, errmax, label=label)

ax1.set_xlabel("time $t$"); ax1.set_ylabel("$E(t)/E(0)$")
ax1.set_title("Energy of the pendulum, about 1000 periods")
ax1.grid(True, which="both", alpha=0.3); ax1.legend()
ax2.set_xlabel("time $t$"); ax2.set_ylabel(r"$\max |E/E(0) - 1|$ over 5 periods")
ax2.set_title("Energy error of Crank-Nicolson and Stoermer-Verlet")
ax2.grid(True, which="both", alpha=0.3); ax2.legend()
fig.tight_layout()
fig.savefig(PICTURES / "pendulum_energy.png", dpi=150)
print(f"saved {PICTURES / 'pendulum_energy.png'}")