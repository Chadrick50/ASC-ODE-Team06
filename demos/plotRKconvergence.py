# plot errors from gauss-legendre and radau
# run: from the build directory after ./rk_convergence_study

import numpy as np
from pathlib import Path
# figures are saved directly into docs/pictures (relative to this script)
PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"
import matplotlib.pyplot as plt

data = np.loadtxt("rk_convergence.txt")
tau = data[:, 1]
groups = {
    "Gauss-Legendre": [("GL s=1", 2, 2), ("GL s=2", 3, 4), ("GL s=3", 4, 6)],
    "Radau IIA":      [("Radau s=1", 5, 1), ("Radau s=2", 6, 3), ("Radau s=3", 7, 5)],
}

fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for ax, (title, methods) in zip(axes, groups.items()):
    for name, col, expected in methods:
        err = data[:, col]
        # fit on the 4 finest step sizes that are not yet dominated by rounding errors
        idx = np.where(err > 1e-11)[0][-4:]
        p = np.polyfit(np.log(tau[idx]), np.log(err[idx]), 1)[0]
        print(f"{name:10s}: expected {expected}, measured {p:.2f}")
        line, = ax.loglog(tau, err, "o-", label=f"{name} (p = {p:.2f}, expected {expected})")
        # reference slope tau^expected through the first point
        ax.loglog(tau, err[0] * (tau / tau[0])**expected, "--",
                  color=line.get_color(), linewidth=0.7)
    ax.set_title(title)
    ax.set_xlabel(r"time step tau")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
axes[0].set_ylabel(r"error |y_N - y(T)|")
fig.suptitle("Convergence of implicit Runge-Kutta methods (mass-spring, T = 2*pi)")
fig.tight_layout()
fig.savefig(PICTURES / "rk_convergence.png", dpi=150)
print("saved rk_convergence.png")