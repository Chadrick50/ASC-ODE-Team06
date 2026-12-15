# for cahpter 21: pendulum with a stiff spring vs. a distance constraint
# run from build/mechsystem after ./pendulum_constraint
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# figures are saved directly into docs/pictures (relative to this script)
PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"

d = np.loadtxt("pendulum_constraint.txt")
t, lenSpring, lenConstraint, forceConstraint = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
k, m, g = 1000.0, 1.0, 9.81

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.5))

ax1.semilogy(t, np.maximum(np.abs(lenSpring - 1), 1e-16), label="spring, $k = 1000$")
ax1.semilogy(t, np.maximum(np.abs(lenConstraint - 1), 1e-16), label="distance constraint")
ax1.set_xlabel("time $t$")
ax1.set_ylabel(r"$|\,\ell(t) - 1\,|$")
ax1.set_title("Deviation of the pendulum length")
ax1.grid(True, which="both", alpha=0.3)
ax1.legend()

ax2.plot(t, k * (lenSpring - 1), label=r"spring: $k(\ell - 1)$")
ax2.plot(t, forceConstraint, "--", label=r"constraint: $-2\lambda\ell$")
ax2.axhline(3 * m * g, color="k", linewidth=0.8, linestyle=":", label=r"$3mg$ (lowest point)")
ax2.set_xlabel("time $t$")
ax2.set_ylabel("rod force")
ax2.set_title("Force in the rod / spring")
ax2.grid(alpha=0.3)
ax2.legend()

fig.suptitle("Pendulum released horizontally, $m = 1$, $\\ell = 1$, generalized-$\\alpha$ with $\\rho_\\infty = 0.8$")
fig.tight_layout()
fig.savefig(PICTURES / "pendulum_constraint.png", dpi=150)
print(f"saved {PICTURES / 'pendulum_constraint.png'}")