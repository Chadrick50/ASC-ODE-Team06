# for chapter 21:: track constraint c(x) and Lagrange parameter lambda over time
# Run from build/mechsystem after ./pendulum_dae
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"
runs = {"rho1": r"$\rho_\infty = 1$", "rho08": r"$\rho_\infty = 0.8$"}

zoom_start, zoom_end = 4.0, 4.3     # where the oscillation of lambda for rho = 1 starts to grow

fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
for key, label in runs.items():
    d = np.loadtxt(f"pendulum_dae_{key}.txt")
    t, c, lam = d[:, 0], d[:, 1], d[:, 2]
    axes[0].semilogy(t, np.maximum(np.abs(c), 1e-17), label=label, linewidth=0.8)
    axes[1].plot(t, lam, label=label, linewidth=0.8)
    zoom = (t > zoom_start) & (t <= zoom_end)            # a few steps, to see step-to-step oscillations
    axes[2].plot(t[zoom], lam[zoom], ".-", label=label)

axes[0].set_title(r"constraint $|c(x)|$"); axes[0].set_ylabel(r"$|c(x)|$")
axes[1].set_title(r"Lagrange parameter $\lambda$"); axes[1].set_ylabel(r"$\lambda$")
axes[2].set_title(rf"$\lambda$, zoom $t \in [{zoom_start:.2f}, {zoom_end:.2f}]$"); axes[2].set_ylabel(r"$\lambda$")
for ax in axes:
    ax.set_xlabel("time $t$"); ax.grid(True, which="both", alpha=0.3); ax.legend()
fig.suptitle(r"Pendulum as DAE, generalized-$\alpha$, $\tau = 0.01$")
fig.tight_layout()
fig.savefig(PICTURES / "pendulum_dae.png", dpi=150)
print(f"saved {PICTURES / 'pendulum_dae.png'}")