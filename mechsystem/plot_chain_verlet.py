# chapter 21: stability of Stoermer-Verlet for a chain
# Run from build/mechsystem after ./chain_verlet
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"

d = np.loadtxt("chain_verlet_scan.txt")
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.semilogy(d[:, 0], d[:, 1], "o-", markersize=3)
ax.axvline(1.0, color="k", linestyle="--", linewidth=0.8, label=r"$\tau = 2/\omega_{\max}$")
ax.axhline(1e-3, color="gray", linestyle=":", linewidth=0.8, label="initial perturbation")
ax.set_xlabel(r"$\tau \,/\, (2/\omega_{\max})$")
ax.set_ylabel("max. deviation from equilibrium (5000 steps)")
ax.set_title("Stoermer-Verlet for a chain of 10 masses: stability limit")
ax.grid(True, which="both", alpha=0.3); ax.legend()
fig.tight_layout()
fig.savefig(PICTURES / "chain_verlet.png", dpi=150)
print(f"saved {PICTURES / 'chain_verlet.png'}")