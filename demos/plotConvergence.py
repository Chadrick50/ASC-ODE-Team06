# plotting of the error vs. time step, for exercise 17.4.1
# run from the build directory after ./convergence_study
import numpy as np
from pathlib import Path
# figures are saved directly into docs/pictures (relative to this script)
PICTURES = Path(__file__).resolve().parent.parent / "docs" / "pictures"
import matplotlib.pyplot as plt

data = np.loadtxt("convergence.txt")
tau = data[:, 1]
methods = ["explicit Euler", "improved Euler", "implicit Euler", "Crank-Nicolson"]
markers = ["o", "s", "^", "d"]

plt.figure(figsize=(7, 5))
for i, (name, m) in enumerate(zip(methods, markers)):
    err = data[:, 2 + i]
    # fitted slope on the 5 finest step sizes = measured order
    p = np.polyfit(np.log(tau[-5:]), np.log(err[-5:]), 1)[0]
    print(f"{name:15s}: order = {p:.3f}")
    plt.loglog(tau, err, marker=m, label=f"{name} (p = {p:.2f})")

# reference slopes tau^1 and tau^2
plt.loglog(tau, tau, "k--", linewidth=0.8, label=r"O(tau)")
plt.loglog(tau, tau**2, "k:", linewidth=0.8, label=r"O(tau^2)")

plt.xlabel(r"time step tau")
plt.ylabel(r"error |y_N - y(T)|")
plt.title("Convergence for the mass-spring system")
plt.grid(True, which="both", alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig(PICTURES / "convergence_massspring.png", dpi=150)
print("saved convergence_massspring.png")