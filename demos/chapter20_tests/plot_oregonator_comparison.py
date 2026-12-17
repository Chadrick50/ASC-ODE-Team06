
import csv
import numpy as np
import matplotlib.pyplot as plt

explicit_file = "demos/chapter20_tests/oregonator_adaptive.csv"
implicit_file = "demos/chapter20_tests/oregonator_implicit.csv"

def read_csv(filename, every=1):
    data = []

    with open(filename, "r") as file:
        reader = csv.reader(file)
        next(reader)  # Skip header

        for i, row in enumerate(reader):
            if i % every == 0:
                data.append([float(value) for value in row])

    return np.array(data)

# Downsample the very large explicit CSV.
# Read every 1000th row to keep memory usage manageable.
explicit = read_csv(explicit_file, every=1000)

# The implicit CSV is much smaller, so read every row.
implicit = read_csv(implicit_file)

labels = ["c1", "c2", "c3", "c4", "c5"]

fig, axes = plt.subplots(5, 1, figsize=(11, 14), sharex=True)

for i, ax in enumerate(axes):
    ax.plot(
        explicit[:, 0], explicit[:, i+1],
        label="Explicit BS 3(2)",
        linewidth=1
    )

    ax.plot(
        implicit[:, 0], implicit[:, i+1],
        label="Implicit Euler + Radau IIA",
        linewidth=1
    )

    ax.set_yscale("log")
    ax.set_ylabel(labels[i])
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

axes[-1].set_xlabel("Time")
fig.suptitle("Oregonator: Explicit vs. Implicit Adaptive Solver")
plt.tight_layout()

plt.savefig(
    "docs/pictures/oregonator_comparison.png",
    dpi=200
)

plt.show()
