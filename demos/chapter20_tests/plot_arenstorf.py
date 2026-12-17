
import csv
from pathlib import Path
import matplotlib.pyplot as plt

project_dir = Path(__file__).resolve().parents[2]

# The C++ program writes this file when run from the project root.
data_file = project_dir / "demos/chapter20_tests/arenstorf_adaptive.csv"

output_dir = project_dir / "docs" / "pictures"
output_dir.mkdir(parents=True, exist_ok=True)

t, dt, x, y = [], [], [], []

with open(data_file, "r", newline="") as file:
    reader = csv.DictReader(file)

    for row in reader:
        t.append(float(row["t"]))
        dt.append(float(row["dt"]))
        x.append(float(row["x"]))
        y.append(float(row["y"]))

# Arenstorf orbit
plt.figure()
plt.plot(x, y)
plt.xlabel("x")
plt.ylabel("y")
plt.title("Arenstorf orbit")
plt.axis("equal")
plt.grid(True)
plt.savefig(output_dir / "arenstorf_orbit.png",
            dpi=300, bbox_inches="tight")
plt.close()

# Adaptive time step
plt.figure()
plt.plot(t, dt)
plt.xlabel("Time")
plt.ylabel("Time step size")
plt.title("Adaptive time step size")
plt.grid(True)
plt.savefig(output_dir / "arenstorf_timestep.png",
            dpi=300, bbox_inches="tight")
plt.close()

print("Figures saved to:", output_dir)
