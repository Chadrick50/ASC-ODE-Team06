
import csv
from pathlib import Path
import matplotlib.pyplot as plt

project_dir = Path(__file__).resolve().parents[2]

csv_file = project_dir / "demos" / "chapter20_tests" / "oregonator_adaptive.csv"
output_dir = project_dir / "docs" / "pictures"
output_dir.mkdir(parents=True, exist_ok=True)

# Read only every 1000th data point
data = {
    "t": [],
    "c1": [],
    "c2": [],
    "c3": [],
    "c4": [],
    "c5": []
}

skip = 1000

with open(csv_file, "r") as file:
    reader = csv.DictReader(file)

    for i, row in enumerate(reader):
        if i % skip == 0:
            for key in data:
                data[key].append(float(row[key]))

    # Ensure the final point is included
    if i % skip != 0:
        for key in data:
            data[key].append(float(row[key]))

t = data["t"]

plt.figure(figsize=(10, 6))

for i in range(1, 6):
    plt.semilogy(t, data[f"c{i}"], label=f"$c_{i}$")

plt.xlabel("Time")
plt.ylabel("Concentration")
plt.title("Oregonator: Adaptive Bogacki-Shampine Method")
plt.grid(True, which="both")
plt.legend(loc="upper right")
plt.tight_layout()

plt.savefig(
    output_dir / "oregonator_concentrations.png",
    dpi=200
)

plt.show()
