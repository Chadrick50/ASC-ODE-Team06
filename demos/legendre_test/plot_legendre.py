
import csv
import os
import matplotlib.pyplot as plt

# Paths relative to the project root
csv_path = "demos/legendre_test/legendre.csv"
output_dir = "docs/pictures"

# Create output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Read CSV file
data = {}

with open(csv_path, "r") as file:
    reader = csv.DictReader(file)

    for column in reader.fieldnames:
        data[column] = []

    for row in reader:
        for column in reader.fieldnames:
            data[column].append(float(row[column]))

x = data["x"]

# Plot Legendre polynomials
plt.figure(figsize=(9, 6))

for n in range(6):
    plt.plot(x, data[f"P{n}"], label=f"P{n}(x)")

plt.xlabel("x")
plt.ylabel("P_n(x)")
plt.title("Legendre Polynomials (n = 0,...,5)")
plt.legend()
plt.grid()

plt.savefig(
    os.path.join(output_dir, "legendre_polynomials.png"),
    dpi=300
)

plt.show()


# Plot derivatives
plt.figure(figsize=(9, 6))

for n in range(6):
    plt.plot(x, data[f"dP{n}"], label=f"P{n}'(x)")

plt.xlabel("x")
plt.ylabel("P_n'(x)")
plt.title("Derivatives of Legendre Polynomials")
plt.legend()
plt.grid()

plt.savefig(
    os.path.join(output_dir, "legendre_derivatives.png"),
    dpi=300
)

plt.show()
