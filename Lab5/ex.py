import re
import random
import math
import matplotlib.pyplot as plt

# Ex 1
FASTA_FILE = "genome.fna"

with open(FASTA_FILE, "r", encoding="utf-8") as f:
    content = f.read()

content = re.sub(r"^>.*$", "", content, flags=re.MULTILINE)

genome = re.sub(r"\s+", "", content).upper()

length = random.randint(1000, 3000)
start = random.randint(0, len(genome) - length)

sequence = genome[start:start + length]

print(f"Length: {len(sequence)} bp")

# Ex 2 and 3
samples = []

for _ in range(10):
    length = random.randint(100, len(sequence))
    start = random.randint(0, len(sequence) - length)

    samples.append(sequence[start:start + length])

for i, sample in enumerate(samples):
    print(f"Sample {i + 1}: {len(sample)}")

# Ex 4
weights = [len(sample) * 660 for sample in samples]

for i, weight in enumerate(weights):
    print(f"Weight {i + 1}: {weight}")


migration = [(math.log10(3000) - math.log10(len(sample)) / (math.log10(3000) - math.log10(100))) for sample in samples]

for i, mig in enumerate(migration):
    print(f"Migration {i + 1}: {mig}")

fig, ax = plt.subplots(figsize=(12,7))

for i, sample in enumerate(samples):
    length = len(sample)

    ax.hlines(y=length, xmin=i + 0.7, xmax=i+1.3, color="cyan", linewidth=6)
    ax.text(i+1, length + 60, f"{length} bp", ha="center", color="white", fontsize=9)

ax.set_xlim(0.5, 10.5)
ax.set_ylim(0, 3200)

ax.set_xticks(range(1, 11))
ax.set_xticklabels([f"S{i}" for i in range(1, 11)])

ax.set_yticks(range(0, 3001, 500))
ax.set_xlabel("DNA Samples")
ax.set_ylabel("DNA Fragment Size (bp)")
ax.set_title("Simulated Gel Electrophoresis")

plt.tight_layout()
plt.show()