import re
import random
from itertools import product

FASTA_FILE = "genome_wrong2.fna"

with open(FASTA_FILE, "r", encoding="utf-8") as f:
    content = f.read()

content = re.sub(r"^>.*$", "", content, flags=re.MULTILINE)

genome = re.sub(r"\s+", "", content).upper()

length = random.randint(1000, 3000)
start = random.randint(0, len(genome) - length)

sequence = genome[start:start + length]

print(f"Length: {len(sequence)} bp")

alphabet = "ATCG"
patterns = []

for size in range(3, 7):
    for combination in product(alphabet, repeat=size):
        patterns.append("".join(combination))

repetitions = []

for pattern in patterns:
    for count in range(6, 11):
        repeated = pattern * count

        # if not 6*count <= len(repeated) <= 10*count:
        #     continue

        for i in range(len(sequence) - len(repeated) + 1):
            if sequence[i:i + len(repeated)] == repeated:
                repetitions.append((pattern, repeated, i))

print(f"Repetitions: {len(repetitions)}")

for pattern, repeated, position in repetitions:
    print(
        f"Pattern: {pattern}, "
        f"Repetition: {repeated}, "
        f"Position: {position}"
    )