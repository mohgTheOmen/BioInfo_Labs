
import math
import matplotlib.pyplot as plt

filename = "genome.fna"

examples = [
    "GAGGTAAAC",
    "TCCGTAAGT",
    "CAGGTTGGA",
    "ACAGTCAGT",
    "TAGGTCATT",
    "TAGGTACTG",
    "ATGGTAACT",
    "CAGGTATAC",
    "TGTGTGAGT",
    "AAGGTAAGT"
]

bases = "ATCG"
sw = 9
step = 1
null_model = 0.25
pseudocount = 0.01


def read_fasta(filename):
    genome = ""

    with open(filename, "r") as file:
        for line in file:
            if not line.startswith(">"):
                genome += line.strip().upper()

    return genome


def print_matrix(matrix):
    print("   ", end="")

    for i in range(sw):
        print(f"{i + 1:8}", end="")

    print()

    for i in range(4):
        print(bases[i], end="  ")

        for j in range(sw):
            print(f"{matrix[i][j]:8.2f}", end="")

        print()


genome = read_fasta(filename)

print("Genome length:", len(genome))
print("Number of examples:", len(examples))
print("Sliding window size:", sw)


pfm = [[0 for j in range(sw)] for i in range(4)]

for sequence in examples:
    for j in range(sw):
        i = bases.index(sequence[j])
        pfm[i][j] += 1

print("\nPosition Frequency Matrix:")
print_matrix(pfm)


pwm = [[0 for j in range(sw)] for i in range(4)]

for i in range(4):
    for j in range(sw):
        pwm[i][j] = pfm[i][j] / len(examples)

print("\nPosition Weight Matrix:")
print_matrix(pwm)


llm = [[0 for j in range(sw)] for i in range(4)]

for i in range(4):
    for j in range(sw):
        probability = (pfm[i][j] + pseudocount) / (
            len(examples) + 4 * pseudocount
        )

        llm[i][j] = math.log(probability / null_model)

print("\nLog-Likelihood Matrix:")
print_matrix(llm)


positions = []
scores = []

for i in range(0, len(genome) - sw + 1, step):
    window = genome[i:i + sw]
    score = 0

    for j in range(sw):
        if window[j] not in bases:
            score = math.nan
            break

        row = bases.index(window[j])
        score += llm[row][j]

    positions.append(i + 1)
    scores.append(score)

print("\nTotal sliding windows:", len(scores))


valid_indices = []

for i in range(len(scores)):
    if math.isfinite(scores[i]):
        valid_indices.append(i)

top_indices = sorted(
    valid_indices,
    key=lambda i: scores[i],
    reverse=True
)[:10]

print("\nTop 10 potential functional structures:")

for i in top_indices:
    position = positions[i]
    sequence = genome[position - 1:position - 1 + sw]

    print(
        f"Position: {position} | "
        f"Sequence: {sequence} | "
        f"Score: {scores[i]:.4f}"
    )


plt.figure(figsize=(16, 6))

plt.plot(positions, scores, linewidth=0.6)
plt.axhline(0, color="red", linestyle="--")

plt.title("Functional Structure Detection")
plt.xlabel("Genome position")
plt.ylabel("Log-likelihood score")

plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()
