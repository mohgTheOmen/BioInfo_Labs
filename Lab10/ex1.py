
import math

s1 = "GTACAATGT"
s2 = "AACTTGAC"
t = "AACTGCA"

bases = "ACGT"
epsilon = 1e-18


def transition_matrix(sequence):
    matrix = [[0 for j in range(4)] for i in range(4)]

    for i in range(len(sequence) - 1):
        row = bases.index(sequence[i])
        col = bases.index(sequence[i + 1])

        matrix[row][col] += 1

    for i in range(4):
        total = sum(matrix[i])

        if total > 0:
            for j in range(4):
                matrix[i][j] /= total

    return matrix


def print_matrix(matrix):
    print("       A       C       G       T")

    for i in range(4):
        print(bases[i], end=" ")

        for j in range(4):
            print(f"{matrix[i][j]:7.2f}", end=" ")

        print()


p1 = transition_matrix(s1)
p2 = transition_matrix(s2)

print("S1 probability matrix:")
print_matrix(p1)

print("\nS2 probability matrix:")
print_matrix(p2)


llm = [[0 for j in range(4)] for i in range(4)]

for i in range(4):
    for j in range(4):
        a = p1[i][j]
        b = p2[i][j]

        if a == 0:
            a = epsilon

        if b == 0:
            b = epsilon

        llm[i][j] = math.log2(a / b)


print("\nLog-likelihood matrix:")
print_matrix(llm)


score = 0

print("\nTest sequence:", t)
print("Transitions:")

for i in range(len(t) - 1):
    row = bases.index(t[i])
    col = bases.index(t[i + 1])

    value = llm[row][col]
    score += value

    print(f"{t[i]} -> {t[i + 1]}: {value:.2f}")


print(f"\nFinal score: {score:.2f}")

if score > 0:
    print("Sequence is more likely under S1")
elif score < 0:
    print("Sequence is more likely under S2")
else:
    print("Both models have equal scores")


import matplotlib.pyplot as plt

z = "AACTGCA"
# z = "GCTACGGCCGCGCATTCGATCGCGATTCGTTTG"

window_size = 5
scores = []

for i in range(len(z) - window_size + 1):
    window = z[i:i + window_size]

    score = 0

    for j in range(len(window) - 1):
        row = bases.index(window[j])
        col = bases.index(window[j + 1])

        score += llm[row][col]

    scores.append(score)

    print(i, window, round(score, 2))


plt.plot(scores, marker="o")
plt.axhline(0, color="black", linestyle="--")
plt.xlabel("Window position")
plt.ylabel("Log-likelihood score")
plt.title("Local DNA Sequence Scoring")
plt.grid()
plt.show()