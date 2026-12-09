
import matplotlib.pyplot as plt

SEQUENCE = "AABCAAAEAABBCAEAECDADDBCACCADECABBBCE"
STATES = "ABCDE"
STEPS = 20

def build_transition_matrix(sequence):
    counts = [[0 for _ in STATES] for _ in STATES]
    for current, following in zip(sequence, sequence[1:]):
        counts[STATES.index(current)][STATES.index(following)] += 1

    matrix = []
    for row in counts:
        total = sum(row)
        matrix.append([count / total for count in row] if total else [0.0] * len(STATES))
    return matrix

def probability_trends(matrix, start, steps):
    probabilities = [float(state == start) for state in STATES]
    history = [probabilities[:]]

    for _ in range(steps):
        probabilities = [
            sum(probabilities[i] * matrix[i][j] for i in range(len(STATES)))
            for j in range(len(STATES))
        ]
        history.append(probabilities)

    return history

def main():
    while True:
        start = input("Choose an initial state (A/B/C/D/E): ").strip().upper()
        if start in STATES:
            break
        print("Please enter A, B, C, D, or E.")

    matrix = build_transition_matrix(SEQUENCE)
    print("Transition matrix:")
    print("       " + "  ".join(f"{state:>5}" for state in STATES))
    for state, row in zip(STATES, matrix):
        print(f"{state:>5}  " + "  ".join(f"{value:5.3f}" for value in row))

    history = probability_trends(matrix, start, STEPS)
    print(f"\nState probabilities starting from {start}:")
    print(" Step  " + "  ".join(f"{state:>5}" for state in STATES))
    for step, row in enumerate(history):
        print(f"{step:>5}  " + "  ".join(f"{value:5.3f}" for value in row))

    for index, state in enumerate(STATES):
        plt.plot(range(STEPS + 1), [row[index] for row in history], marker="o", label=state)

    plt.xlabel("Transition step")
    plt.ylabel("State probability")
    plt.title(f"Probability trends starting from {start}")
    plt.ylim(0, 1)
    plt.legend(title="State")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
