
s1 = "ACCGTGAAGCCAATAC"
s2 = "AGCGTGCAGCCAATAC"

# s1 = "ACGTACGT"
# s2 = "ACGACGT"

match = 1
mismatch = -1
gap = -2

rows = len(s1) + 1
cols = len(s2) + 1

matrix = [[0 for j in range(cols)] for i in range(rows)]

for i in range(rows):
    matrix[i][0] = i * gap
for j in range(cols):
    matrix[0][j] = j * gap

for i in range(1, rows):
    for j in range(1, cols):
        if s1[i - 1] == s2[j - 1]:
            score = match
        else:
            score = mismatch

        diagonal = matrix[i - 1][j - 1] + score
        up = matrix[i - 1][j] + gap
        left = matrix[i][j - 1] + gap

        matrix[i][j] = max(diagonal, up, left)

for row in matrix:
    print(row)

# reconstruct the sequences
i = len(s1)
j = len(s2)

aligned_s1 = ""
aligned_s2 = ""

while i > 0 or j > 0:
    if i > 0 and j > 0:
        if s1[i - 1] == s2[j - 1]:
            score = match
        else:
            score = mismatch

        if matrix[i][j] == matrix[i - 1][j - 1] + score:
            aligned_s1 = s1[i - 1] + aligned_s1
            aligned_s2 = s2[j - 1] + aligned_s2

            i -= 1
            j -= 1
            continue

    if i > 0 and matrix[i][j] == matrix[i - 1][j] + gap:
        aligned_s1 = s1[i - 1] + aligned_s1
        aligned_s2 = "-" + aligned_s2

        i -= 1
    else:
        aligned_s1 = "-" + aligned_s1
        aligned_s2 = s2[j - 1] + aligned_s2

        j -= 1

print("\nOptimal DNA Alignment:")
print("S1:", aligned_s1)
print("S2:", aligned_s2)

print("Alignment score:", matrix[-1][-1])
