import matplotlib.pylab as plt
import math

enzymes = {
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "TaqI": ("TCGA", 1),
    "HaeIII": ("GGCC", 2)
}

def read_fasta(filename):
    dna = ""

    with open(filename, "r") as file:
        for line in file:
            if not line.startswith(">"):
                dna += line.strip().upper()

    return dna

def find_cleavage_positions(dna, sequence, cut):
    positions = []

    for i in range(len(dna) - len(sequence) + 1):
        fragment = dna[i:i + len(sequence)]

        if fragment == sequence:
            positions.append(i + cut)

    return positions

def calculate_fragments(dna, positions):
    boundaries = [0] + sorted(positions) + [len(dna)]
    fragments = []

    for i in range(len(boundaries) - 1):
        length = boundaries[i + 1] - boundaries[i]
        fragments.append(length)

    return fragments

def simulate_gel(enzyme_fragments):
    plt.figure(figsize=(10, 7))

    for lane, (enzyme, fragments) in enumerate(enzyme_fragments.items(), start=1):
        for length in fragments:
            if length <= 0:
                continue

            distance = math.log10(length)

            plt.plot(
                [lane - 0.3, lane + 0.3],
                [distance, distance],
                color="blue",
                linewidth=3
            )

    plt.xticks(
        range(1, len(enzyme_fragments) + 1),
        enzyme_fragments.keys()
    )

    plt.xlabel("Restriction enzymes")
    plt.ylabel("DNA fragment length (bp, log scale)")
    plt.title("Simulated DNA Gel Electrophoresis")

    plt.yscale("log")
    plt.gca().invert_yaxis()

    plt.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.show()


dna = read_fasta("sequence.fasta")

enzyme_fragments = {}

for name, (sequence, cut) in enzymes.items():
    positions = find_cleavage_positions(dna, sequence, cut)
    fragments = calculate_fragments(dna, positions)

    enzyme_fragments[name] = fragments

    print(f"\n{name}")
    print("Recognition sequence:", sequence)
    print("Cleavage site:", sequence[:cut] + "|" + sequence[cut:])
    print("Number of cleavages:", len(positions))
    print("Cleavage positions:", positions)
    print("Fragment lengths:", fragments)
    print("Number of fragments:", len(fragments))

simulate_gel(enzyme_fragments)