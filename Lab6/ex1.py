
import random


def generate_dna(length):
    nucleotides = "ATGC"
    dna = ""

    for i in range(length):
        dna += random.choice(nucleotides)

    return dna


def reverse_complement(sequence):
    complement = {
        'A': 'T',
        'T': 'A',
        'G': 'C',
        'C': 'G'
    }

    result = ""

    for base in reversed(sequence):
        result += complement[base]

    return result


def generate_transposon(length=30, tir_length=6):
    if length < 2 * tir_length:
        raise ValueError("Transposon is too short")

    left_tir = generate_dna(tir_length)
    middle = generate_dna(length - 2 * tir_length)
    right_tir = reverse_complement(left_tir)

    return left_tir + middle + right_tir


def insert_transposons(genome, transposons):
    positions = random.sample(
        range(len(genome) + 1),
        len(transposons)
    )

    insertions = list(zip(positions, transposons))
    insertions.sort(reverse=True)

    for position, transposon in insertions:
        genome = (
            genome[:position]
            + transposon
            + genome[position:]
        )

    inserted = []
    offset = 0

    for position, transposon in sorted(insertions):
        start = position + offset
        end = start + len(transposon) - 1

        inserted.append({
            "start": start,
            "end": end,
            "sequence": transposon
        })

        offset += len(transposon)

    return genome, inserted


def detect_transposons(genome, min_length=25, max_length=70, tir_length=6):
    detected = []

    for start in range(len(genome)):
        for length in range(min_length, max_length + 1):
            end = start + length

            if end > len(genome):
                break

            left_tir = genome[start:start + tir_length]
            right_tir = genome[end - tir_length:end]

            if reverse_complement(left_tir) == right_tir:
                detected.append({
                    "start": start,
                    "end": end - 1,
                    "length": length,
                    "sequence": genome[start:end],
                    "left_tir": left_tir,
                    "right_tir": right_tir
                })

    return detected


def create_nested_transposons(outer, inner, tir_length=6):
    position = random.randint(
        tir_length,
        len(outer) - tir_length
    )

    nested = (
        outer[:position]
        + inner
        + outer[position:]
    )

    return nested, position


def create_overlapping_transposons(first, second, overlap=10):
    if overlap <= 0 or overlap >= min(len(first), len(second)):
        raise ValueError("Invalid overlap length")

    position = len(first) - overlap
    overlapping = first[:position] + second

    return overlapping, position


t1 = generate_transposon(30)
t2 = generate_transposon(35)
t3 = generate_transposon(30)
t4 = generate_transposon(30)

nested, inner_position = create_nested_transposons(t2, t3)
overlapping, overlap_position = create_overlapping_transposons(t1, t4)

final_length = 350
host_length = final_length - len(nested) - len(overlapping)
host = generate_dna(host_length)

genome, groups = insert_transposons(
    host,
    [nested, overlapping]
)

nested_start = groups[0]["start"] if groups[0]["sequence"] == nested else groups[1]["start"]
overlap_start = groups[0]["start"] if groups[0]["sequence"] == overlapping else groups[1]["start"]

expected = {
    "Nested outer": (
        nested_start,
        nested_start + len(nested) - 1
    ),
    "Nested inner": (
        nested_start + inner_position,
        nested_start + inner_position + len(t3) - 1
    ),
    "Overlapping first": (
        overlap_start,
        overlap_start + len(t1) - 1
    ),
    "Overlapping second": (
        overlap_start + overlap_position,
        overlap_start + overlap_position + len(t4) - 1
    )
}

detected = detect_transposons(genome)

found = {
    (t["start"], t["end"])
    for t in detected
}

print("Genome length:", len(genome))
print("Genome:", genome)
print("\nDetected candidates:", len(found))

print("\nExpected vs detected:")
for name, position in expected.items():
    status = "FOUND" if position in found else "MISSED"
    print(f"{name}: {position} -> {status}")

correct = sum(
    position in found
    for position in expected.values()
)

false_positives = len(found - set(expected.values()))

print("\nResults:")
print("Correctly detected:", correct, "/ 4")
print("False positives:", false_positives)
print("Missed:", 4 - correct)
print("Recall:", round(correct / 4 * 100, 2), "%")

assert len(genome) == final_length
