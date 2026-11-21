
import matplotlib.pyplot as plt

s = "CGGACTGATCTATCT" + "AC" * 27 + "CGTAGCATCTATCGATCTATCTAGCGATCTA"

window_size = 30


def gc_content(sequence):
    gc = sequence.count("G") + sequence.count("C")
    return gc / len(sequence) * 100


def information_content(sequence):
    matches = 0

    for i in range(len(sequence) - 1):
        if sequence[i] == sequence[i + 1]:
            matches += 1

    return 100 - matches / (len(sequence) - 1) * 100


def center_of_weight(values):
    total = sum(values)

    if total == 0:
        return 0

    center = 0

    for i in range(len(values)):
        center += i * values[i]

    return center / total


windows = []
gc_values = []
information_values = []

for i in range(len(s) - window_size + 1):
    window = s[i:i + window_size]

    windows.append(window)
    gc_values.append(gc_content(window))
    information_values.append(information_content(window))


print("DNA length:", len(s))
print("Window size:", window_size)
print("Number of windows:", len(windows))

for i in range(len(windows)):
    print(f"\nWindow {i + 1}: {windows[i]}")
    print(f"GC content: {gc_values[i]:.2f}%")
    print(f"Information content: {information_values[i]:.2f}")


gc_center = center_of_weight(gc_values)
information_center = center_of_weight(information_values)

print("\nGC center of weight:", gc_center)
print("Information center of weight:", information_center)


positions = list(range(len(windows)))

plt.figure(figsize=(12, 6))

plt.plot(positions, gc_values, label="GC content (%)")
plt.plot(positions, information_values, label="Information content")

plt.xlabel("Sliding window position")
plt.ylabel("Value")
plt.title("DNA Promoter Pattern Analysis")
plt.legend()
plt.grid()
plt.show()


plt.figure(figsize=(12, 6))

plt.plot(positions, gc_values, label="GC content (%)")
plt.plot(positions, information_values, label="Information content")

plt.axvline(gc_center, color="blue",
            linestyle="--", label="GC center")

plt.axvline(information_center, color="red",
            linestyle="--", label="Information center")

plt.xlabel("Sliding window position")
plt.ylabel("Value")
plt.title("Centers of Weight")
plt.legend()
plt.grid()
plt.show()
