import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

S = [1, 2, 3, 4, 5]
labels = ["A", "B", "C", "D", "E"]
sets = [[0.5, 0.5, 0, 0, 0], [0.55, 0.25, 0.2, 0, 0], [0.425, 0.275, 0.3, 0, 0], [0.377, 0.212, 0.41, 0, 0], [0.316, 0.189, 0.495, 0, 0]]

fig, ax = plt.subplots()
colors = plt.get_cmap("tab10").colors[:5]
for point_index, color in enumerate(colors):
    values = [points[point_index] for points in sets]
    ax.plot(S, values, color=color)

for set_number, points in enumerate(sets, start=1):
    ax.scatter([set_number] * len(points), points, c=colors, s=70)

ax.set_xticks(S, [f"S{number}" for number in S])
ax.set_xlabel("Set")
ax.set_ylabel("Value")
point_legend = [
    Line2D([0], [0], marker="o", linestyle="", color=color, label=label)
    for label, color in zip(labels, colors)
]
ax.legend(handles=point_legend)
fig.tight_layout()
plt.show()
