import math
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

S = "AABCAAAEABBCAEAECDADDBCACCADECABBBCE"
STEPS = 5

states = sorted(set(S))
index = {s: i for i, s in enumerate(states)}
n = len(states)

counts = [[0] * n for _ in range(n)]
for current, nxt in zip(S, S[1:]):
    counts[index[current]][index[nxt]] += 1

matrix = []
for row in counts:
    total = sum(row)
    matrix.append([c / total if total else 0 for c in row])


def print_table(title, table, fmt):
    print(title)
    print("     " + "".join(f"{s:>7}" for s in states))
    for s, row in zip(states, table):
        print(f"  {s}  " + "".join(f"{v:>7{fmt}}" for v in row))
    print()


def step(vector, matrix):
    return [sum(vector[i] * matrix[i][j] for i in range(n)) for j in range(n)]


print("S =", S)
print("Length:", len(S), " transitions:", len(S) - 1, " states:", states)
print()
print_table("Transition counts:", counts, "d")
print_table("Transition matrix (probabilities):", matrix, ".2f")

print("Row sums:", [round(sum(row), 2) for row in matrix])
print()

vector = [1 if s == S[0] else 0 for s in states]
history = [vector]
print(f"Start vector S0 = {[round(v, 3) for v in vector]}")
for k in range(1, STEPS + 1):
    vector = step(vector, matrix)
    history.append(vector)
    print(f"S{k} = {[round(v, 3) for v in vector]}")

plt.figure(figsize=(8, 5))
for j, s in enumerate(states):
    plt.plot(range(len(history)), [h[j] for h in history], marker="o", label=s)
plt.xlabel("Step")
plt.ylabel("Probability")
plt.title("Evolution of state probabilities")
plt.ylim(0, 1)
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("markov_evolution.png", dpi=150)


PALETTE = ["#2a6f97", "#d17a00", "#2a9d8f", "#c0396b", "#6a4c93",
           "#4d7c0f", "#b45309", "#0e7490"]
COLORS = {s: PALETTE[k % len(PALETTE)] for k, s in enumerate(states)}
DARK = "#1f2a33"
R = 0.42
RAD = 0.32

pos = {}
for k, s in enumerate(states):
    angle = math.pi / 2 - 2 * math.pi * k / n
    pos[s] = (4 * math.cos(angle), 4 * math.sin(angle))

fig, ax = plt.subplots(figsize=(10, 10))


def edge_label(x, y, p, color):
    ax.text(x, y, f"{p:.2f}", color=color, ha="center", va="center", fontsize=12,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=color, lw=1))


for s, (x, y) in pos.items():
    ax.add_patch(Circle((x, y), R, facecolor=COLORS[s], edgecolor=DARK,
                        linewidth=2, zorder=3))
    ax.text(x, y, s, color="white", ha="center", va="center", fontsize=22,
            fontweight="bold", zorder=4)

for i, a in enumerate(states):
    for j, b in enumerate(states):
        p = matrix[i][j]
        if p == 0:
            continue
        x1, y1 = pos[a]
        x2, y2 = pos[b]
        if a == b:
            out = math.atan2(y1, x1)
            start = (x1 + R * math.cos(out + 0.6), y1 + R * math.sin(out + 0.6))
            end = (x1 + R * math.cos(out - 0.6), y1 + R * math.sin(out - 0.6))
            ax.add_patch(FancyArrowPatch(start, end, connectionstyle="arc3,rad=-2.2",
                                         arrowstyle="-|>", mutation_scale=18,
                                         color=COLORS[a], linewidth=2))
            edge_label(x1 + 1.35 * math.cos(out), y1 + 1.35 * math.sin(out), p, COLORS[a])
            continue
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                     connectionstyle=f"arc3,rad={RAD}",
                                     arrowstyle="-|>", mutation_scale=18,
                                     shrinkA=R * 72 * 1.05, shrinkB=R * 72 * 1.05,
                                     color=COLORS[a], linewidth=2))
        dx, dy = x2 - x1, y2 - y1
        cx, cy = (x1 + x2) / 2 + RAD * dy, (y1 + y2) / 2 - RAD * dx
        t = 0.3
        mx = (1 - t) ** 2 * x1 + 2 * t * (1 - t) * cx + t ** 2 * x2
        my = (1 - t) ** 2 * y1 + 2 * t * (1 - t) * cy + t ** 2 * y2
        edge_label(mx, my, p, COLORS[a])

ax.set_xlim(-6.2, 6.2)
ax.set_ylim(-6.2, 6.2)
ax.set_aspect("equal")
ax.axis("off")
ax.set_title(f"Markov chain for S = {S}\n(arrow color = state it leaves from)",
             color=DARK, fontsize=12)
plt.tight_layout()
plt.savefig("markov_graph.png", dpi=150)
plt.show()
