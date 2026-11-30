"""Draw the first three witnesses from the integer-polynomial certificate."""
from pathlib import Path
from io import BytesIO
from matplotlib import pyplot as plt
from checks.witness import F, P, d2


def evaluate(coefficients, x):
    total = 0.0
    for coefficient in reversed(coefficients):
        total = total * x + coefficient
    return total


def main():
    left, right = 0.0, 1.0
    for _ in range(60):
        middle = (left + right) / 2
        if evaluate(F, middle) > 0:
            left = middle
        else:
            right = middle
    root = (left + right) / 2
    points = [(evaluate(x, root) / 480, evaluate(y, root) / 480) for x, y in P]
    lengths = {d2(P[i], P[j]) for i in range(5) for j in range(i)}
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "three-misses"})
    fig, axes = plt.subplots(1, 3, figsize=(9.4, 3.55))
    for k, ax in enumerate(axes):
        core = points[:5]
        outside = points[5 + k]
        ax.plot(*zip(*(core + core[:1])), color="#485362", lw=1.6, zorder=2)
        for i, center in enumerate(core):
            match = d2(P[i], P[k + 5]) in lengths
            if not match:
                miss = "ABCDE"[i]
            ax.plot(*zip(outside, center), color="#14648c" if match else "#b43a29",
                    lw=1.65, linestyle="-" if match else (0, (3, 2)), zorder=1)
            ax.scatter(*center, color="#243242", s=14, zorder=3)
            dx, dy = [(-8, -12), (4, -12), (5, 3), (1, 5), (-12, 2)][i]
            ax.annotate("ABCDE"[i], center, (dx, dy), textcoords="offset points",
                        size=9, color="#243242")
        ax.scatter(*outside, marker="D", s=35, color="#14648c", edgecolor="white", lw=.6, zorder=4)
        ax.set(xlim=(-1.06, 1.38), ylim=(-.9, 1.43), aspect="equal")
        ax.set_title(f"Witness {k+1} misses {miss}", fontsize=12, loc="left", color="#263746")
        ax.axis("off")
    fig.subplots_adjust(left=.025, right=.995, bottom=.10, top=.85, wspace=.14)
    fig.text(.025, .046, "Solid blue: a pentagon length     Dashed red: a new length     Diamond: the outside point",
             fontdict={"fontsize": 9, "color": "#263746"})
    svg = BytesIO()
    fig.savefig(svg, format="svg", metadata={"Date": None})
    lines = (line.rstrip() for line in svg.getvalue().splitlines())
    Path(__file__).with_name("example.svg").write_bytes(b"\n".join(lines) + b"\n")
    plt.close(fig)


if __name__ == "__main__":
    main()
