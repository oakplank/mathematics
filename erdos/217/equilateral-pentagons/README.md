# A sharp pentagon exclusion for Erdős problem 217

Take five points with equal cycle edges and five different diagonals. Count a vertex if an outside point has an old length to each of the other four vertices and a new length to that vertex. At most three vertices can count. The example below attains three, with all ten points in general position. The cycle may cross itself.

[Paper (PDF)](three-missed-vertices.pdf) · [Proof and sources](paper.md) · [Exact coordinates and standalone check](checks/witness.py) · [Four-stage proof of the rare-edge reduction](../rare-distances/README.md)

![Three witnesses in the sharp example](example.svg)

Run `python checks/witness.py` for the exact example. For both full eliminations, change to `checks` and run `uv run --no-project --isolated --python 3.13 --with python-flint==0.9.0 --with sympy==1.14.0 python -B -u replay.py`. [Release verification](verification.txt)
