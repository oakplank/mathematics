# Release verification · 30 November 2026

All four stages ran from the public directory layout with Python 3.13, python-flint 0.9.0, SymPy 1.14.0 and g++. The input files are fetched from Vishaal Surya’s pinned reproduction of Yifei Wang’s finite classification and authenticated by the replay. [Full replay command and sources](README.md)

| Stage | Finite output checked |
|---|---|
| Seven points, at most five distances | Fourteen isolated similarity classes and two continuous families at five distances. No three-point extension. The eight-point control recovered each omitted point. |
| Seven points, six distances | 154 isolated classes and eleven continuous families. All 684 exceptional family cases were tested. All 31 eligible cores of the eight-point control recovered their three missing vertices. |
| Four additions to a six-point core | No member of the 4,450-pattern finite family extends to ten points. The control recovered all 28 six-point subsets of Palásti’s example. |
| Eight-point extensions and graph count | Independent joins recovered 426 marked patterns. The real-algebraic checks excluded all remaining families. Exactly two of the 66 six-edge graphs passed the incidence condition. |

Lean 4.33.1 checked the degree profiles, adjacency and four-disjoint-edge consequences in [RarePairDegrees.lean](RarePairDegrees.lean). Its input is the incidence inequality. The geometric proof of that inequality is in the four stages above. These are computational replays and AI-assisted mathematical checks. External specialist review is pending.
