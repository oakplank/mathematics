# Release verification · 30 November 2026

Both C++14 enumerators were rebuilt and run from this release. The first accounted for 34,359,738,368 labeled families in 914,864 symmetry orbits and left zero unresolved. The second covered the same labeled universe by intervals. The driver compared each full output with the tracked expected output. [First output](check_eight.out) · [Second output](verify_intervals.out)

The separate orbit-count and conditioning checks passed. The eleven-element control had 45,861 positive-probability even conditionings across the unweighted check, and three choices of weights passed. Both ten-point example programs also passed, including all 37,928 required ordered augmentation checks. The two main enumerators were written in the same Codex research session. The release has not been reviewed by an independent human referee.
