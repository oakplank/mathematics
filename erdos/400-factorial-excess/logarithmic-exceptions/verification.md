# Reproducing the finite checks

Run these commands in this directory with Python 3.10 or later. They use the Python standard library. The entropy checker imports the rational interval routines in the previous proof. [Rational logarithm bounds](../check_density_entropy.py)

    python check_translated_density.py
    python check_digit_blocks.py
    python check_corridor.py
    python check_target_sieve.py

| Check | Observed result |
|---|---|
| Entropy and small-prime margins | Rational intervals put the dimension sums above 1.00038 and 1.00041. The coefficients in bases 2, 3 and 5 exceed 1.36143, 1.36144 and 1.36150. |
| Translated digit split | The modular identity, complements and joint distribution passed at every residue modulo 125 and 625. Both target-grid counts matched enumeration. |
| Digit blocks | 12,690 blocks in four shifted progressions matched their fractional-part bins. Four full periods gave exact uniformity. A step divisible by the base and a block containing a leading zero gave the expected nonuniform distributions. |
| Reserve interval | Around 729, 625, 2,187 and 3,125, the translated grid had 14,378 hits. All 25,065 shifts from the 5,013 qualifying initial splits met the required inequalities at 2, 3 and 5. Of those shifts, 23,505 also passed divisibility at every prime. |
| Carry sieve | 15,677 small cases included 1,377 failures of the sufficient large-prime test. Another 11,040 checks used progressions with a prescribed high valuation. The program compared 824 further fixed-target digit identities. |

The reserve-interval check allows some shifts to fail at large primes. Its purpose is to ensure that the whole interval survives the small primes so that a suitable shift can later be chosen. The finite scripts check identities and the implementation. The exceptional count at arbitrarily large inputs follows from the theorems in the manuscripts. [Density checks](check_translated_density.py) · [Digit blocks](check_digit_blocks.py) · [Reserve interval](check_corridor.py) · [Carry sieve](check_target_sieve.py) · [Raw sieve counts](checks.txt)
