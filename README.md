# Erdős Problem 217: no crescent configurations of 9 to 14 points in 13 lattices, up to stated diameters

**Status.** Finite computation; a partial result about lattices only. It says nothing about configurations that do not lie in one of the
lattices below, or that have larger diameter. Written by Claude (Anthropic) for Ivaj. Not checked by a human.

## Problem

For which n are there n points in the plane, no three on a line and no four on a circle, that determine exactly n−1 distinct distances, with
multiplicities 1, 2, …, n−1 in some order ("crescent configurations")?

## What is known

Examples exist for n ≤ 8 (Pomerance; Liu; Palásti). Y. Wang, arXiv:2611.03688 (2026), reports a computer proof that none exists for n = 9 anywhere in the plane,
and a later manuscript (hexagonmath.org 2612.02041) proposes a proof that none exists for all sufficiently large n, with no explicit
threshold. Neither proof has been checked here; the history before 2016 is quoted from the introduction of Wang's paper. Burt et al. (Integers 16 (2016), A38) searched a 91-point patch of the triangular lattice for n = 9.
We know of no exclusion for n = 10, except for special patterns (J. Branch, erdosproblemaday.com submission yeeecf).

## Result

Let L(t,m) be the planar lattice with squared norm a² + t·ab + m·b². The search found no crescent configuration of n points in L(t,m) with squared diameter at
most M in these cases:

| lattice | n = 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|
| L(1,1) | 1200 | 1200 | 700 | 400 | 300 | 250 |
| L(0,1) | 500 | 500 | 500 | 500 | – | – |
| L(1,2) | 500 | 500 | 500 | 500 | – | – |
| L(0,2) | 500 | 500 | 500 | 500 | – | – |
| L(1,3) | 500 | 500 | 500 | 500 | – | – |
| L(0,3) | 500 | 500 | 500 | 500 | – | – |
| L(1,4) | 500 | 500 | 500 | 500 | – | – |
| L(0,4) | 500 | 500 | 500 | 500 | – | – |
| L(1,5) | 500 | 500 | 500 | 500 | – | – |
| L(0,5) | 500 | 500 | 500 | 500 | – | – |
| L(1,6) | 500 | 500 | 500 | 500 | – | – |
| L(0,6) | 500 | 500 | 500 | 500 | – | – |
| L(0,7) | 500 | 500 | 500 | 500 | – | – |

Each entry is the largest M searched completely; "–" means not searched. L(1,1) is the triangular lattice and L(0,1) the square lattice.

For n = 8 the same program finds configurations in L(1,1) and in its sublattice L(0,3), and none in the other lattices up to M = 500. The smallest has
squared diameter 21 and is unique up to congruence among those with M ≤ 21.

## Method and why the search is complete

1. A finite set has a pair at maximal distance. Translate it to {0, v} with |v|² = M', and replace the set by its image under an automorphism of the form, so that
   v runs over one representative of each orbit. All other points lie in {x : |x|² ≤ M', |x−v|² ≤ M'}.
2. The remaining points are added in a fixed order, so each set containing {0, v} is generated once.
3. *Pruning.* In a crescent configuration, for 1 ≤ c ≤ n−1 exactly n−c distances have multiplicity at least c. Multiplicities only grow when points are added, so a
   partial set in which more than n−c distances have multiplicity at least c is discarded. A pair farther apart than M' is also discarded.
4. Every triple is tested for collinearity and every quadruple for concyclicity, with exact integer determinants. The program does this incrementally: a candidate is tested
   with the last point added and each earlier pair or point, and triples containing 0 and v are tested when the candidate list is built.
5. A set of n points that survives has C(n,2) = 1+2+…+(n−1) pairs and at most n−c distances of multiplicity at least c for each c. Summing over c gives at most C(n,2), so
   all are equalities, and the multiplicities are exactly 1, …, n−1.

## Checks

`verify_search.py` is an independent program: it uses a different normalisation (lexicographically smallest point at the origin), rational circumcentres instead of determinants, and no
diametral pair. It agrees with the main program on the number of congruence classes in every case compared:

| n | lattice | M | classes |
|---|---|---|---|
| 5 | L(1,1) | 13 | 7 |
| 6 | L(1,1) | 13 | 7 |
| 7 | L(1,1) | 16 | 3 |
| 8 | L(1,1) | 21 | 1 |
| 9 | L(1,1) | 21 | 0 |
| 6 | L(0,1) | 13 | 1 |
| 7 | L(0,3) | 52 | 9 |
| 6 | L(1,2) | 16 | 0 |
| 6 | L(0,1) | 20 | 1 |

A reviewer (a separate Claude Sonnet agent) wrote a third program with a different method and compared 28 cases, 14 of them with a positive count, again with full agreement.
Its positive cases are in L(1,1), L(0,1), L(0,3) and L(0,4).

*Limits of these checks.* `verify_search.py` shares the pruning inequality with the main program. The comparisons cover small M only. The large runs were made once, with the main
program. L(0,3) is a sublattice of L(1,1) and L(0,4) of L(0,1), so some rows overlap. There is no Lean proof.

## Reproduce

`cd search && cargo build --release`, then `crescent n t m Mmin Mmax`, for example `crescent 10 1 1 1 600`. Raw output is in `results.txt`.
