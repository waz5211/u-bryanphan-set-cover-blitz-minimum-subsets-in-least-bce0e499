# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for each instance in the batch, in Python 3.13
(standard library only). Subsets are bitmasks; empty, duplicate and
subsumed subsets are dropped and elements are relabelled by increasing
degree. A packing/ceiling lower bound and two greedy upper bounds bracket
the answer, and a depth-first decision search (branching on the
minimum-degree uncovered element, with packing bounds, dominance
filtering and memoisation) proves the optimum from the upper bound down.
