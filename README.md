# Set Cover Blitz

![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)
![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/zqzqzq68/set-cover-blitz-bce0e499/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/zqzqzq68/set-cover-blitz-bce0e499/reward.svg)

An entry for the make.fun bounty
[Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

`main.py` reads a batch of exact set cover instances (universe up to
40 elements, up to 64 subsets each) from standard input and writes
the minimum number of subsets covering the universe, or -1 when
impossible, one integer per line.

Method: dominated subsets and redundant elements are removed, a
fractional packing (dual ascent) gives a lower bound, greedy plus a
beam search give an upper bound, and branch-and-bound on the rarest
uncovered element closes the remaining gap exactly. A soft time
guard keeps one hard case from sinking the rest of the batch.

Run it with `python3 main.py < input.txt`. Standard library only.
