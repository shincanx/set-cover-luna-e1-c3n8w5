# Exact Set Cover — IDA* Decision Search with Packing Bound

[![make.fun bounty](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![make.fun rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/shincanx/set-cover-luna-e1-c3n8w5/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![make.fun reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/shincanx/set-cover-luna-e1-c3n8w5/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty
[Exact Set Cover Benchmark (Python)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918):
find the exact minimum number of subsets covering the universe
(or -1 when impossible) for a batch of instances, least CPU wins.

## Method

`main.py` (Python 3.13, standard library only) represents every
subset as an integer bitmask and solves each instance exactly:

- deduplication, inclusion-maximal subset pruning, and removal of
  redundant elements (an element whose covering subsets are a
  superset of another element's is covered automatically);
- elements renumbered by increasing degree, so the lowest set bit
  of an uncovered mask is always a rarest uncovered element;
- a greedy cover as the upper bound and a packing bound (elements
  no two of which share a subset) plus a largest-sizes counting
  bound as the lower bound;
- iterative-deepening decision search: test whether a cover of
  size k exists for k = lower bound, lower bound + 1, ...,
  branching on the rarest uncovered element, trying candidates by
  decreasing gain, with memoised failures and cached packing
  bounds, and direct answers for budgets of one and two.

## I/O

The grader gives one input file in the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and expects the answer in
the same-named `.out` file in the output directory
(`MAKEFUN_OUTPUT_DIR`, default `/output`). With no input directory
present, the program falls back to stdin/stdout:

```bash
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 main.py
# 2
# -1
```
