"""Exact set cover by iterative-deepening decision search.

Strategy, in the order the code applies it:

1.  Every subset becomes one Python int used as a bitmask over the
    universe, so covering an element set is a single AND-NOT and the
    number of still-uncovered elements is int.bit_count().
2.  Empty subsets and duplicates vanish.  A subset that is contained
    in another subset can never belong to a strictly better cover
    than the larger one, so only inclusion-maximal subsets survive.
3.  An element whose covering subsets are a superset of another
    element's covering subsets is redundant: any cover of the second
    element automatically covers the first.  Redundant elements are
    dropped from the universe before searching.  (Equal covering
    families keep exactly one representative.)
4.  Elements are then renumbered by increasing degree (the number of
    subsets containing them).  After renumbering, the lowest set bit
    of an uncovered mask is always a rarest uncovered element, which
    makes both the packing bound and the branching choice a short
    lowest-bit loop instead of a scan over all elements.
5.  A greedy cover gives an upper bound; a packing bound gives a
    lower bound.  The packing bound greedily collects uncovered
    elements no two of which lie in a common subset; each collected
    element needs its own subset in every cover.  It is combined
    with a counting bound from the largest subset sizes: r subsets
    cover at most the sum of the r largest sizes, so a remainder
    bigger than that cannot be covered by r subsets.  The same
    prefix sums prune individual candidates whose gain plus the
    best possible gain of the remaining budget is too small.
6.  The optimum is found by decision search, not by branch and
    bound from above: ask "can r subsets cover what remains?" for
    r = lower bound, lower bound + 1, ... until the answer is yes.
    Proving the small values impossible is usually far cheaper than
    enumerating covers near the greedy size, because the packing
    bound prunes almost every branch near the leaves.  Budgets of
    one and two are answered directly without recursion overhead.
7.  Inside the decision search we branch on the rarest uncovered
    element (an element in one subset forces that subset), trying
    the subsets that cover the most still-uncovered elements first,
    and dropping a candidate whose uncovered part is contained in
    an earlier candidate's.  A memo table records, for each
    uncovered mask seen, the largest r for which it already failed,
    and the packing bound computed for it, so neither is re-proved.

Input/output follow the grader: one file in the input directory
(MAKEFUN_INPUT_DIR, default /input) and the answer written to the
same-named .out file in the output directory (MAKEFUN_OUTPUT_DIR,
default /output).  With no input directory present the program
falls back to reading stdin and writing stdout, which is how the
brief's sample is checked locally.  Everything is deterministic:
ties are broken by fixed index order, never by hash order or time.
"""

import os
import sys


def _maximal(masks):
    """Inclusion-maximal masks among `masks`, largest first."""
    ordered = sorted(set(m for m in masks if m),
                     key=int.bit_count, reverse=True)
    kept = []
    for mask in ordered:
        for other in kept:
            if mask & ~other == 0:
                break
        else:
            kept.append(mask)
    return kept


def solve_instance(universe_size, masks):
    """Return the exact minimum cover size, or -1 when impossible."""
    full = (1 << universe_size) - 1
    union = 0
    for mask in masks:
        union |= mask
    if union != full:
        return -1
    if full == 0:
        return 0

    subsets = _maximal(masks)

    # Covering family of each element, as a bitmask over subsets.
    cover_family = [0] * universe_size
    for index, mask in enumerate(subsets):
        bit = 1 << index
        rest = mask
        while rest:
            low = rest & -rest
            cover_family[low.bit_length() - 1] |= bit
            rest ^= low

    # Drop redundant elements: element a is redundant when some other
    # element b has cover_family[b] contained in cover_family[a]
    # (covering b then covers a too).  For equal families keep the
    # first element only, which the index tie-break below ensures.
    keep = full
    for a in range(universe_size):
        family_a = cover_family[a]
        for b in range(universe_size):
            if a == b:
                continue
            family_b = cover_family[b]
            if family_b & ~family_a == 0 and (family_b != family_a or b < a):
                keep &= ~(1 << a)
                break
    if keep != full:
        subsets = _maximal([mask & keep for mask in subsets])
        full = keep

    # Renumber the surviving elements by increasing degree so the
    # lowest set bit of any uncovered mask is a rarest element.
    degree = [0] * universe_size
    for mask in subsets:
        rest = mask
        while rest:
            low = rest & -rest
            degree[low.bit_length() - 1] += 1
            rest ^= low
    survivors = [e for e in range(universe_size) if (full >> e) & 1]
    survivors.sort(key=lambda e: (degree[e], e))
    renumber = [0] * universe_size
    for new_index, old_index in enumerate(survivors):
        renumber[old_index] = new_index
    relabeled = []
    for mask in subsets:
        new_mask = 0
        rest = mask
        while rest:
            low = rest & -rest
            new_mask |= 1 << renumber[low.bit_length() - 1]
            rest ^= low
        relabeled.append(new_mask)
    subsets = relabeled
    width = len(survivors)
    full = (1 << width) - 1

    # Per element: subsets covering it (largest first), and the
    # conflict mask of all elements sharing a subset with it.
    elem_subsets = [[] for _ in range(width)]
    conflict = [0] * width
    for mask in subsets:
        rest = mask
        while rest:
            low = rest & -rest
            element = low.bit_length() - 1
            elem_subsets[element].append(mask)
            conflict[element] |= mask
            rest ^= low
    for covering in elem_subsets:
        covering.sort(key=int.bit_count, reverse=True)

    # Prefix sums of the largest subset sizes: r subsets together
    # cover at most size_prefix[r] elements.
    sizes = sorted((mask.bit_count() for mask in subsets), reverse=True)
    size_prefix = [0]
    for size in sizes:
        size_prefix.append(size_prefix[-1] + size)

    def packing_bound(uncovered, limit):
        """Greedy packing of pairwise-incompatible elements.

        Stops as soon as the bound exceeds `limit`; the partial
        count is still a valid lower bound, so it can be cached.
        """
        bound = 0
        rest = uncovered
        while rest:
            low = rest & -rest
            bound += 1
            if bound > limit:
                return bound
            rest &= ~conflict[low.bit_length() - 1]
        return bound

    # Greedy upper bound (also the answer when it meets the bound).
    uncovered = full
    greedy = 0
    while uncovered:
        best_gain = -1
        best_mask = 0
        for mask in subsets:
            gain = (mask & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_mask = mask
        uncovered &= ~best_mask
        greedy += 1

    start = packing_bound(full, greedy)
    counting = 0
    while size_prefix[counting] < width:
        counting += 1
    if counting > start:
        start = counting
    if start >= greedy:
        return greedy

    failed = {}
    bound_cache = {}

    def can_cover(uncovered, budget):
        """True when `budget` subsets can cover `uncovered`."""
        if not uncovered:
            return True
        if budget <= 0:
            return False
        seen = failed.get(uncovered)
        if seen is not None and budget <= seen:
            return False
        uncovered_count = uncovered.bit_count()
        if uncovered_count > size_prefix[budget]:
            failed[uncovered] = budget
            return False
        branch = (uncovered & -uncovered).bit_length() - 1
        candidates = elem_subsets[branch]
        if budget == 1:
            for mask in candidates:
                if mask & uncovered == uncovered:
                    return True
            failed[uncovered] = budget
            return False
        if budget == 2:
            for mask in candidates:
                rest = uncovered & ~mask
                if not rest:
                    return True
                rest_branch = (rest & -rest).bit_length() - 1
                for other in elem_subsets[rest_branch]:
                    if other & rest == rest:
                        return True
            failed[uncovered] = budget
            return False
        bound = bound_cache.get(uncovered)
        if bound is None:
            bound = packing_bound(uncovered, budget)
            bound_cache[uncovered] = bound
        if bound > budget:
            failed[uncovered] = budget
            return False
        if len(candidates) == 1:
            if can_cover(uncovered & ~candidates[0], budget - 1):
                return True
        else:
            gains = []
            for mask in candidates:
                gains.append(((mask & uncovered).bit_count(), mask))
            gains.sort()
            # Candidates are tried by decreasing gain.  One whose
            # uncovered part is contained in an earlier candidate's
            # part, or whose gain cannot reach the remainder even
            # with the largest possible later gains, is skipped.
            reach = size_prefix[budget - 1]
            tried = []
            for gain, mask in reversed(gains):
                if gain + reach < uncovered_count:
                    break
                part = mask & uncovered
                dominated = False
                for earlier in tried:
                    if part & ~earlier == 0:
                        dominated = True
                        break
                if dominated:
                    continue
                tried.append(part)
                if can_cover(uncovered & ~mask, budget - 1):
                    return True
        if seen is None or budget > seen:
            failed[uncovered] = budget
        return False

    for budget in range(start, greedy):
        if can_cover(full, budget):
            return budget
    return greedy


def solve_batch(data):
    """Parse the whole batch from bytes and return answer bytes."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    pos = 0
    total = numbers[pos]
    pos += 1
    answers = []
    for _ in range(total):
        universe_size = numbers[pos]
        subset_count = numbers[pos + 1]
        pos += 2
        masks = []
        for _ in range(subset_count):
            k = numbers[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << numbers[pos]
                pos += 1
            masks.append(mask)
        answers.append(str(solve_instance(universe_size, masks)))
    return ("\n".join(answers) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
    output_dir = os.environ["MAKEFUN_OUTPUT_DIR"]
    names = []
    if os.path.isdir(input_dir):
        names = [name for name in os.listdir(input_dir)
                 if name.endswith(".in")]
    if names:
        names.sort()
        os.makedirs(output_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(input_dir, name), "rb") as handle:
                data = handle.read()
            result = solve_batch(data)
            out_name = name[:-3] + ".out"
            with open(os.environ["MAKEFUN_OUTPUT_DIR"] + "/" + out_name,
                      "wb") as handle:
                handle.write(result)
    else:
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
