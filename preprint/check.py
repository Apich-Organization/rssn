"""Finite models for the paper. Python 3.10+, standard library only."""
from fractions import Fraction as Q
from itertools import product


def frontier(family):
    """Subset-minimal supports. Each bit denotes one distinct obligation."""
    return {s for s in family if not any(t != s and t & s == t for t in family)}


def cheapest(family):
    cost = min(map(int.bit_count, family))
    return {s for s in family if s.bit_count() == cost}


def supports():
    families = [{s for s in range(8) if mask & (1 << s)} for mask in range(1, 256)]
    summaries = [(f, frontier(f), cheapest(f)) for f in families]
    misses = 0
    cases = 0
    for (a, fa, ca), (b, fb, cb) in product(summaries, repeat=2):
        all_unions = {s | t for s in a for t in b}
        pruned = frontier({s | t for s in fa for t in fb})
        if pruned != frontier(all_unions):
            raise AssertionError((a, b, pruned))
        optimum = min(map(int.bit_count, all_unions))
        # Give the local heuristic the most favourable resolution of ties.
        local = min((s | t).bit_count() for s in ca for t in cb)
        misses += local > optimum
        cases += 1
    print(f"{cases} ordered pairs, 0 frontier mismatches, {misses} local-cost misses")
    return cases, misses


def reversal():
    """Integrate (2 label - 1) y, first by label and then by observation."""
    # (mass of the cell's base measure, first moment, label densities).
    # Three open intervals of length one and the singleton at y=1.
    cells = [(1, Q(1, 2), (1, 0)), (1, Q(3, 2), (1, 2)),
             (1, Q(5, 2), (0, 2)), (1, Q(1), (2, 1))]
    by_label = [sum(m * w[i] for m, _, w in cells) for i in range(2)]
    forward = sum((2 * i - 1) * w[i] * moment
                  for i in range(2) for _, moment, w in cells)
    reverse = Q(0)
    for _, moment, weights in cells:
        density = sum(weights)
        posterior = [Q(w, density) for w in weights]
        reverse += moment * density * (posterior[1] - posterior[0])
    print(f"label masses {by_label}, forward {forward}, reverse {reverse}")
    if by_label != [4, 5] or forward != 5 or reverse != forward:
        raise AssertionError("incorrect joint law")


if __name__ == "__main__":
    if supports() != (65025, 96):
        raise AssertionError("support counts disagree with the paper")
    reversal()
