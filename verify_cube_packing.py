"""Check the hypercube packing-coloring manuscript with Python 3.10+.

The upper bounds on binary code sizes are external mathematical inputs.
Source: https://aeb.win.tue.nl/codes/binary-1.html (including d > n).
The neighborhood recursion and explicit colorings use only integer operations.
"""

from fractions import Fraction
from itertools import accumulate, combinations
from math import comb


# Row n lists A(n,4), A(n,6), ... through d=n (even n) or d=n+1 (odd n).
CAPACITY = {
    2:  (),
    3:  (1,),
    4:  (2,),
    5:  (2, 1),
    6:  (4, 2),
    7:  (8, 2, 1),
    8:  (16, 2, 2),
    9:  (20, 4, 2, 1),
    10: (40, 6, 2, 2),
    11: (72, 12, 2, 2, 1),
    12: (144, 24, 4, 2, 2),
    13: (256, 32, 4, 2, 2, 1),
    14: (512, 64, 8, 2, 2, 2),
    15: (1024, 128, 16, 4, 2, 2, 1),
    16: (2048, 256, 32, 4, 2, 2, 2),
}
EXPECTED = (1, 2, 3, 5, 7, 15, 25, 49, 95, 211, 421, 857, 1707, 3515, 7025, 14045, 28091)

# Only upper bounds are used in these dimensions.
UPPER = {
    17: (3276, 340, 36, 6, 2, 2, 2, 1),
    18: (6551, 673, 64, 10, 4, 2, 2, 2),
    19: (13102, 1237, 128, 20, 4, 2, 2, 2, 1),
    20: (26168, 2279, 256, 40, 6, 2, 2, 2, 2),
    21: (43688, 4096, 512, 47, 8, 4, 2, 2, 2, 1),
    22: (87333, 6941, 1024, 84, 12, 4, 2, 2, 2, 2),
}


def boundary_bound(m, b):
    """F_m(b) - b for positive integer b."""
    start = 1
    layer = 1
    while start + comb(m, layer) < b:
        start += comb(m, layer)
        layer += 1
    slope = Fraction(m - layer, layer + 1)
    return comb(m, layer) + (b - start) * (slope - 1)


def check_interpolation(n):
    """Independent lower bound from the concave polygon through ball sizes."""
    m = n - 1
    caps = CAPACITY[n]
    points = sorted({1, 1 << (m - 1), *caps})
    gaps = []
    for b in points:
        gaps.append(boundary_bound(m, b) - sum(min(b, a) for a in caps))
    assert min(gaps) > 0
    print(f"Q{n} breakpoints {points}: " + ", ".join(map(str, gaps)))


def check_recoloring():
    """Exact endpoint tests for dimensions 17--256, including outward rounding."""
    split = Fraction(7, 2)
    intervals = ((3, split), (split, 6), (6, 9))
    upper_at_split = Fraction(11314, 1000)
    assert upper_at_split**2 > 128
    min_gaps = {}
    for n in range(17, 257):
        m = n - 1
        half = 1 << m
        if n in UPPER:
            rates = [Fraction(cap, half) for cap in UPPER[n]]
        else:
            volumes = list(accumulate(comb(m, i) for i in range(m // 2 + 1)))
            rates = [Fraction(1, volume) for volume in volumes[1:]]
        assert len(rates) == m // 2 and 2 * sum(rates) < 1
        gaps = {}
        for denominator in (8, 2):
            excess = boundary_bound(m, half // denominator) / half
            gaps[f"p=1/{denominator}"] = excess - 2 * sum(rates)
        for j, interval in enumerate(intervals, 1):
            tail = sum(rates[j:])
            for endpoint in interval:
                exponent = Fraction(endpoint)
                power = upper_at_split if endpoint == split else 2**endpoint
                coefficient = Fraction(3, 2) + exponent / (2 * n)
                gaps[f"j={j}, L={endpoint}"] = exponent - coefficient * (j + n * power * tail)
        for label, gap in gaps.items():
            assert gap > 0, (n, label, gap)
            if label not in min_gaps or gap < min_gaps[label][0]:
                min_gaps[label] = (gap, n)
    for label, (gap, n) in min_gaps.items():
        print(f"{label}: smallest gap at n={n}, at least {int(10000 * gap)}/10000")


def next_neighborhood(previous):
    """Lower bounds for all closed neighborhood sizes in the next cube."""
    side = len(previous) - 1
    bounds = []
    for size in range(2 * side + 1):
        best = 2 * side
        # x <= y by symmetry. The second maximum equals previous[y] >= y.
        for x in range(max(0, size - side), size // 2 + 1):
            y = size - x
            candidate = max(previous[x], y) + previous[y]
            if candidate < best:
                best = candidate
        bounds.append(best)
    assert all(size <= bound <= 2 * side for size, bound in enumerate(bounds))
    return bounds


def check_lower(n, bounds):
    half = 1 << (n - 1)
    caps = CAPACITY[n]
    assert len(bounds) == half + 1 and bounds[0] == 0
    assert len(caps) == (n - 1) // 2
    margins = []
    for b in range(1, half // 2 + 1):
        allowance = sum(min(b, cap) for cap in caps)
        margins.append(bounds[b] - b - allowance)
    assert min(margins) > 0
    covered = half + sum(caps[i // 2 - 1] for i in range(2, n))
    assert covered < 2 * half
    return n - 1 + 2 * half - covered, min(margins)


def small_codes(n):
    """Length 10 rotations and the two distance-six templates."""
    rotations = {
        ((seed << shift) | (seed >> (10 - shift))) & 1023
        for seed in (11, 117, 191, 205) for shift in range(10)
    }
    if n == 9:
        distance_six = {0, 511 ^ 7, 511 ^ 56, 511 ^ 448}
    else:
        pairs = list(combinations(range(5), 2))
        distance_six = {0}
        for point in range(5):
            distance_six.add(sum(1 << j for j, pair in enumerate(pairs) if point not in pair))
    return {4: rotations, 6: distance_six, 8: {0, 255}, 10: {0, 1023}}


def medium_codes():
    """Length 12 Hadamard and Julin templates. See Leech & Sloane, section 2.5."""
    squares = {i * i % 11 for i in range(1, 11)}
    rows = {0}
    for shift in range(11):
        support = sum(1 << ((i + shift) % 11) for i in squares)
        rows.add(2048 | support)
    hadamard = rows | {4095 ^ row for row in rows}
    stems = {x ^ y for x, y in combinations(rows, 2)}
    stems.update(3 << (2 * i) for i in range(6))
    julin = stems | {4095 ^ word for word in stems}
    return {4: julin, 6: hadamard, 8: {0, 255, 3855, 4080},
            10: {0, 1023}, 12: {0, 4095}}


def syndrome(word):
    result = 0
    for index in range(16):
        if word & (1 << index):
            result ^= index
    return result


def large_codes():
    """Length 16 templates, bit positions indexed by four-bit vectors."""
    hamming = {x for x in range(65536) if x.bit_count() % 2 == 0 and syndrome(x) == 0}
    affine = set()
    for mask in range(16):
        word = sum(((x & mask).bit_count() % 2) << x for x in range(16))
        affine.update((word, word ^ 65535))
    offsets = (0, 27328, 50848, 9448, 29224, 47176, 7816, 23648)
    nonlinear = {word ^ offset for word in affine for offset in offsets}
    return {4: hamming, 6: nonlinear, 8: affine, 10: {0, 1023, 31775, 32736},
            12: {0, 4095}, 14: {0, 16383}, 16: {0, 65535}}


def low_colors(n):
    """Yield classes 2 through n-1. Class 1 is the whole even-weight side."""
    if n <= 8:
        short = {x for x in range(256) if x.bit_count() % 2 == 0 and syndrome(x) == 0}
        codes = {4: short, 6: {0, 63}, 8: {0, 255}}
        masks = (1, 2, 4, 7, 8, 11)
    elif n <= 10:
        codes = small_codes(n)
        masks = (0, 3, 4, 7, 1, 2, 13) if n == 9 else (0, 3, 13, 14, 1, 2, 4, 7)
    elif n <= 12:
        codes = medium_codes()
        masks = (1, 2, 4, 7, 16, 19, 64, 67, 256, 259)
    else:
        codes = large_codes()
        masks = tuple(1 << (i - 2) for i in range(2, n))
    for color in range(2, n):
        distance = 2 * (color // 2 + 1)
        words = codes[distance]
        yield color, [x ^ masks[color - 2] for x in words if x < (1 << n)]


def check_upper(n):
    total = 1 << n
    # Different even-weight words have even, nonzero distance.
    seen = {x for x in range(total) if x.bit_count() % 2 == 0}
    assert len(seen) == total // 2
    classes = dict(low_colors(n))
    assert set(classes) == set(range(2, n))
    for color, words in classes.items():
        assert len(words) == len(set(words)) == CAPACITY[n][color // 2 - 1]
        assert all(0 <= x < total for x in words) and seen.isdisjoint(words)
        for x, y in combinations(words, 2):
            assert (x ^ y).bit_count() > color, (n, color, x, y)
        seen.update(words)
    # Assign a different new color, starting at n, to each remaining word.
    return n - 1 + total - len(seen)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that all checks execute.")
    check_recoloring()
    for n in CAPACITY:
        check_interpolation(n)
    bounds = [0, 1]
    print(" n  positive b  min margin   lower   upper")
    for n in range(2, 17):
        bounds = next_neighborhood(bounds)
        lower, margin = check_lower(n, bounds)
        upper = check_upper(n)
        assert lower == upper == EXPECTED[n]
        print(f"{n:2}  {1 << (n - 2):10}  {margin:10}  {lower:6}  {upper:6}", flush=True)


if __name__ == "__main__":
    main()
