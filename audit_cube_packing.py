"""Red-team checks. Python >= 3.10, standard library, no imported cube data.

Checks the revised arguments independently of verify_cube_packing.py.
Only A(10,3) <= 72 is taken as an external theorem.  The search for
mixed optimal colorings up to dimension six uses no code bounds at all.
"""
from fractions import Fraction as Q
from math import comb
from itertools import combinations, accumulate
from functools import reduce, cache
from operator import xor


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def mixed_search(n):
    """Exact mixed optimum, by an independent search over distance graphs.

    Translate a minority vertex of color 1 to 0. Complete the opposite
    side with 1 wherever possible.  For colors 2,...,n-1 any partial
    assignment can be extended to a maximal clique in its compatibility
    graph by overwriting later colors, never reducing low-color coverage.
    """
    size = 1 << n
    full = (1 << size) - 1
    even = sum(1 << v for v in range(size) if v.bit_count() % 2 == 0)
    odd = full ^ even
    graph = {i: [sum(1 << v for v in range(size) if (v ^ u).bit_count() > i)
                 for u in range(size)] for i in range(1, n)}

    def cliques(i, p, x=0, r=0):
        # Bron-Kerbosch, P possible extensions, X explored extensions.
        if not (p | x):
            yield r
        elif p:
            adj = graph[i]
            u = ((p | x) & -(p | x)).bit_length() - 1
            for v in bits(p & ~adj[u]):
                yield from cliques(i, p & adj[v], x & adj[v], r | (1 << v))
                p ^= 1 << v
                x |= 1 << v

    # A maximum clique may be translated to contain vertex 0.
    cap = {i: 1 + max(c.bit_count() for c in cliques(i, graph[i][0]))
           for i in range(2, n)}
    rest = {i: sum(cap[j] for j in range(i, n)) for i in range(2, n+1)}
    best = -1
    witness = None

    def assign(i, free, blocks):
        nonlocal best, witness
        covered = size - free.bit_count()
        if covered + rest[i] <= best:
            return
        if i == n:
            best, witness = covered, blocks
            return
        for c in sorted(cliques(i, free), key=int.bit_count, reverse=True):
            if covered + c.bit_count() + rest[i+1] <= best:
                break
            assign(i+1, free ^ c, blocks + (c,))

    def first(need, choices, minority, majority, s):
        if majority.bit_count() < s or majority.bit_count() + s + rest[2] <= best:
            return
        if need == 0:
            block = minority | majority
            assign(2, full ^ block, (block,))
            return
        for v in bits(choices):
            if choices.bit_count() < need:
                break
            choices ^= 1 << v
            first(need-1, choices, minority | (1 << v), majority & graph[1][v], s)

    for s in range(1, size//4+1):
        first(s-1, even ^ 1, 1, odd & graph[1][0], s)
    if witness is None:
        return None
    assert best < size and witness[0] & even and witness[0] & odd
    assert sum(b.bit_count() for b in witness) == reduce(int.__or__, witness).bit_count() == best
    for i, b in enumerate(witness, 1):
        assert all((x ^ y).bit_count() > i for x, y in combinations(bits(b), 2))
    answer = size - best + n - 1
    print("Mixed Q%d: %d colors. Classes 1..%d:" % (n, answer, n-1),
          [list(bits(b)) for b in witness])
    return answer


def cap(n, d):
    """Derive the small-dimension rows, with just one literature input."""
    if d > n:
        return 1
    if n < 2*d:
        return 2*(d//(2*d-n))
    if (n,d) == (11,4):
        return 72  # Ostergard, Baicheva & Kolev, IEEE Trans. IT 45 (1999)
    if (n,d) == (13,4):
        weights = [(13-2*j+(-1)**j)**2-4 for j in range(14)]
        assert min(weights) >= 0 and weights[0] == weights[-1] == 192
        return 2**13*12//384
    if (n,d) in [(9,4), (13,6)]:
        kernel = [t + (t*t-n)//2 for h in [0,*range(d,n+1,2)] for t in [n-2*h]]
        if n == 9:
            assert kernel == [45,-3,-3,13] and 45*21-3*21*20+16*20 < 45
            return 20
        assert kernel == [91,-5,-5,11,43] and 43+5 <= 4*(11+5)
        return 1+(91+4*(11+5))//5
    return 2*cap(n-1,d)


@cache
def volumes(m):
    return list(accumulate(comb(m,i) for i in range(m+1)))


def polygon(m, p):
    """Normalized closed-neighborhood excess from raw interpolation nodes."""
    full = 1 << m
    a, u = 0, 0
    volume = volumes(m)
    for b, v in zip(volume, volume[1:]+[full]):
        if a <= p*full <= b:
            return (u+(p*full-a)*Q(v-u, b-a))/full - p
        a, u = b, v
    raise ValueError(p)


def low_bounds(n):
    m = n-1
    M = 1 << m
    row = [cap(n,d) for d in range(4,n+2,2)]
    # Explicitly build closed neighborhoods of initial simplicial segments.
    vertices = sorted(range(M), key=lambda v: (v.bit_count(), -v))
    seen = set()
    gaps = []
    for b, v in enumerate(vertices[:M//2], 1):
        seen.add(v)
        seen.update(v ^ (1<<i) for i in range(m))
        allowance = sum(min(b,c) for c in row)
        gap = len(seen)-b-allowance
        assert gap >= M*polygon(m,Q(b,M))-allowance > 0
        gaps.append(gap)
    low = sum(row[i//2-1] for i in range(2,n))
    assert low < M
    return M+n-1-low, min(gaps)


def construction(n):
    """Regenerate the manuscript separately from the original Python code."""
    U = range(1<<n)
    codes = {d: {0,(1<<d)-1} for d in range(4,18,2)}
    if n <= 8 or n >= 13:
        codes[4] = {v for v in U if v.bit_count()%2 == 0 and reduce(xor,bits(v),0)==0}
    if n <= 8:
        masks = [1,2,4,7,8,11]
    elif n <= 10:
        # Rotate strings in the opposite direction.
        strings = [format(x,'010b') for x in (11,117,191,205)]
        codes[4] = {int(s[j:]+s[:j],2) for s in strings for j in range(10)}
        masks = [0,3,4,7,1,2,13] if n==9 else [0,3,13,14,1,2,4,7]
        codes[6] = {0,504,455,63} if n==9 else {
            0, 1023^15, 1023^113, 1023^402, 1023^676, 1023^840}
    elif n <= 12:
        masks = [1,2,4,7,16,19,64,67,256,259]
        R = {0} | {2048+sum(1<<((a+t)%11) for a in (1,3,4,5,9)) for t in range(11)}
        P = {x^y for x in R for y in R if x != y} | {3*4**j for j in range(6)}
        codes[4], codes[6] = [c | {4095-x for x in c} for c in (P,R)]
        codes[8] = {0,255,3855,4080}
    else:
        masks = [1<<i for i in range(n-2)]
        # Write a basis of RM(1,4) directly.
        affine = {0}
        for generator in (0xaaaa,0xcccc,0xf0f0,0xff00,0xffff):
            affine |= {x^generator for x in affine}
        codes[8] = affine
        codes[6] = {v^c for v in affine for c in
                    (0,27328,50848,9448,29224,47176,7816,23648)}
        codes[10] = {0,1023,31775,32736}
    colors = {1: {x for x in U if x.bit_count()%2 == 0}}
    for i in range(2,n):
        d = i+2-i%2
        colors[i] = {x^masks[i-2] for x in codes[d] if x in U}
        assert len(colors[i]) == cap(n,d)
    unused = set(U).difference(*colors.values())
    colors.update({i:{x} for i,x in enumerate(sorted(unused),n)})
    return colors


def validate(n, colors):
    labels = [0]*(1<<n)
    assert set(colors) == set(range(1,len(colors)+1))
    pairs = 0
    for i, group in colors.items():
        assert group
        for x in group:
            assert 0 <= x < len(labels) and not labels[x]
            labels[x] = i
        if i == 1:
            assert all((x^(1<<j)) not in group for x in group for j in range(n))
        else:
            assert all((x^y).bit_count() > i for x,y in combinations(group,2))
            pairs += comb(len(group),2)
    assert all(labels)
    return pairs


def attacks(n, colors):
    """Force a singleton to color 1. Try to repair all resulting conflicts.

    The old minority-side low classes stay fixed, except for the singleton.
    All admissible assignments of even labels to its neighbors are considered
    via bipartite matching, unused neighbors receive distinct singleton labels.
    Only lost labels are deleted. Not a global search for n>=7.
    """
    eligible = {}
    for i in range(2,n,2):
        # Work on the originally even side, where all conflicts will occur.
        eligible[i] = {x for x in colors[1] if all((x^y).bit_count()>i for y in colors[i])}
    gain, best = -1, None
    def match(i, visited):
        for v in edges[i]:
            if v not in visited:
                visited.add(v)
                if v not in assigned or match(assigned[v], visited):
                    assigned[v] = i
                    return True
        return False
    tested = 0
    for index in range(n, len(colors)+1):
        z, = colors[index]
        neighbors = {z^(1<<j) for j in range(n)}
        tested += 1
        edges = {i: a & neighbors for i,a in eligible.items()}
        assigned = {}
        for i in edges:
            match(i, set())
        if len(assigned) > gain:
            gain, best = len(assigned), (index,z,neighbors,assigned)
    index,z,neighbors,assigned = best
    new = {i:set(c) for i,c in colors.items()}
    new[1].difference_update(neighbors)
    new[1].add(z)
    assert len({v.bit_count()%2 for v in new[1]}) == 2
    for v,i in assigned.items():
        new[i].add(v)
    free = sorted(neighbors - assigned.keys())
    assert free
    new[index] = {free[0]}
    for v in free[1:]:
        new[len(new)+1] = {v}
    validate(n,new)
    assert len(new)-len(colors) == n-1-gain > 0
    return tested, n-1-gain, z, sorted(assigned.items())


def high_checks():
    """Test revised proof base cases and the dimension recurrences.
    The induction itself is mathematical. Additional rows are regression tests.
    """
    intervals = ((Q(5,2),4),(4,6),(6,9))
    assert Q(17,3)**2 > 32 and 6**2 > 32
    table = {17:[121,490,469,1246,2588,8932,4105,2592],
             18:[210,579,1178,2908,3420,11416,5493,9174]}
    old = {}
    for m in range(16,257):
        n = m+1
        vol = list(accumulate(comb(m,i) for i in range(m//2+1)))
        k = (m-1)//3
        assert 6*vol[k] < (1<<m) and 6*vol[(m-1)//2] > (1<<m)
        u = [Q(1,s) for s in vol[1:]]
        assert (m+3)*vol[4] < 1<<(m+1)
        assert 2*sum(u) < 1
        gaps, diagnostics = [], []
        for p in (Q(1,6),Q(1,2)):
            boundary = polygon(m,p)
            diagnostics.append(n*boundary)
            gaps.append(boundary-2*sum(u))
        diagnostics.append(-n*sum(u[1:]))
        for j,interval in enumerate(intervals,1):
            for x in interval:
                L = Q(x)
                upper = Q(17,3) if x==Q(5,2) else 2**x
                tail = (n-L+2)*sum(u[j:])
                diagnostics.append(-tail)
                gaps.append(L - (Q(3,2)+L/(2*n))*j - upper*tail)
        assert all(g>0 for g in gaps)
        if m >= 18:
            assert all(a>=b for a,b in zip(diagnostics,old[m-2]))
        old[m] = diagnostics
        if m<=17:
            assert [int(g*10000) for g in gaps] == table[n]
            print("Base n =",n,"floor(gaps*10000):",[int(g*10000) for g in gaps])
        # Stress-test the exact ratio at each applicable old knot.
        for t in range((m-1)//2+1):
            p = Q(vol[t],1<<m)
            ratio = polygon(m+2,p)/polygon(m,p)
            assert ratio == 1-Q(3*m-4*t-1,4*(m-t)*(t+2)),(m,t,ratio)
            if 3*t >= m-3:
                assert ratio*(m+3) >= m+1
    print("Revised high-dimensional checks passed for n=17..257.")


def test_nearby_claims():
    # Complete two partial mixed patterns on Q17 by unique labels >=17.
    # Only vertices with repeated labels can create conflicts.
    for block, shifted, label, after in [
            ({1}, {0,7}, 2, {1,7}), ({1,13}, {0,15}, 3, {1,13})]:
        first = block | {48,192,768}
        assert first.isdisjoint(shifted)
        assert all((x^y).bit_count() > 1 for x,y in combinations(first,2))
        assert xor(*shifted).bit_count() > label >= xor(*after).bit_count()
    # Moving a color-2 point to the other side can break a distance-3 pair.
    assert (0^7).bit_count()>2 and (1^7).bit_count()==2
    # Two different directions can break a color-3 pair at distance 4.
    assert (0^15).bit_count()>3 and (1^13).bit_count()==2
    # The stronger full-side claim is false for an optimal Q9 coloring.
    colors = construction(9)
    a, = colors[8]
    colors[8].add(a^511)
    colors[1].remove(a^511)
    validate(9,colors)
    assert len(colors)==211 and len(colors[1])==255
    print("Counterexamples to three stronger statements confirmed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not use python -O.")
    assert [mixed_search(n) for n in range(2,7)] == [None,6,10,17,29]
    test_nearby_claims()
    high_checks()
    tested = pairs = 0
    for n in range(2,17):
        bound, gap = low_bounds(n)
        coloring = construction(n)
        pairs += validate(n,coloring)
        assert bound == len(coloring)
        print("Q%d: k=%d, minimum Harper margin=%d" % (n,bound,gap))
        if n>=7:
            count,extra,z,assignment = attacks(n,coloring)
            tested += count
            print("   mixed experiments=%d, best excess=%d, z=%d, assignments=%s"
                  % (count,extra,z,assignment))
    print("Pair tests beyond color 1 (original constructions):",pairs)
    print("Single-vertex attacks:",tested)
    assert tested == 55911 and pairs == 5683340
    print("PASS")
