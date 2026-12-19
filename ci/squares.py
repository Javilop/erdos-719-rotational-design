"""Integer square identities on two- and four-point roots."""
from collections import Counter
from itertools import combinations as choose, permutations


def orbits(triples):
    """Cover 2^20 labelled masks by relabelling a representative."""
    pos = {t: 1 << i for i, t in enumerate(triples)}
    images = [[pos[frozenset(p[x] for x in t)] for t in triples]
              for p in permutations(range(6))]
    covered = bytearray(1 << 20)
    count = 0
    for m in range(1 << 20):
        if covered[m]:
            continue
        count += 1
        holes = [i for i in range(20) if m >> i & 1]
        for perm in images:
            covered[sum(perm[i] for i in holes)] = 1
        yield m
    if count != 2136 or not all(covered):
        raise ValueError('incomplete six-point orbit list')


def products(triples):
    """Make incidence tests independently of the integer coefficients."""
    pos = {t: 1 << i for i, t in enumerate(triples)}

    def bit(*xs):
        return pos[frozenset(xs)]

    s = set(range(6))
    two = []
    for u, v in choose(range(6), 2):
        pairs = list(choose(sorted(s-{u, v}), 2))
        tests = [(bit(u,v,x) | bit(u,v,y), bit(u,x,y), bit(v,x,y)) for x,y in pairs]
        terms = [(i, j, len(set(q) & set(r))) for i,q in enumerate(pairs)
                 for j,r in enumerate(pairs)]
        two.append((tests, terms))
    four = []
    for b in permutations(range(6), 4):
        x, y = sorted(s-set(b))
        holes = [pos[frozenset(b)-{v}] for v in b]
        first = [bit(u,v,x) for u,v in choose(b,2)]
        second = [bit(u,v,y) for u,v in choose(b,2)]
        four.append((holes, first, second))
    return two, four


def local(mask, tests):
    """Product counts, independent of order and coefficients."""
    two, four = tests
    pairs, quads = Counter(), Counter()
    for probes, terms in two:
        flags = []
        for b, x, y in probes:
            i = (mask & b).bit_count()
            u, v = int(bool(mask & x)), int(bool(mask & y))
            flags.append((3*i+u+v, i, u-v))
        for p, q, d in terms:
            i, j, z = flags[p]
            k, l, w = flags[q]
            pairs[9, i, k, d] += 1
            if z*w:
                pairs[3, j, l, d] += z*w

    def code(bits):
        return sum(1 << i for i, b in enumerate(bits) if b & mask)

    for holes, first, second in four:
        m = code(holes)
        if m & (m+1):
            continue
        quads[m.bit_count(), code(first), code(second)] += 1
    return tuple(pairs.items()), tuple(quads.items())


def evaluator(n, forms):
    """Return exact numerator scores. All multipliers must be positive integers."""
    if type(forms) is not list:
        raise ValueError('square list')
    vectors = {3: [], 9: []}
    roots = [[] for _ in range(5)]
    for row in forms:
        if (type(row) is not list or len(row) not in (4, 10, 66) or
                not all(type(v) is int for v in row) or row[0] <= 0):
            raise ValueError('invalid square multiplier or dimension')
        if len(row) == 66:
            if row[1] not in range(5):
                raise ValueError('invalid root type')
            roots[row[1]].append((row[0], row[2:]))
        else:
            vectors[len(row)-1].append((row[0], row[1:]))
    weights = ((n-4)*(n-5), n-4, 2)
    two = {(l, i, j, d): weight * sum(c*r[i]*r[j] for c,r in vs)
           for l,vs in vectors.items() for i in range(l) for j in range(l)
           for d,weight in enumerate(weights)}
    four = {(t, i, j): sum(c*(r[i]**2+r[j]**2+2*(n-5)*r[i]*r[j]) for c,r in vs)
            for t,vs in enumerate(roots) if vs for i in range(64) for j in range(64)}

    def score(pairs, quads):
        value = sum(m*two[key] for key,m in pairs)
        if four:
            value += sum(m*four.get(key, 0) for key,m in quads)
        return value

    return score
