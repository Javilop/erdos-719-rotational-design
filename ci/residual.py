"""Integer recurrence for a Steiner sample followed by residual degree gains."""
from bisect import bisect_right
from functools import lru_cache
from itertools import combinations_with_replacement as multi, product
from math import prod

K = 10**14


def symmetric(values):
    return tuple(sorted(values))


def fall(n, d):
    return prod(range(n-d+1, n+1))


def available(n, profile):
    return prod(max(0, n-4-i-v) for i, v in enumerate(reversed(profile)))


def chances(a, b, c, u):
    return (a*u*(u-1)
            + max(0, u-a)*(b*(u-1)+max(0, u-1-b)*c))


def terms(n, q, d, r):
    # All products have common denominator (n-4)_8.
    c, b, a = r
    s0 = chances(a, b, c, n-10)
    s1 = chances(a, b, c, n-7)
    s2 = a+b+c
    # For q=16 take the affine design, so all q-8 ordinary choices
    # yield ordinary partners. The q-10 bound works for every design.
    t0 = (q-4)*(q-8 if q == 16 else q-10)*available(n-2, symmetric((*r, d-1)))
    t1 = (q-4)*(n-q)*max(0, n-5-d)*fall(n-9, 3)
    t2 = (q-4)*(n-q)*max(0, n-6-a)*fall(n-7, 5)
    t2 += (n-q)*(n-q-1)*fall(n-6, 6)
    return ((s0, s1, s2), (t0, t1, t2))


def curve(points):
    # Piecewise-linear F, represented by increasing nodes and decreasing slopes.
    xs = []
    ys = []
    diff = []
    last = None
    for x, val in sorted(points):
        if xs and x == xs[-1]:
            continue
        if not xs:
            ys.append(0)
        else:
            val = min(val, last)
            diff.append(-val-last)
            ys.append(ys[-1] - (x-xs[-1])*diff[-1])
        xs.append(x)
        last = val

    # diff[j] is the negative slope from node j to j+1.
    def value(x):
        j = bisect_right(xs, x)-1
        if j < 0 or x > xs[-1]:
            raise ValueError('outside interpolation range')
        return ys[j] if x == xs[j] else ys[j] - diff[j]*(x-xs[j])

    # diff is nondecreasing. Maximize F(x)-2*a*x at a node.
    def conjugate(a):
        j = bisect_right(diff, -2*a)
        return ys[j]-2*a*xs[j]

    return value, conjugate


def lowers(profile):
    for i, x in enumerate(profile):
        if x and (i == 0 or profile[i-1] != x):
            yield profile[:i] + (x-1,) + profile[i+1:]


def splits(profile):
    for i, x in enumerate(profile):
        if x and (i == 0 or profile[i-1] != x):
            yield x, profile[:i]+profile[i+1:], profile.count(x)


@lru_cache(maxsize=3)
def weights(n, q, steps=6, top=19, bottom=20):
    """Return certified integer weights, scaled by K. Arguments are degrees minus one."""
    if not 12 <= q <= n or not 0 <= top <= bottom or bottom == 0 or steps < 0:
        raise ValueError('sampling parameters')
    m = n-4
    four = list(multi(range(m+1), 4))
    three = list(multi(range(m+1), 3))
    divisors = {p: (q-3)*fall(m, 4) - (q-4)*available(n, p)
                + (n-q)*sum(p)*fall(m-1, 3) for p in four}
    base = fall(m, 4)
    w = {p: K*base//divisors[p] for p in four}
    if not steps:
        return w

    down = {r: list(lowers(r)) for r in three}
    # A decrease by zero or one in each entry can invert only ties.
    # The sorted profiles below therefore cover all possibilities.
    pred = {r: [t for t in product(*(set((i, i-1))-{m,-1} for i in r))
                if t[0] <= t[1] <= t[2]] for r in three}
    cuts = {p: [(d, r, c, symmetric((d-1,*r))) for d, r, c in splits(p)]
            for p in four}
    reduced = [r for r in three if r[-1] < m]
    diagonal = [(u, u, u) for u in range(m)]
    events = {d:{r:terms(n, q, d, r) for r in reduced} for d in range(1, m+1)}
    den = 2*fall(n-4, 8)
    for _ in range(steps):
        h = [{} for d in range(m+1)]
        gain = [{} for d in range(m+1)]
        # Use the preceding weights to propose a decreasing h.
        for d in range(1, m+1):
            values = h[d]
            for r in three:
                z = top*(w[symmetric((d-1,*r))]-w[symmetric((d,*r))])//bottom
                if d > 1:
                    z = min(z, h[d-1][r])
                for s in down[r]:
                    z = min(z, values[s])
                if z < 0:
                    raise ValueError('negative slope')
                values[r] = z
            ev = events[d]
            curves = [curve((ev[r][0][j], values[(r[0]+1,)*3]*ev[r][1][j])
                            for r in diagonal) for j in range(3)]
            g0, g1, g2 = (c[1] for c in curves)
            fq = {r:sum(fn(s) for s,(fn, star) in zip(ev[r][0], curves))
                  for r in reduced}
            gain_d = gain[d]
            for p in three:
                x = values[p]
                best = None
                for r in pred[p]:
                    u, v, z = ev[r][1]
                    y = fq[r] - g0(x*u) - g1(x*v) - g2(x*z)
                    if best is None or y < best:
                        best = y
                gain_d[p] = best
        # Enforce both inequalities of the residual packing lemma.
        # Every one-step predecessor is lexicographically earlier.
        w = {}
        for profile in four:
            extra = 0
            limit = K
            for d, r, count, previous in cuts[profile]:
                extra += d*count*gain[d][r]
                limit = min(limit, w[previous]-h[d][r])
            w[profile] = min(limit,(den*K+extra)*base//(divisors[profile]*den))
            if w[profile] < 0:
                raise ValueError('negative weight')
    return w
