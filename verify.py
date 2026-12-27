#!/usr/bin/env python3
"""Exact checks for the two degree ranges of the graph packing theorem.

Run OMP_NUM_THREADS=1 python3 verify.py with assertions enabled (Python 3.8+).
Only the standard library is used. The sampling in the first group uses a
fixed seed. All inequalities and distributions are tested in exact arithmetic.
See the manuscript and README for the limits of the checks.
"""
import os
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random

if not __debug__:
    raise SystemExit("Enable assertions to run these checks.")
os.environ["OMP_NUM_THREADS"] = "1"


# Large degree bounds. The paired blocks and the two different boundary loads
# are described in Section 9.
large_counts = Counter()
rng = Random(4801317)
pop = getattr(int, "bit_count", lru_cache(50000)(lambda n: bin(n).count("1")))


def bits(z):
    while z:
        lo = z & -z
        yield lo.bit_length() - 1
        z -= lo


def check_bounds(P, d):
    a = P - 1
    assert d % 2 == 0 and 0 < d and d + 1 < P // 2
    low = Fraction(2*d*(P-1-2*d), a*a)
    up = Fraction(a*(a-1)-(a-d)*(a-d-1)+P*d, a*a)
    assert 0 < low <= up <= Fraction(4*d, P)
    return low, up


@lru_cache(None)
def paired(P, d):
    low, up = check_bounds(P, d)
    G = [0]*(2*P)
    for i in range(P):
        for h in (0, P):
            G[i+h] = ((1 << P)-1) << h
            for j in range(-d//2, d//2+1):
                G[i+h] ^= 1 << (h+(i+j) % P)
    for i in range(P):
        for j in range(2, d+2):
            k = P+(i+j) % P
            G[i] |= 1 << k
            G[k] |= 1 << i
    mask = (1 << P)-1
    for x, e in enumerate(G):
        assert not ((e >> x) & 1)
        assert pop(e) == P-1
        assert pop(e & (mask if x >= P else mask << P)) == d
        for y in bits(e & (mask if x >= P else mask << P)):
            assert G[y] >> x & 1
            assert (y-x) % P not in (0, 1, P-1)
    # Within each half, translation by one is an automorphism. Check all
    # vertices on small instances, and both orbits for bigger ones.
    for x in range(P):
        for h in (0, P):
            a, b = G[x+h], G[(x+1) % P+h]
            shift = lambda w: ((w << 1) & mask) | (w >> (P-1))
            assert (shift(a & mask) | shift(a >> P) << P) == b
    vals = set()
    for x in (range(2*P) if P <= 256 else (0, P)):
        q2 = sum(pop(G[x] & G[y]) for y in bits(G[x]))
        excess = Fraction((P-1)*(P-2)-q2, (P-1)**2)
        assert low <= excess <= up
        assert excess+Fraction(1, P-1) >= Fraction(d, 4*P)
        vals.add(excess)
        large_counts["rooted pair checks"] += 1
    assert len(vals) == 1
    large_counts["cyclic block graphs"] += 1
    return tuple(G), vals.pop()


def brute_obstruction(P, d):
    G, _ = paired(P, d)
    good = []
    for k in range(1, P+1):
        for chosen in combinations(range(2*P), k):
            U = sum(1 << v for v in chosen)
            loss = max(pop(G[x] & ~U) for x in chosen)
            assert loss >= d
            if loss == d:
                good.append(U)
            large_counts["part subsets"] += 1
    assert (1 << P)-1 in good and ((1 << P)-1) << P in good


def profile(lines, size, pairs, leftover):
    # None denotes a full clique of its available length, False an isolate line.
    out = []
    for d in pairs:
        graph, _ = paired(size, d)
        i = len(out)
        out.extend(((i, graph, 0), (i, graph, size)))
    assert len(out) <= lines-2
    out.append(None)
    out += [None if leftover == "cliques" else False]*(lines-len(out))
    return out


def exact_grid(P, Q, reds, blues, leftover):
    rows = profile(Q, P, reds, "cliques")
    cols = profile(P, Q, blues, leftover)
    n = P*Q-1

    def neighbors(profile_, line, x, size):
        spec = profile_[line]
        if spec is None:
            length = size-int(line == len(profile_)-1)
            return [(line, ((1 << length)-1) ^ (1 << x))]
        if not spec:
            return []
        first, graph, offset = spec
        mask = graph[x+offset]
        return [(first, mask & ((1 << size)-1)), (first+1, mask >> size)]

    wa = wb = Fraction(0)
    for lines, size, data, side in ((Q, P, rows, 0), (P, Q, cols, 1)):
        w = Fraction(0)
        for i, part in enumerate(data):
            length = size-int(i == lines-1)
            if part is None:
                w += length*(1-Fraction((length-1)*(length-2), (size-1)**2))
            elif part is False:
                w += length
            else:
                g, off = part[1:]
                w += length*(1-Fraction(sum(pop(g[off] & g[u]) for u in bits(g[off])), (size-1)**2))
        if not side:
            wa = w/n
        else:
            wb = w/n
    # A common edge would need a change of at most one in both
    # coordinates. Test every actual vertex and all such destinations.
    maxA = maxB = visited = 0
    for i in range(Q):
        for j in range(P-int(i == Q-1)):
            ca = neighbors(rows, i, j, P)
            cb = neighbors(cols, j, i, Q)
            for ri, ma in ca:
                assert 0 <= ri < Q and ma >> (P-int(ri == Q-1)) == 0
                for cj, mb in cb:
                    assert 0 <= cj < P and mb >> (Q-int(cj == P-1)) == 0
                    assert not (ma >> cj & mb >> ri & 1)
            maxA = max(maxA, sum(pop(v) for _, v in ca))
            maxB = max(maxB, sum(pop(v) for _, v in cb))
            visited += 1
    assert visited == n and maxA == P-1 and maxB == Q-1
    if leftover == "isolates":
        assert wb >= Fraction(n-(2*len(blues)+1)*Q, n)
    assert wa >= Fraction(1, P-1) and wb >= Fraction(1, Q-1)
    large_counts["identity packing vertices"] += visited
    large_counts["identity packings"] += 1
    return wa, wb


def dyadics():
    for P in (10, 12, 16, 32, 64, 128, 256, 512, 1024):
        for d in range(2, min(P//2-1, max(4, P//16+1)), 2):
            paired(P, d)
    brute_obstruction(10, 2)
    rho = Fraction(1, 10**12)
    for m in range(4, 101):
        P = 1 << (2*m)
        n = P*P-1
        used, lower, upper = 0, Fraction(0), Fraction(0)
        ds = []
        for r in range(4, m+1):
            k, d = 1 << r, P >> r
            lo, hi = check_bounds(P, d)
            used += 2*k
            lower += 2*k*lo
            upper += 2*k*hi
            if m <= 5:
                ds += [d]*k
            large_counts["symbolic dyadic levels"] += 1
        assert used == (1 << (m+2))-32 < P-1
        assert 2*(m-3) <= lower <= upper <= 8*(m-3)
        short_excess = Fraction(2*(P-2), (P-1)**2)
        assert Fraction(1, P-1)+(upper*P+short_excess*(P-1))/n <= Fraction(10*m, P)
        assert n-(used+1)*P > 0
        if m <= 5:
            w, w2 = exact_grid(P, P, ds, ds, "cliques")
            assert w == w2
            assert lower <= (w-Fraction(1, P-1))*n/P <= upper+1
            w, w2 = exact_grid(P, P, [], ds, "isolates")
            assert w <= Fraction(2, P) and w2 > w
        for density in (rho, Fraction(1, 2), Fraction(1, 64), Fraction(1, 1000), Fraction(1, 2**70)):
            if Fraction(1, 1 << m) > density/32:
                continue
            r = next(j for j in range(4, m+1)
                     if density/32 <= Fraction(1, 1 << j) <= density/16)
            d, ep = P >> r, density/100
            assert Fraction(1, P-1) + Fraction(4*d, P) < density
            assert d > ep*P and 2*(P-d-ep*P) > (1+ep)*P
            assert 2*(P-2*d) > (1+ep)*P
            # The macroscopic mixed variant uses P/4 disjoint pairs.
            assert 2*(P//4) <= P-2 and n-(P//2+1)*P > n//3
            for eta in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
                # Both monotone bounds on the k<=3P/4 range reduce to endpoints.
                for k in (eta*P/3, Fraction(3*P, 4)):
                    assert k*(P-k-d) >= eta*P*P/16
                assert d*(Fraction(3*P, 2)-(1+ep)*P) >= d*P/3 > ep*P*P
            large_counts["gap and cut certificates"] += 1
        # exact arithmetic at a strict gap level for the prescribed rho
        if m >= 45:
            d = P >> 44
            assert rho/32 <= Fraction(d, P) <= rho/16
            assert 2*d*(P-1-2*d) > 0
            assert Fraction(d, P) > rho/100 and Fraction(4*d, P)+Fraction(1, P-1) < rho
    for P, Q in product((32, 64, 128, 256), repeat=2):
        a = [P//16]*(Q//4)
        b = [Q//16]*(P//4)
        exact_grid(P, Q, a, b, "cliques")
        wa, wb = exact_grid(P, Q, [], b, "isolates")
        assert wa < Fraction(1, 8) and wb > Fraction(1, 3)
        wa2, wb2 = exact_grid(P, Q, [P//16], b, "isolates")
        assert wa2 >= wa and wb2 == wb
        # Two intact halves have only intercolumn weight d/Q.
        # Keeping one half puts exactly that weight on each outside member.
        for d in sorted(set(b)):
            g, _ = paired(Q, d)
            cut = sum(pop(g[i] >> Q) for i in range(Q))
            loads = [Fraction(pop(g[j] & ((1 << Q)-1)), Q) for j in range(Q, 2*Q)]
            assert Fraction(cut, Q*Q) == Fraction(d, Q) == sum(loads)/Q
            assert min(loads) == max(loads) == Fraction(d, Q)
            assert all(pop(g[j] >> Q) == Q-1-d for j in range(Q, 2*Q))
            large_counts["split boundary checks"] += 1


def stationary(blocks):
    # Solve sum_{v:x in E_v} p_v = D p_x on one closed communicating class.
    n = len(blocks)
    D = pop(blocks[0])
    assert all(pop(w) == D for w in blocks)
    reach = list(blocks)
    for x in range(n):
        for j in range(n):
            if reach[j] >> x & 1:
                reach[j] |= reach[x]
    C = list(bits(min(reach, key=pop)))
    k = len(C)
    rows = [[Fraction(int(bool(blocks[y] & (1 << x)))-D*int(y == x))
             for y in C]+[Fraction(0)] for x in C[:-1]]
    rows.append([Fraction(1)]*(k+1))
    for i in range(k):
        j = next(j for j in range(i, k) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        f = rows[i][i]
        rows[i] = [x/f for x in rows[i]]
        for j in range(k):
            if i != j and rows[j][i]:
                a = rows[j][i]
                rows[j] = [x-a*y for x, y in zip(rows[j], rows[i])]
    p = [Fraction(0)]*n
    for v, row in zip(C, rows):
        p[v] = row[-1]
    assert sum(p) == 1 and min(p) >= 0 and D*max(p) <= 1
    for x in range(n):
        assert D*p[x] == sum(p[v] for v in range(n) if blocks[v] >> x & 1)
    weights = [Fraction((7*x+1) % 11, 11) for x in range(n)]
    chosen = sum(p[x]*weights[x] for x in range(n))
    deleted = sum(p[x]*sum(weights[v] for v in bits(blocks[x])) for x in range(n))
    assert chosen*D == deleted
    large_counts["stationary deletion kernels"] += 1
    return p


def local_checks():
    for n in range(1, 7):
        edges = list(combinations(range(n), 2))
        for word in range(1 << len(edges)):
            G = [0]*n
            for i in bits(word):
                x, y = edges[i]
                G[x] |= 1 << y
                G[y] |= 1 << x
            D = 1+max(map(pop, G))
            for v, mask in enumerate(G):
                P = max(D, 4)
                U = mask | (1 << v)
                missing = sum(P-pop((G[x] | (1 << x)) & U) for x in bits(U))
                numerator = (P-1)*(P-2)-sum(pop(G[x] & mask) for x in bits(mask))
                cut = sum(pop(G[x] & ~U) for x in bits(U))
                assert missing == numerator-(P-3)*(P-pop(U)) >= cut
                outside = [x for x in bits(mask) if 3*pop((G[x] | 1 << x) & U) < 2*P]
                w = Fraction(numerator+P-1, (P-1)**2)
                assert w >= Fraction(len(outside), 4*P)
                if n >= 3:
                    rest = [i for i in range(n) if i != v]
                    ordered = sum(1 for i in rest for j in rest
                                  if i != j and (G[i] & G[j]) >> v & 1 and not G[i] >> j & 1)
                    assert ordered == pop(mask)*(pop(mask)-1)-sum(pop(G[x] & mask) for x in bits(mask))
                large_counts["closed neighborhood identities"] += 1
            if n <= 5:
                for bound in range(D, n+1):
                    blocks = []
                    for v, m in enumerate(G):
                        z = m | (1 << v)
                        for x in range(n):
                            if pop(z) < bound:
                                z |= 1 << x
                        blocks.append(z)
                    stationary(blocks)


def verify_quota():
    # Unsigned and signed forms of the mixed identities, including
    # holes meeting doubles and both endpoints of a temporary pair.
    for _ in range(4000):
        P, Q = rng.randint(10, 38), rng.randint(10, 38)
        k = rng.randint(2, P)
        q, p = P-k, Q-rng.randint(-1, 2)
        ell = Q-p
        rows = [rng.randint(-1, 1) for i in range(p)]
        columns = [rng.randint(-2, 2) for j in range(q)]
        D = rng.choice([-1, 0, 1, 2, 3])
        n = P*Q+D
        dx = [max(0, -v) for v in rows]
        xx = [max(0, v) for v in rows]
        fy = [max(0, -v) for v in columns]
        yy = [max(0, v) for v in columns]
        R = n-sum(P+r for r in rows)
        S = n-sum(Q+c for c in columns)
        if R < 0 or S < 0:
            continue
        total = R+sum(xx)
        h = [total//P+int(i < total % P) for i in range(P)]
        assert all(z >= ell for z in h[:q])
        ctemp = sum(h[q:])
        pairs = [1]*sum(xx)+[0]*R
        rng.shuffle(pairs)
        B = sum(pairs[:ctemp])
        t = [0]*p
        for i in rng.sample([i for i, x in enumerate(xx) if x], B):
            t[i] = 1
        if S < ctemp+B:
            continue
        z = [fy[j]+h[j]-ell for j in range(q)]
        holes = set()
        cursor = 0
        for j, num in enumerate(z):
            assert 0 <= num <= p
            for _ in range(num):
                holes.add((cursor, j))
                cursor = (cursor+1) % p
        assert len(holes) == sum(z)
        e = [sum((i, j) in holes for j in range(q)) for i in range(p)]
        assert max(e)-min(e) <= 1
        g = [k+e[i]-dx[i]-t[i] for i in range(p)]
        assert min(g) >= 0 and sum(g) == S-(ctemp+B)+sum(yy)
        for i in range(p):
            assert q-e[i]+xx[i]-t[i]+g[i] == P+rows[i]-2*t[i]
        for j in range(q):
            assert p-z[j]+yy[j]+h[j] == Q+columns[j]
        large_counts["mixed margin profiles"] += 1
    for N in range(16, 404, 4):
        d = 9*N//4
        assert (d-1)//N == 2
        assert -1+3*3-3*2-3*2 == -4
        large_counts["negative cut controls"] += 1


def saving_checks():
    # If a pair's two nonadjacent endpoints see the same allowed proposal
    # with no third copy, any spoiled pair needs its own distinct witness.
    for colors in product(range(3), repeat=6):
        U = list(range(4))
        G = [{4}, {3, 5}, {4, 5}, {1}, {0, 2}, {1, 2}]
        hits = {c: [v for v in U if colors[v] == c] for c in range(3)}
        good_pairs = [(v[0], v[1]) for v in hits.values()
                      if len(v) == 2 and v[1] not in G[v[0]]]
        endpoints = {x for pair in good_pairs for x in pair}
        used = set()
        for i, j in good_pairs:
            witnesses = [x for x in G[i] | G[j] if colors[x] == colors[i]]
            if witnesses:
                x = witnesses[0]
                assert x not in endpoints | used
                used.add(x)
        large_counts["proposal profiles"] += 1
    for m in range(2, 14):
        for z in range(1, m):
            # change the available set by one color, check the smoothed coupling
            for k in range(1, m+1):
                def prob(n, i):
                    return (Fraction(i < n, max(k, n)) + Fraction(max(0, k-n), m*k))
                tv = sum(abs(prob(z, i)-prob(z+1, i)) for i in range(m))/2
                assert tv <= Fraction(1, k)
                large_counts["coupling distances"] += 1


def exponents():
    # Strict exponent comparisons, in the t -> 0 direction.
    a, b, tau, theta, sigma = Fraction(1, 2000), Fraction(1, 10000), Fraction(1, 200), Fraction(1, 50), Fraction(1, 20000)
    assert a > b > sigma > 0 and theta-tau > a
    assert Fraction(1, 10) - sigma > a and Fraction(1, 10) > 3*a
    assert Fraction(1, 5)-sigma > a
    power, K = 10**5, 10**10
    assert K*Fraction(9, 10)-2*theta > power*2000
    assert power*K/2 > power*2000+theta
    assert power*K/100 > power*2000+theta
    assert power/1000 > 2+2*5
    assert Fraction(1, 4) > Fraction(1, 10)
    assert Fraction(1, 10) > Fraction(1, 50)
    assert 40 > 5+2+1 and 100 > 40*2+6*2
    assert 9900 > 150 and 10000 > 9900
    large_counts["exponent systems"] += 1


def stationary_paths():
    # Sum over every path, allowing deliberately asymmetric padding.
    # With D | n there is no short last block. The rule must give
    # independent transversals with exact uniform inclusion probability.
    for n, D in ((6, 2), (6, 3), (9, 3), (12, 4)):
        for rep in range(8):
            adj = [0]*n
            edges = list(combinations(range(n), 2))
            rng.shuffle(edges)
            for i, j in edges:
                if max(pop(adj[i]), pop(adj[j])) < D-1 and rng.randrange(5):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
            order = []
            for i in range(n):
                seq = list(range(n))
                rng.shuffle(seq)
                order.append(seq)

            @lru_cache(None)
            def law(remaining):
                if not remaining:
                    return {0: Fraction(1)}
                ids = list(bits(remaining))
                blocks, orig = [], []
                for v in ids:
                    block = (adj[v] | 1 << v) & remaining
                    for x in order[v]:
                        if pop(block) == D:
                            break
                        block |= remaining & (1 << x)
                    assert pop(block) == D
                    orig.append(block)
                    blocks.append(sum(1 << k for k, x in enumerate(ids) if block >> x & 1))
                distribution = Counter()
                for j, prob in enumerate(stationary(blocks)):
                    if not prob:
                        continue
                    for choices, weight in law(remaining ^ orig[j]).items():
                        assert not (choices & orig[j])
                        distribution[choices | (1 << ids[j])] += prob*weight
                assert sum(distribution.values()) == 1
                for v in ids:
                    assert sum(w for c, w in distribution.items() if c >> v & 1) == Fraction(1, D)
                return distribution

            result = law((1 << n)-1)
            for group in result:
                assert D*pop(group) == n
                assert all(not (group & adj[i]) for i in bits(group))
                large_counts["independent deletion outcomes"] += 1
            large_counts["full deletion laws"] += 1
            law.cache_clear()


def signed_transfers():
    # M < -1. The Gale–Ryser inequalities test every cut by sorted prefixes.
    for P, Q in ((47, 73), (89, 151), (433, 113), (83, 677)):
        for K_, ell, slack in product((1, 2, 3), (1, 2, 3, 4, 5), (-1, 0, 1)):
            c0 = K_*ell-slack
            if c0 < 2:
                continue
            q, p = P+K_, Q-ell
            for noise in range(4):
                # Concentrate deficiency while allowing unit transfers at ell<=2.
                need = K_*p+c0+noise
                cap = max((need+q-1)//q, min(Q//8, 3*ell+noise))
                f = [max(0, min(cap, need-j*cap)) for j in range(q)]
                assert sum(f) == need and max(f) < Q//4
                r = []
                rest = c0
                for val in f:
                    take = min(rest, val, 1 if ell <= 2 else ell)
                    r.append(take)
                    rest -= take
                assert not rest and sum(r) == c0
                if max(r) > 1:
                    large_counts["repeated transfer profiles"] += 1
                if ell <= 2:
                    assert max(r) == 1
                fs = [v-u for v, u in zip(f, r)]
                di = [(i*7+noise) % 4 for i in range(p)]
                def balanced(total, m):
                    return [total//m+int(i >= m-total % m) for i in range(m)]
                b = balanced(sum(di), q)
                a = balanced(sum(fs), p)
                h = [ell-v+x for v, x in zip(r, b)]
                g = [x-K_ for x in a]
                assert min(h) >= 0 and min(g) >= 0
                assert sum(h) == ell*P+slack+sum(di)
                assert sum(g) == -K_*Q+slack+sum(f)
                z = [v+x for v, x in zip(fs, b)]
                e = [v+x for v, x in zip(di, a)]
                assert all(z[j] == f[j]+h[j]-ell for j in range(q))
                assert all(e[i] == di[i]+g[i]+K_ for i in range(p))
                assert sum(z) == sum(e)
                prefix = 0
                for size, val in enumerate(sorted(e, reverse=True), 1):
                    prefix += val
                    if size < max(z):
                        assert prefix <= sum(min(size, x) for x in z)
                    else:
                        assert prefix <= sum(z)
                large_counts["signed transfer profiles"] += 1


def all_scale_inequalities():
    """Polynomial certificates on d >= 2, P >= 16d, both integral.

    All polynomials below have degree at most three in each variable.
    Expand on the nonnegative quadrant x=d-2, y=P-16d in the binomial
    basis. Nonnegative mixed forward differences at the origin, with a
    positive constant coefficient, prove strict positivity everywhere.
    """
    def strictly_positive(bivariate):
        rows = []
        for x in range(5):
            d = x+2
            rows.append([bivariate(16*d+y, d) for y in range(5)])

        def forward(seq):
            out = []
            while seq:
                out.append(seq[0])
                seq = [a-b for a, b in zip(seq[1:], seq)]
            assert out[-1] == 0
            return out
        coeffs = [forward(seq) for seq in zip(*(forward(seq) for seq in rows))]
        assert coeffs[0][0] > 0 and min(map(min, coeffs)) >= 0
        large_counts["uniform polynomial certificates"] += 1
    # Normalize d/P <= E <= 4d/P and check the order of the two bounds.
    def upper(P, d):
        return (P-1)*(P-2)-(P-1-d)*(P-2-d)+P*d
    strictly_positive(lambda P, d: 2*P*(P-1-2*d)-(P-1)**2)
    strictly_positive(lambda P, d: upper(P, d)-2*d*(P-1-2*d))
    strictly_positive(lambda P, d: 4*d*(P-1)**2-P*upper(P, d))
    # 16 d/P <= rho <= 32 d/P implies ep*P <= (8/25)d.
    strictly_positive(lambda P, d: 12*d*(P-1)-P)
    strictly_positive(lambda P, d: 25*P-74*d)
    strictly_positive(lambda P, d: 25*P-108*d)
    strictly_positive(lambda P, d: 25*P-48*d)
    # Outgoing half cut k(P-k-d) at the two endpoints of the range,
    # using eta <= 1 (divide the lower endpoint bound by eta).
    strictly_positive(lambda P, d: 16*(2*P-3*d)-9*P)
    strictly_positive(lambda P, d: 3*(P-4*d)-P)
    assert Fraction(1, 3) > Fraction(8, 25)
    # The crossing offsets stay away from cyclic distances zero and one.
    strictly_positive(lambda P, d: P-2*d-2)
    # P=2^(2m). Put z=2^m >= 16, number of paired lines is 4z-32.
    assert 16**2-1-(4*16-32) > 0 and 2*16-4 > 0


# One fixed degree bound, including the matching endpoint.
fixed_counts = Counter()


def masks(x):
    while x:
        t = x & -x
        yield t.bit_length() - 1
        x -= t


def check_embedding(g, forbidden, image):
    n = len(g)
    assert len(forbidden) == n and sorted(image) == list(range(n))
    for i, nbrs in enumerate(g):
        assert not (nbrs >> i) & 1
        for j in masks(nbrs):
            assert g[j] & (1 << i)
            assert not (forbidden[image[i]] >> image[j]) & 1
    fixed_counts["images checked"] += n


def find_embedding(g, forbidden):
    n = len(g)
    order = sorted(range(n), key=lambda v: -bin(g[v]).count("1"))
    f = [-1] * n
    earlier = [[] for _ in g]
    for i, v in enumerate(order):
        earlier[v] = [u for u in order[:i] if g[v] >> u & 1]

    def search(i, unused):
        if i == n:
            return True
        x = order[i]
        options = unused
        for u in earlier[x]:
            options &= ~forbidden[f[u]]
        for y in masks(options):
            f[x] = y
            if search(i + 1, unused ^ (1 << y)):
                return True
        return False

    assert search(0, (1 << n)-1)
    check_embedding(g, forbidden, f)


def saturated(n, bound):
    """Cover all edge-maximal labelled graphs up to relabelling, with repeats.
    Deficient vertices form a clique. List these first in degree order.
    At a row, any unseen vertices are indistinguishable in the exposed edges.
    Name its new neighbors consecutively. Start a fresh component when needed.
    """
    for k in range(min(bound, n) + 1):
        for small in combinations_with_replacement(range(k-1, bound), k):
            deg = small + (bound,) * (n-k)
            if sum(deg) % 2:
                continue
            adj = [((1 << k)-1) ^ (1 << i) for i in range(k)] + [0]*(n-k)
            left = [d - (k-1 if i < k else 0) for i, d in enumerate(deg)]

            weight = factorial(n)//factorial(n-k)
            for mult in Counter(small).values():
                weight //= factorial(mult)

            def visit(i, seen, mult):
                if i == n:
                    assert not any(left)
                    yield tuple(adj), mult
                    return
                seen = max(i+1, seen)
                t = left[i]
                if not t:
                    yield from visit(i+1, seen, mult)
                    return
                old = [j for j in range(max(i+1, k), seen) if left[j]]
                for b in range(max(0, t-(n-seen)), min(t, len(old))+1):
                    stop = seen + t-b
                    for s in combinations(old, b):
                        selected = s + tuple(range(seen, stop))
                        left[i] = 0
                        for j in selected:
                            left[j] -= 1
                            adj[i] |= 1 << j
                            adj[j] |= 1 << i
                        yield from visit(i+1, stop, mult*comb(n-seen, stop-seen))
                        for j in selected:
                            left[j] += 1
                            adj[i] ^= 1 << j
                            adj[j] ^= 1 << i
                        left[i] = t
            yield from visit(0, k, weight)


@lru_cache(maxsize=None)
def degree_count(special, rest):
    """Labeled residual degree count. No more special-special edges allowed."""
    if special:
        d, tail, other = special[0], special[1:], rest
    elif rest:
        d, tail, other = rest[0], (), rest[1:]
    else:
        return 1
    total = 0
    for chosen in combinations([i for i, t in enumerate(other) if t], d):
        new = list(other)
        for i in chosen:
            new[i] -= 1
        total += degree_count(tail, tuple(sorted(new)))
    return total


def labelled_total(n, b):
    total = 0
    for k in range(b+1):
        for degs in product(range(k-1, b), repeat=k):
            res = tuple(x-k+1 for x in degs)
            total += comb(n, k)*degree_count(res, (b,)*(n-k))
    return total


def instances(n, b):
    total = 0
    for g, mult in saturated(n, b):
        assert max(bin(z).count("1") for z in g) <= b
        deficit = [i for i in range(n) if bin(g[i]).count("1") < b]
        assert all(g[i] >> j & 1 for i, j in combinations(deficit, 2))
        total += mult
        yield g
    assert total > 0 and total == labelled_total(n, b)
    fixed_counts["labeled saturated totals cross-checked"] += 1


def component_signature(g):
    # For maximum degree at most two each component is a cycle or path.
    assert all(bin(m).count("1") <= 2 for m in g)
    unseen = set(range(len(g)))
    sig = []
    while unseen:
        stack = [unseen.pop()]
        v, twice = 0, 0
        while stack:
            i = stack.pop()
            v += 1
            twice += bin(g[i]).count("1")
            for j in masks(g[i]):
                if j in unseen:
                    unseen.remove(j)
                    stack.append(j)
        sig.append((v, twice))
    return tuple(sorted(sig))


def small_graphs():
    # Every graph can be augmented to a saturated graph for the same bound.
    for a, b, orders in [(1, 1, range(3, 11)), (1, 2, range(5, 11)),
                          (1, 3, range(7, 11)), (1, 4, (9, 10)),
                          (2, 2, range(8, 16)), (2, 3, (11, 12))]:
        for n in orders:
            assert (a+1)*(b+1) <= n+1
            left = {component_signature(g): g for g in instances(n, a)}
            for h in instances(n, b):
                for g in left.values():
                    find_embedding(g, h)
                    fixed_counts["saturated pairs %d x %d" % (a, b)] += 1


def class_patterns(r, h, s, k):
    """Offsets are sorted within each size group, modulo part permutations."""
    q = r-k
    for long_y in range(max(0, s-q), min(max(0, s), k)+1):
        if k == 2 and long_y != int(s > 0):
            continue
        short_x = int(s < 0 and k == 0)
        long_x = max(0, s)-long_y
        ordinary = q-long_x-short_x
        if ordinary < 0:
            continue
        ax = (h-1,)*short_x + (h,)*ordinary + (h+1,)*long_x
        short_y = int(s < 0 and k > 0)
        ay = (h-1,)*short_y + (h,)*(k-long_y-short_y) + (h+1,)*long_y
        assert len(ax) == q and len(ay) == k
        groups = [combinations_with_replacement(range(-2, 0), short_x)]
        groups += [combinations_with_replacement(range(-2, 3), j)
                   for j in (ordinary, long_x)]
        for first, middle, last in product(*groups):
            off = first+middle+last
            if k == 0 and sum(off) > s:
                continue
            yield ax, ay, off


def extremal_graph(P, r, h, s, ax, ay, off):
    """Construct a packing in the extremal model, including an odd cut.
    X has all cross edges. Internally an oversized X has a complete bipartite
    graph with one side exactly the excess over P. At k=2 keep the two Y
    cliques and add just a cyclic band of bridges to respect the degree bound.
    """
    k, q, K = len(ay), len(ax), P-h
    n = r*P+s
    B, G = [0]*n, [0]*n

    def join(g, a, b):
        assert a != b
        g[a] |= 1 << b
        g[b] |= 1 << a

    def forbid_clique(vertices):
        mask = sum(1 << x for x in vertices)
        for x in vertices:
            B[x] |= mask ^ (1 << x)

    rest, doubles, omissions = [], [], []
    base = 0
    for i, (a, diff) in enumerate(zip(ax, off)):
        num = P+diff
        z = max(0, diff)
        first = list(range(base, base+z))
        second = list(range(base+z, base+num))
        forbid_clique(first)
        forbid_clique(second)
        e = max(0, num-K-a)
        assert 0 <= e <= len(first) and e <= len(second)
        doubles.extend((i, first[j], second[j]) for j in range(e))
        omissions.extend([i]*max(0, K+a-num))
        rest.append(first[e:]+second[e:])
        base += num

    e, l, u = len(doubles), len(omissions), sum(ay)
    y = list(range(base, n))
    assert len(y) == k*K+u-e+l
    yr = [[] for _ in range(K)]
    fy = []
    if k == 0:
        assert len(y)+e == l
        for i, v in enumerate(y):
            yr[i+e] = [v]
    elif k == 2:
        cut = len(y)//2
        if not e+l and not u % 2 and cut % 2 == 0:
            cut -= 1
        A, D = y[:cut], y[cut:]
        p, z = len(A), len(D)
        width = max(0, max(p, z)+1-P)
        # Here p <= z. A vertex on the p-side sees at least width neighbors.
        # The width predecessor indices of a z-side vertex are distinct mod z.
        # Passing from [0,z) to residues mod p loses at most z-p distinct values.
        assert width < min(p, z)
        across = [0]*p
        for i in range(max(p, z)):
            for t in range(width):
                across[i % p] |= 1 << D[(i+t) % z]
        assert p <= z
        assert all(bin(row).count("1") >= width for row in across)
        assert all(sum((row >> v) & 1 for row in across) >= max(0, width-(z-p))
                   for v in D)
        for i, x in enumerate(A):
            for v in D:
                if not (across[i] >> v & 1):
                    join(B, x, v)
        sizes = [1]*e+[3]*l+[u]
        side = [A]*(len(sizes))
        j = next((j for j, size in enumerate(sizes) if size % 2), None)
        bridge = []
        if (len(A)-sum(sizes)) % 2:
            if j is None:
                assert s == 0 and width > 0 and len(y) == 2*P
                bridge = [A.pop(0), D.pop(0)]
                fixed_counts["forced bridges used"] += 1
            else:
                side[j] = D
                fixed_counts["odd objects shifted"] += 1
        for i, (size, where) in enumerate(zip(sizes, side)):
            block = [where.pop() for _ in range(size)]
            if i < e+l:
                yr[i] = block
            else:
                fy = block
        assert len(A) % 2 == len(D) % 2 == 0
        remain = bridge+A+D
        assert len(remain) == 2*(K-e-l)
        for i in range(e+l, K):
            yr[i] = [remain.pop(), remain.pop()]
        fixed_counts["two residual cliques"] += 1
    else:
        fy = [y.pop() for _ in range(u)]
        for i in range(K):
            size = k-(i < e)+(e <= i < e+l)
            yr[i] = [y.pop() for _ in range(size)]
        assert not y

    image = []
    for i in range(K):
        row = list(yr[i])
        omit = i if k == 0 else i-e
        for j in range(q):
            if i < e and doubles[i][0] == j:
                row += doubles[i][1:]
            elif 0 <= omit < l and omissions[omit] == j:
                continue
            else:
                row.append(rest[j].pop())
        assert len(row) == r
        for x, z in combinations(range(len(image), len(image)+r), 2):
            join(G, x, z)
        image += row
    assert tuple(map(len, rest)) == ax
    colors = rest[:]
    for size in ay:
        colors.append([fy.pop() for _ in range(size)])
    assert not fy
    # Fill F by layers, deleting one edge from every full r-clique.
    while any(colors):
        layer = [col.pop() for col in colors if col]
        for x, z in combinations(range(len(layer)), 2):
            if len(layer) < r or (x, z) != (0, 1):
                join(G, len(image)+x, len(image)+z)
        image += layer
    assert max(bin(m).count("1") for m in G) == r-1
    b = max(bin(m).count("1") for m in B)
    assert b < P and r*(b+1) <= n+1
    fixed_counts["actual product equalities"] += int(r*(b+1) == n+1)
    check_embedding(G, B, image)
    fixed_counts["extremal graph packings"] += 1


def rows():
    seen = set()
    for r in range(3, 9):
        P = 83
        for h, s, k in product(range(3), range(-1, r-1), range(r+1)):
            K = P-h
            f = r*h+s
            if f < 0:
                continue
            for ax, ay, off in class_patterns(r, h, s, k):
                assert min(ax+ay) >= 0 and max(ax+ay)-min(ax+ay) <= 1
                assert sum(ax)+sum(ay) == f
                e, l = 0, 0
                for a, v in zip(ax, off):
                    extra = max(P+v-K-a, 0)
                    omit = max(K+a-P-v, 0)
                    assert extra <= max(0, v) and 2*extra <= P+v
                    assert not extra * omit and K+extra-omit+a == P+v
                    e += extra
                    l += omit
                size = k*P+s-sum(off)
                u = sum(ay)
                assert size == k*K+u-e+l
                if k == 0:
                    assert e+size == l <= K
                else:
                    assert e+l < K
                    assert size-u-e*(k-1)-l*(k+1) == k*(K-e-l)
                if k == 2:
                    assert u == 2*h+(s > 0)-(s < 0)
                    assert (size-u-e-3*l) % 2 == 0
                    if not (e+l or u % 2):
                        assert size == 2*P and s == 0
                    fixed_counts["parity profiles"] += 1
                key = (r, k, s, h == 0, bool(e), bool(l), k == 0 and size > 0)
                if key not in seen:
                    seen.add(key)
                    extremal_graph(P, r, h, s, ax, ay, off)
                fixed_counts["integer profiles"] += 1
    assert fixed_counts["forced bridges used"] and fixed_counts["odd objects shifted"]


def cut_rows(m, s):
    """All patterns of nonedges incident to the first s vertices with at
    most s nonneighbors per vertex, including self. Other pairs do not
    affect the two orders of an induced path or the two first choices.
    """
    missing = [1 << i for i in range(m)]
    free = [s-1]*m

    def generate(i):
        if i == s:
            yield tuple(missing)
            return
        available = [j for j in range(i+1, m) if free[j]]
        for t in range(free[i]+1):
            for js in combinations(available, t):
                for j in js:
                    missing[i] |= 1 << j
                    missing[j] |= 1 << i
                    free[j] -= 1
                yield from generate(i+1)
                for j in js:
                    missing[i] ^= 1 << j
                    missing[j] ^= 1 << i
                    free[j] += 1

    yield from generate(0)


def price_tests():
    # At an exact cut take the natural price order. Relabelling captures
    # all strict orders. These direct tests use zero price noise.
    for r, s in [(3, 2), (3, 3), (4, 2), (5, 2)]:
        m = r*s
        low = (1 << s)-1
        for missing in cut_rows(m, s):
            for L in range(1, s+1):
                hit = [min(L, s-bin(x & low).count("1")) for x in missing]
                # With only y earlier the numerator for x has denominator L^2.
                one = sum(hit[:L])
                two = 0
                for i in range(L):
                    choices = [j for j in range(m) if not (missing[i] >> j & 1)]
                    assert len(choices) >= L
                    two += sum(hit[j] for j in choices[:L])
                # For z', y, x it has denominator L^3.
                assert max(L*one, two)*10000 >= L**3
                if not one:
                    fixed_counts["first order completely blocked"] += 1
                    assert two == L**3
                mass = [sum((x >> j) & 1 for x in missing[:L]) for j in range(m)]
                union = sum(bin(a | b).count("1") for a in missing[:L] for b in missing[:L])
                assert union == sum(2*L*t-t*t for t in mass)
                assert union*r*r <= L*L*m*(2*r-1)
                fixed_counts["induced path and union tests"] += 1

    # Normalize inequalities by cancelling common positive factors.
    # For g, use delta <= 1. Bounds d, ell, rho below are the largest
    # normalized values needed, independent of the regularity recursion.
    for r in range(3, 129):
        order = factorial(4*r)
        g = Fraction(1, 10**8*r**6*order)
        ell = g/100
        rho = ell/1000
        d = rho/(1000*r)
        assert 1-(r-1)*(Fraction(1, r)+6*d) >= Fraction(1, 2*r)
        assert 6*r*d < rho/100 and 6*r*d < Fraction(1, 4*r*r)
        assert Fraction(1, 100)+((rho+6*d)/ell) < Fraction(12, 1000)
        assert Fraction(12, 1000)/Fraction(98, 100) < Fraction(2, 100)
        assert Fraction(99*97, 100**3) > Fraction(1, 10000)
        assert Fraction(1, 4*r*order)*min(Fraction(1, 10000), Fraction(1, 4*r*r)) > 20*g
        assert Fraction(1, 4*r*r) > 20*g and 4*ell+rho < 10*g
        assert 2*ell+rho < Fraction(1, 2*r*r)
        assert 8*ell < (1-rho/10)/r
        assert 2*r**4*3*d**4 < 1 and 1000*r**2*d**4 < rho
        assert 4*d*d+Fraction(11, 10)*d < 5*d
        # Price summation by parts after using range >= 1/m and rho <= 1.
        assert Fraction(1, 2)*(1-Fraction(1, 50)) > Fraction(1, 50)
        for j in range(1, r):
            assert min(1, Fraction(j, r-1))-Fraction(j, r) >= Fraction(1, r*r)
            assert (j-1)*(Fraction(1, r)+6*d)+2*ell < Fraction(j, r)-rho
            if j >= 2:
                f = Fraction(1, r)+6*d
                assert j*f-f*f <= Fraction(j, r)-Fraction(3, 4*r*r)
            fixed_counts["degree and rank cuts"] += 1


def arithmetic():
    for r in range(2, 129):
        for P, s in product((1, 2, 3, 7, 2*r, 10**20+39), range(-1, r-1)):
            n = r*P+s
            a, b = r-1, P-1
            assert divmod(n+1, r) == (P, s+1)
            assert (a+1)*(b+1) <= n+1 < (a+1)*(b+2)
            assert (n == a*b+a+b) == (s == -1)
            if r == 2:
                assert n-P == n//2
            for K in set((0, max(0, n//r-1), n//r)):
                f = n-r*K
                h = P-K
                assert f == h*r+s and h >= int(s < 0)
                floor, rem = divmod(f, r)
                assert (floor, rem) == ((h-1, r-1) if s < 0 else (h, s))
            fixed_counts["floor and remainder cases"] += 1
        # Extremal double edge and two-odd-side lower bounds.
        if r >= 3:
            alpha = Fraction(1, 100*r)
            sigma = alpha/(100*r)
            assert r*sigma < alpha/2 and 2*r*alpha < Fraction(1, 4)
            for k in range(2, r+1):
                assert (k-1)*(Fraction(1, k)+Fraction(6, 100*r*r)) < 1
                fixed_counts["reduced clique bounds"] += 1
    for P in range(1, 200):
        for e in range(1, P+1):
            # With fewer than e matching edges two uncovered vertices exist.
            assert P+e-2*(e-1) >= 2 and 2*e > 2*(e-1)
            fixed_counts["double edge augmentation bounds"] += 1
        for size in range(1, 2*P, 2):
            # Two odd parts, total 2P. Opposite the larger side, count self.
            assert max(size, 2*P-size)+1 > P
            fixed_counts["two-odd-side bridge bounds"] += 1


def fractional_tiling():
    # Verify the worst-rank envelopes for the clique mixture in Appendix C.
    # Test all prefixes via breakpoints. Between these, the count is constant
    # and D/R increases, so it suffices to test just before the next jump.
    for h in range(3, 17):
        for b0 in (Fraction(1, 30), Fraction(1, 300), Fraction(1, 3*10**6*h**6)):
            xi = b0/(1000*h*h)
            p = b0/(8*h)
            for R in (int(100*h/b0)+1, 10**5*b0.denominator+7):
                rank = [1+i*R+(i*R*xi.numerator)//xi.denominator for i in range(h)]
                W = p.denominator
                weight = p.numerator
                assert W > (h-1)*weight
                jumps = Counter()
                for i in range(h):
                    alt = 0
                    if i > 0:
                        alt += 1
                    if i+1 < h:
                        alt += 1
                    jumps[rank[i]] += W-alt*weight
                for i in range(1, h):
                    e = int((i-b0/2)*R)
                    assert e-(i-1)*(1+xi)*R > (1-b0)*R
                    jumps[e] += 2*weight
                total = 0
                for pos in sorted(jumps):
                    assert 1 <= pos <= h*R
                    assert total*R >= (pos-1)*W
                    total += jumps[pos]
                    fixed_counts["fractional clique prefix jumps"] += 1
                assert total == h*W


def integer_repairs():
    # Surpluses and deficits can be connected directly, no center reused.
    for m in range(2, 8):
        for counts0 in product(range(-2, 3), repeat=m):
            if sum(counts0):
                continue
            res = list(counts0)
            used = set()
            for i in range(m):
                for j in range(m):
                    if res[i] <= 0 or res[j] >= 0:
                        continue
                    assert i != j
                    t = min(res[i], -res[j])
                    for b in range(t):
                        assert (i, j, b) not in used and b < 2
                        used.add((i, j, b))
                    res[i] -= t
                    res[j] += t
            assert not any(res)
            fixed_counts["integer transportation plans"] += 1
    # Exact lower envelope for the queue estimate, including a loss between any two
    # intersections. A factor 1/q can only make later losses worse.
    for r in range(3, 11):
        for q in (2, 5, 101):
            start = 10*q**r
            for count in range(r):
                for pos in combinations_with_replacement(range(count+1), 4):
                    x = Fraction(start)
                    for j in range(count+1):
                        x -= pos.count(j)
                        if j < count:
                            x /= q
                    assert x >= Fraction(start, q**r)-4
                    fixed_counts["queue loss orders"] += 1


class Laurent:
    """Rational multiples of integer powers of r. Division by monomials."""
    def __init__(self, data):
        self.coef = data if isinstance(data, dict) else {0: Fraction(data)}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Laurent) else Laurent(x)

    def __add__(self, other):
        out = Counter(self.coef)
        out.update(self.cast(other).coef)
        return Laurent(dict(out))

    __radd__ = __add__

    def __neg__(self):
        return Laurent({i: -x for i, x in self.coef.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = Counter()
        for i, x in self.coef.items():
            for j, y in self.cast(other).coef.items():
                out[i+j] += x*y
        return Laurent(dict(out))

    __rmul__ = __mul__

    def __pow__(self, e):
        assert len(self.coef) == 1
        (i, a), = self.coef.items()
        return Laurent({i*e: Fraction(a)**e})

    def __truediv__(self, other):
        return self * self.cast(other)**(-1)

    def __rtruediv__(self, other):
        return other * self**(-1)


def uniform():
    """Unbounded parameter checks, independent of the finite graph tests."""
    def pos(poly):
        # Multiply by a positive power to clear Laurent denominators.
        # Substitute r = 3 + x and certify nonnegative coefficients for x >= 0.
        terms = Laurent.cast(poly).coef
        out = Counter()
        least = min(0, min(terms))
        for degree, a in terms.items():
            power = degree-least
            for j in range(power+1):
                out[j] += a*comb(power, j)*3**(power-j)
        assert all(x >= 0 for x in out.values()) and out[0] > 0
        fixed_counts["positive Laurent certificates"] += 1

    r = Laurent({1: Fraction(1)})
    C = 10**6*r**6
    x = 1/C   # upper bound on c
    alpha = 1/(100*r)
    sigma = alpha/(100*r)
    # Sparse part losses in units of c^100 P, then compare to c^60 P.
    B = 10*r**2+20*r/alpha+20*r/(alpha*sigma)
    pos(1-B*x**40)
    pos(1-10*r**2*x**20)
    pos(alpha/2-r*sigma-x**40)
    pos(1-4*r*alpha-x**40)
    pos(1-5*x**100/alpha)
    pos(1-2*alpha-2*x**100)
    pos(1/r-6*(r-1)/(100*r**2))
    # Fractional mixture. xi/b0 = 1/(1000 r^2), 1/R <= 2r c^194,
    # b0 >= c. Control the prefix rounding and the independent set gap.
    pos(1/(8*r)-1/(1000*r)-2*r*x**193)
    pos(Fraction(1, 2)-1/(1000*r)-2*r*x**193)
    # c <= beta/C, hence beta >= c. Compare exponents after division
    # by sqrt(P), using sqrt(P) >= c^(-100) and xi >= c/(3000 r^2).
    pos(1-1000*3000**2*r**9*(4*r**2+4)*x**85)
    pos(1-32*(r+2)*x**94)
    pos(1-32*r**4*x**3)
    # For the price parameters, g <= g0, ell = g/100, rho = ell/1000, d = rho/(1000r).
    g0 = 1/(10**8*r**6)
    ell = g0/100
    rho = ell/1000
    d = rho/(1000*r)
    pos(1/(2*r)-6*(r-1)*d)
    pos(1/(4*r**2)-6*r*d)
    pos(1/(2*r**2)-rho-2*ell)
    pos(1-rho/10-8*r*ell)
    pos((10**8*r**5)/40000-20)
    pos((10**8*r**5)/(16*r**2)-20)
    # gamma <= d^4. Divide both sides of the losses by rho or delta
    # before substituting an upper bound on d.
    pos(1-2000*r**2*d**3/(1000*r))
    pos(1-12*r**4*d**3/(1000*r))
    pos(Fraction(12, 1000)-Fraction(1, 100)-Fraction(1, 1000)-6/(10**6*r))
    pos(1-1000*r**2*d**3)
    # tau <= d; log(4r/(theta nu)) <= 4r+2/tau since theta,nu>=tau.
    pos(Fraction(1, 6)-4*r*d**3-2*d**2)
    pos(1-72*r**2*d**2)

    # Multi-affine identities in the formal row counts. Corners determine
    # their coefficients, so the tests cover arbitrary integer magnitudes.
    for k, K, u, e, l, bad in product((0, 1), repeat=6):
        y = k*K+u-e+l
        assigned = u+e*(k-1)+l*(k+1)+bad*k+(K-e-l-bad)*k
        assert assigned == y
        fixed_counts["multiaffine row corners"] += 1
    for P, h, bump, delta in product((0, 1), repeat=4):
        K = P-h
        a = h+bump
        assert P+delta-(K+a) == delta-bump
        fixed_counts["multiaffine row corners"] += 1
    # For k=0, a short class is only placed when its offset is <= -1.
    # For k>=1 all X bumps are >=0. Check each affine ray starting at
    # offset=bump. In the double case 2e<=|X| follows from |X|<=2P.
    for bump in (-1, 0, 1):
        for sign in (-1, 1):
            if bump == -1 and sign > 0:
                continue
            for z in (0, 1):
                offset = bump + sign*z
                e = max(0, sign*z)
                l = max(0, -sign*z)
                assert not e*l and offset == bump+e-l
                if sign > 0:
                    assert offset-e == bump >= 0
                else:
                    assert e == 0

    # Parity classes 0, 1, 2 stand for zero, positive odd, positive even.
    for e, l, s, side in product((0, 1, 2), (0, 1, 2), (-1, 0, 1), (0, 1)):
        sizes = ([1]*e)+([3]*l)+[2+s]
        other = (s-e+l-side) % 2
        if not (e or l or s):
            assert side == other   # use one bridge if both odd
        else:
            assert any((side-sum(sizes)+moved) % 2 == (other-moved) % 2 == 0
                       for moved in [0]+sizes)
        fixed_counts["all parity and availability types"] += 1


def report(title, counters):
    print(title)
    for name, value in sorted(counters.items()):
        print(f"  {name:<44} {value:>12d}")


def main():
    all_scale_inequalities()
    dyadics()
    local_checks()
    verify_quota()
    saving_checks()
    exponents()
    signed_transfers()
    stationary_paths()
    report("Large degree bounds", large_counts)

    uniform()
    arithmetic()
    fractional_tiling()
    price_tests()
    integer_repairs()
    rows()
    small_graphs()
    report("One fixed degree bound", fixed_counts)
    print("PASS. The general packing and existence arguments are analytic.")


if __name__ == "__main__":
    main()
