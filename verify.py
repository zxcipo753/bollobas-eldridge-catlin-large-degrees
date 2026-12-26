#!/usr/bin/env python3
"""Exact finite checks for the large-degree packing argument.

Run OMP_NUM_THREADS=1 python3 -I -B -W error verify.py.
No simulation of an asymptotic lemma is counted as a verification of that lemma.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from random import Random

if not __debug__:
    raise SystemExit("Assertions must be enabled")
counts = Counter()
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
    low = F(2*d*(P-1-2*d), a*a)
    up = F(a*(a-1)-(a-d)*(a-d-1)+P*d, a*a)
    assert 0 < low <= up <= F(4*d, P)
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
        excess = F((P-1)*(P-2)-q2, (P-1)**2)
        assert low <= excess <= up
        assert excess+F(1, P-1) >= F(d, 4*P)
        vals.add(excess)
        counts["rooted pair checks"] += 1
    assert len(vals) == 1
    counts["cyclic block graphs"] += 1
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
            counts["part subsets"] += 1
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

    wa = wb = F(0)
    for lines, size, data, side in ((Q, P, rows, 0), (P, Q, cols, 1)):
        w = F(0)
        for i, part in enumerate(data):
            length = size-int(i == lines-1)
            if part is None:
                w += length*(1-F((length-1)*(length-2), (size-1)**2))
            elif part is False:
                w += length
            else:
                g, off = part[1:]
                w += length*(1-F(sum(pop(g[off] & g[u]) for u in bits(g[off])), (size-1)**2))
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
        assert wb >= F(n-(2*len(blues)+1)*Q, n)
    assert wa >= F(1, P-1) and wb >= F(1, Q-1)
    counts["identity packing vertices"] += visited
    counts["identity packings"] += 1
    return wa, wb


def dyadics():
    for P in (10, 12, 16, 32, 64, 128, 256, 512, 1024):
        for d in range(2, min(P//2-1, max(4, P//16+1)), 2):
            paired(P, d)
    brute_obstruction(10, 2)
    rho = F(1, 10**12)
    for m in range(4, 101):
        P = 1 << (2*m)
        n = P*P-1
        used, lower, upper = 0, F(0), F(0)
        ds = []
        for r in range(4, m+1):
            k, d = 1 << r, P >> r
            lo, hi = check_bounds(P, d)
            used += 2*k
            lower += 2*k*lo
            upper += 2*k*hi
            if m <= 5:
                ds += [d]*k
            counts["symbolic dyadic levels"] += 1
        assert used == (1 << (m+2))-32 < P-1
        assert 2*(m-3) <= lower <= upper <= 8*(m-3)
        short_excess = F(2*(P-2), (P-1)**2)
        assert F(1, P-1)+(upper*P+short_excess*(P-1))/n <= F(10*m, P)
        assert n-(used+1)*P > 0
        if m <= 5:
            w, w2 = exact_grid(P, P, ds, ds, "cliques")
            assert w == w2
            assert lower <= (w-F(1, P-1))*n/P <= upper+1
            w, w2 = exact_grid(P, P, [], ds, "isolates")
            assert w <= F(2, P) and w2 > w
        for density in (rho, F(1, 2), F(1, 64), F(1, 1000), F(1, 2**70)):
            if F(1, 1 << m) > density/32:
                continue
            r = next(j for j in range(4, m+1)
                     if density/32 <= F(1, 1 << j) <= density/16)
            d, ep = P >> r, density/100
            assert F(1, P-1) + F(4*d, P) < density
            assert d > ep*P and 2*(P-d-ep*P) > (1+ep)*P
            assert 2*(P-2*d) > (1+ep)*P
            # The macroscopic mixed variant uses P/4 disjoint pairs.
            assert 2*(P//4) <= P-2 and n-(P//2+1)*P > n//3
            for eta in (F(1, 4), F(1, 2), F(1)):
                # Both monotone bounds on the k<=3P/4 range reduce to endpoints.
                for k in (eta*P/3, F(3*P, 4)):
                    assert k*(P-k-d) >= eta*P*P/16
                assert d*(F(3*P, 2)-(1+ep)*P) >= d*P/3 > ep*P*P
            counts["gap and cut certificates"] += 1
        # exact arithmetic at a strict gap level for the prescribed rho
        if m >= 45:
            d = P >> 44
            assert rho/32 <= F(d, P) <= rho/16
            assert 2*d*(P-1-2*d) > 0
            assert F(d, P) > rho/100 and F(4*d, P)+F(1, P-1) < rho
    for P, Q in product((32, 64, 128, 256), repeat=2):
        a = [P//16]*(Q//4)
        b = [Q//16]*(P//4)
        exact_grid(P, Q, a, b, "cliques")
        wa, wb = exact_grid(P, Q, [], b, "isolates")
        assert wa < F(1, 8) and wb > F(1, 3)
        wa2, wb2 = exact_grid(P, Q, [P//16], b, "isolates")
        assert wa2 >= wa and wb2 == wb
        # Two intact halves have only intercolumn weight d/Q.
        # Keeping one half puts exactly that weight on each outside member.
        for d in sorted(set(b)):
            g, _ = paired(Q, d)
            cut = sum(pop(g[i] >> Q) for i in range(Q))
            loads = [F(pop(g[j] & ((1 << Q)-1)), Q) for j in range(Q, 2*Q)]
            assert F(cut, Q*Q) == F(d, Q) == sum(loads)/Q
            assert min(loads) == max(loads) == F(d, Q)
            assert all(pop(g[j] >> Q) == Q-1-d for j in range(Q, 2*Q))
            counts["split boundary checks"] += 1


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
    rows = [[F(int(bool(blocks[y] & (1 << x)))-D*int(y == x))
             for y in C]+[F(0)] for x in C[:-1]]
    rows.append([F(1)]*(k+1))
    for i in range(k):
        j = next(j for j in range(i, k) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        f = rows[i][i]
        rows[i] = [x/f for x in rows[i]]
        for j in range(k):
            if i != j and rows[j][i]:
                a = rows[j][i]
                rows[j] = [x-a*y for x, y in zip(rows[j], rows[i])]
    p = [F(0)]*n
    for v, row in zip(C, rows):
        p[v] = row[-1]
    assert sum(p) == 1 and min(p) >= 0 and D*max(p) <= 1
    for x in range(n):
        assert D*p[x] == sum(p[v] for v in range(n) if blocks[v] >> x & 1)
    weights = [F((7*x+1) % 11, 11) for x in range(n)]
    chosen = sum(p[x]*weights[x] for x in range(n))
    deleted = sum(p[x]*sum(weights[v] for v in bits(blocks[x])) for x in range(n))
    assert chosen*D == deleted
    counts["stationary deletion kernels"] += 1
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
                w = F(numerator+P-1, (P-1)**2)
                assert w >= F(len(outside), 4*P)
                if n >= 3:
                    rest = [i for i in range(n) if i != v]
                    ordered = sum(1 for i in rest for j in rest
                                  if i != j and (G[i] & G[j]) >> v & 1 and not G[i] >> j & 1)
                    assert ordered == pop(mask)*(pop(mask)-1)-sum(pop(G[x] & mask) for x in bits(mask))
                counts["closed neighborhood identities"] += 1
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
        counts["mixed margin profiles"] += 1
    for N in range(16, 404, 4):
        d = 9*N//4
        assert (d-1)//N == 2
        assert -1+3*3-3*2-3*2 == -4
        counts["negative cut controls"] += 1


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
        counts["proposal profiles"] += 1
    for m in range(2, 14):
        for z in range(1, m):
            # change the available set by one color, check the smoothed coupling
            for k in range(1, m+1):
                def prob(n, i):
                    return (F(i < n, max(k, n)) + F(max(0, k-n), m*k))
                tv = sum(abs(prob(z, i)-prob(z+1, i)) for i in range(m))/2
                assert tv <= F(1, k)
                counts["coupling distances"] += 1


def exponents():
    # Strict exponent comparisons, in the t -> 0 direction.
    a, b, tau, theta, sigma = F(1, 2000), F(1, 10000), F(1, 200), F(1, 50), F(1, 20000)
    assert a > b > sigma > 0 and theta-tau > a
    assert F(1, 10) - sigma > a and F(1, 10) > 3*a
    assert F(1, 5)-sigma > a
    power, K = 10**5, 10**10
    assert K*F(9, 10)-2*theta > power*2000
    assert power*K/2 > power*2000+theta
    assert power*K/100 > power*2000+theta
    assert power/1000 > 2+2*5
    assert F(1, 4) > F(1, 10)
    assert F(1, 10) > F(1, 50)
    assert 40 > 5+2+1 and 100 > 40*2+6*2
    assert 9900 > 150 and 10000 > 9900
    counts["exponent systems"] += 1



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
                    return {0: F(1)}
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
                    assert sum(w for c, w in distribution.items() if c >> v & 1) == F(1, D)
                return distribution

            result = law((1 << n)-1)
            for group in result:
                assert D*pop(group) == n
                assert all(not (group & adj[i]) for i in bits(group))
                counts["independent deletion outcomes"] += 1
            counts["full deletion laws"] += 1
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
                    counts["repeated transfer profiles"] += 1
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
                counts["signed transfer profiles"] += 1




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
        counts["uniform polynomial certificates"] += 1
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
    assert F(1, 3) > F(8, 25)
    # The crossing offsets stay away from cyclic distances zero and one.
    strictly_positive(lambda P, d: P-2*d-2)
    # P=2^(2m). Put z=2^m >= 16, number of paired lines is 4z-32.
    assert 16**2-1-(4*16-32) > 0 and 2*16-4 > 0



if __name__ == "__main__":
    all_scale_inequalities()
    dyadics()
    local_checks()
    verify_quota()
    saving_checks()
    exponents()
    signed_transfers()
    stationary_paths()
    assert os.environ["OMP_NUM_THREADS"] == "1"
    for key, value in sorted(counts.items()):
        print(f"{key}: {value}")
    print("Finite checks passed. The asymptotic proof is not machine-checked.")

