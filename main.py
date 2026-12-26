import os
import sys
sys.setrecursionlimit(10000)


def solve_instance(u, masks):
    full = (1 << u) - 1
    masks = [m for m in set(masks) if m]
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Drop dominated subsets: m is useless if another subset covers a
    # superset of m (swapping it in never hurts a cover).
    masks.sort(key=lambda m: -m.bit_count())
    keep = []
    for m in masks:
        if not any(m & ~k == 0 for k in keep):
            keep.append(m)
    masks = keep
    # Sets covering each element.
    coverers = [[] for _ in range(u)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            coverers[b.bit_length() - 1].append(i)
            mm ^= b
    # Greedy upper bound, several deterministic tie-breaks.
    def greedy(key):
        uncovered = full
        cnt = 0
        while uncovered:
            best = max(masks, key=lambda m: key(m & uncovered))
            uncovered &= ~best
            cnt += 1
        return cnt
    ub = min(greedy(lambda x: x.bit_count()),
             greedy(lambda x: (x.bit_count(), x)))
    max_size = max(m.bit_count() for m in masks)
    # Fractional packing bound: weights w_e >= 0 with sum of w over any
    # subset <= 1, maximising the total weight. Any cover of a set of
    # uncovered elements then needs at least ceil(sum of their weights)
    # subsets. This is the LP dual of fractional set cover; solve the
    # covering LP (min sum y_s subject to every element covered to >= 1)
    # by the dual simplex method and read the weights off as the shadow
    # prices pi = c_B B^-1 of the optimal basis. The starting basis (all
    # surplus variables) is dual feasible, which is what dual simplex
    # needs. Revised form: Binv is kept explicitly and eta-updated.
    sets = []
    for m in masks:
        elems = []
        mm = m
        while mm:
            b = mm & -mm
            elems.append(b.bit_length() - 1)
            mm ^= b
        sets.append(elems)
    mcount = len(masks)
    basis = [mcount + e for e in range(u)]
    inbasis = [False] * (mcount + u)
    for b in basis:
        inbasis[b] = True
    binv = [[-1.0 if i == j else 0.0 for j in range(u)] for i in range(u)]
    xb = [-1.0] * u
    rc = [1.0] * mcount + [0.0] * u
    while True:
        r = -1
        worst = -1e-9
        for i in range(u):
            if xb[i] < worst:
                worst = xb[i]
                r = i
        if r < 0:
            break
        v = binv[r]
        enter = -1
        best_ratio = None
        for j in range(mcount):
            if inbasis[j]:
                continue
            a = 0.0
            for e in sets[j]:
                a += v[e]
            if a < -1e-9:
                ratio = rc[j] / -a
                if best_ratio is None or ratio < best_ratio:
                    best_ratio = ratio
                    enter = j
        for e in range(u):
            j = mcount + e
            if inbasis[j]:
                continue
            a = -v[e]
            if a < -1e-9:
                ratio = rc[j] / -a
                if best_ratio is None or ratio < best_ratio:
                    best_ratio = ratio
                    enter = j
        if enter < 0:
            break  # infeasible; cannot happen after the union check
        if enter < mcount:
            col = sets[enter]
            d = [sum(binv[i][e] for e in col) for i in range(u)]
        else:
            e = enter - mcount
            d = [-binv[i][e] for i in range(u)]
        dr = d[r]
        theta = rc[enter] / dr
        leaving = basis[r]
        for j in range(mcount):
            if (inbasis[j] and j != leaving) or j == enter:
                continue
            if j == leaving:
                rc[j] -= theta
            else:
                a = 0.0
                for e in sets[j]:
                    a += v[e]
                rc[j] -= theta * a
        for e in range(u):
            j = mcount + e
            if (inbasis[j] and j != leaving) or j == enter:
                continue
            rc[j] -= theta * (1.0 if j == leaving else -v[e])
        rc[enter] = 0.0
        step = xb[r] / dr
        for i in range(u):
            if i != r:
                xb[i] -= d[i] * step
        xb[r] = step
        rowr = binv[r]
        inv = 1.0 / dr
        for i in range(u):
            if i == r:
                continue
            f = -d[i] * inv
            if f:
                bi = binv[i]
                binv[i] = [a + f * b for a, b in zip(bi, rowr)]
        binv[r] = [a * inv for a in rowr]
        inbasis[leaving] = False
        basis[r] = enter
        inbasis[enter] = True
    weights = [0.0] * u
    for i, b in enumerate(basis):
        if b < mcount:
            bi = binv[i]
            for e in range(u):
                weights[e] += bi[e]
    # Guard against float dust making a subset sum a hair over 1.
    weights = [max(0.0, w) * (1.0 - 1e-9) for w in weights]
    # Chunk tables: weight sum of any 8-bit chunk of an uncovered mask.
    # u <= 40, so five tables always suffice (weights padded with zeros).
    weights += [0.0] * (40 - u)
    tables = []
    for c in range(5):
        tab = [0.0] * 256
        for bits in range(1, 256):
            b = bits & -bits
            tab[bits] = tab[bits ^ b] + weights[c * 8 + b.bit_length() - 1]
        tables.append(tab)
    t0, t1, t2, t3, t4 = tables

    def weight_sum(mask):
        return (t0[mask & 255] + t1[(mask >> 8) & 255]
                + t2[(mask >> 16) & 255] + t3[(mask >> 24) & 255]
                + t4[(mask >> 32) & 255])

    def lower_bound(uncovered):
        w = weight_sum(uncovered)
        lb = int(w)
        if w - lb > 1e-9:
            lb += 1
        return max(lb, -(-uncovered.bit_count() // max_size))

    counts = [len(c) for c in coverers]
    failed = {}

    def can(uncovered, k, wsum, pop):
        """True if uncovered can be covered with at most k subsets."""
        if not uncovered:
            return True
        # ceil(wsum) > k, and popcount bound, without float ceil calls.
        if k == 0 or wsum > k + 1e-9 or pop > k * max_size:
            return False
        if failed.get(uncovered, -1) >= k:
            return False
        # Branch on the uncovered element with the fewest covering sets.
        best_opts = None
        best_count = 100
        rest = uncovered
        while rest:
            b = rest & -rest
            e = b.bit_length() - 1
            if counts[e] < best_count:
                best_count = counts[e]
                best_opts = coverers[e]
                if best_count <= 2:
                    break
            rest ^= b
        # Try the widest-covering sets first; drop branches dominated by
        # another branch on the uncovered elements.
        gains = []
        for i in best_opts:
            g = masks[i] & uncovered
            gains.append((-g.bit_count(), g))
        gains.sort()
        tried = []
        for negpop, g in gains:
            dominated = False
            for t in tried:
                if g & ~t == 0:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(g)
            if can(uncovered & ~g, k - 1, wsum - weight_sum(g),
                   pop + negpop):
                return True
        if failed.get(uncovered, -1) < k:
            failed[uncovered] = k
        return False

    root_w = weight_sum(full)
    for k in range(lower_bound(full), ub):
        if can(full, k, root_w, u):
            return k
    return ub


def main():
    names = os.listdir("/input") if os.path.isdir("/input") else []
    if names:
        with open("/input/" + names[0], "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    out = []
    if nums:
        t = nums[0]
        pos = 1
        for _ in range(t):
            u, m = nums[pos], nums[pos + 1]
            pos += 2
            masks = []
            for _ in range(m):
                k = nums[pos]
                pos += 1
                mask = 0
                for e in nums[pos:pos + k]:
                    mask |= 1 << e
                pos += k
                masks.append(mask)
            out.append(str(solve_instance(u, masks)))
    text = "\n".join(out) + ("\n" if out else "")
    if names:
        with open("/output/" + names[0][:-3] + ".out", "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
