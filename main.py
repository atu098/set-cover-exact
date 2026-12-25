# Draft notes (set-cover-exact, exact minimum set cover, U<=40, M<=64):
# 1. Every subset is one int bitmask; an element in no subset means -1.
# 2. Duplicate, empty and inclusion-dominated subsets are dropped first.
# 3. Greedy max-gain covering gives an upper bound, never the answer alone.
# 4. Size lower bound: fewest largest subset sizes whose sum reaches U.
# 5. Packing bound: elements pairwise sharing no subset each need a set;
#    conflict mask of e is the union of subsets containing e, and greedy
#    packing in a few element orders keeps the best count found.
# 6. Dual-ascent weights (each subset's weights sum to at most 1) give a
#    fractional-packing lower bound, also used to prune inside search.
# 7. If lower and upper bounds meet, that value is exact; stop there.
# 8. Otherwise essential subsets (sole cover of an element) are forced,
#    and f is removed when covering some e always covers f too.
# 9. Search asks "cover within d?" for d = lower bound, lower+1, ...
# 10. Branch near the uncovered element in the fewest subsets, checking
#     the first few such elements for the fewest viable subsets.
# 11. Try subsets by descending gain; drop gain-dominated branches.
# 12. Prune by packing bound, by the sum of the d largest gains, and by
#     popcount over the sum of the d largest subset sizes.
# 13. Memoise failed uncovered masks; d = 2 is settled directly.
# 14. First d that succeeds is the minimum; if none, the greedy bound is.
# 15. Input/output are files (/input/<id>.in -> /output/<id>.out), per kit.
import os
import sys


def packing_bound(uncovered, conflict, order, cap):
    """Greedy maximal packing of pairwise non-co-occurring elements.

    Returns a lower bound on subsets still needed, stopping early
    once the count exceeds cap (the caller only needs to know that).
    """
    count = 0
    rest = uncovered
    for e in order:
        if rest >> e & 1:
            count += 1
            if count > cap:
                return count
            rest &= ~conflict[e]
            if not rest:
                break
    return count


def greedy_cover(uncovered, masks):
    """Standard max-gain greedy; returns how many subsets it uses."""
    used = 0
    rest = uncovered
    while rest:
        best_gain = 0
        best_mask = 0
        for m in masks:
            gain = (m & rest).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_mask = m
        rest &= ~best_mask
        used += 1
    return used


def drop_dominated(masks):
    """Keep only inclusion-maximal masks (input already deduplicated)."""
    masks.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in masks:
        for k in kept:
            if not m & ~k:
                break
        else:
            kept.append(m)
    return kept


def lower_bound(uncovered, masks, conflict, orders):
    """Best of the size bounds and several greedy packing bounds."""
    need = uncovered.bit_count()
    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    total = 0
    bound = 0
    for s in sizes:
        total += s
        bound += 1
        if total >= need:
            break
    for order in orders:
        got = packing_bound(uncovered, conflict, order, 64)
        if got > bound:
            bound = got
    return bound


def make_orders(uncovered, masks, conflict, degree):
    """Element orders for packing: small conflict / low degree first,
    plus a few deterministic shuffles to find a larger packing."""
    elems = [e for e in range(40) if uncovered >> e & 1]
    orders = [
        sorted(elems, key=lambda e: conflict[e].bit_count()),
        sorted(elems, key=lambda e: (degree[e], conflict[e].bit_count())),
    ]
    # Deterministic LCG shuffles; same input always gives same orders.
    seed = uncovered * 2654435761 & 0xFFFFFFFF
    for _ in range(6):
        shuffled = elems[:]
        for i in range(len(shuffled) - 1, 0, -1):
            seed = (seed * 1664525 + 1013904223) & 0xFFFFFFFF
            j = seed % (i + 1)
            shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
        orders.append(shuffled)
    return orders


def dual_weights(uncovered, active):
    """Dual-ascent fractional packing weights.

    Weights grow uniformly on still-active elements until some subset
    is tight (its weights sum to 1); that subset's elements then stop
    growing.  The result is dual feasible, so the weight of any set of
    uncovered elements lower-bounds the subsets needed to cover them.
    """
    w = [0.0] * 40
    slack = [1.0] * len(active)
    alive = uncovered
    while alive:
        delta = None
        counts = []
        for j, m in enumerate(active):
            c = (m & alive).bit_count()
            counts.append(c)
            if c:
                cand = slack[j] / c
                if delta is None or cand < delta:
                    delta = cand
        if not delta:
            break
        rest = alive
        while rest:
            low = rest & -rest
            w[low.bit_length() - 1] += delta
            rest ^= low
        new_alive = alive
        for j, m in enumerate(active):
            if counts[j]:
                slack[j] -= delta * counts[j]
                if slack[j] <= 1e-12:
                    new_alive &= ~m
        if new_alive == alive:
            break
        alive = new_alive
    return w


def solve_one(universe_size, raw_masks):
    full = (1 << universe_size) - 1
    union = 0
    for m in raw_masks:
        union |= m
    if union != full:
        return -1

    masks = drop_dominated(list({m for m in raw_masks if m}))
    if masks[0] == full:
        return 1

    def context(uncovered, active):
        conflict = [0] * 40
        degree = [0] * 40
        elem_sets = [[] for _ in range(40)]
        for m in active:
            rest = m & uncovered
            while rest:
                low = rest & -rest
                e = low.bit_length() - 1
                conflict[e] |= m
                degree[e] += 1
                elem_sets[e].append(m)
                rest ^= low
        return conflict, degree, elem_sets

    conflict, degree, _ = context(full, masks)
    orders = make_orders(full, masks, conflict, degree)
    upper = greedy_cover(full, masks)
    lower = lower_bound(full, masks, conflict, orders)
    if lower >= upper:
        return upper

    # Reductions: force essential subsets and drop redundant elements.
    forced = 0
    uncovered = full
    active = masks
    while True:
        conflict, degree, elem_sets = context(uncovered, active)
        essential = 0
        rest = uncovered
        while rest:
            low = rest & -rest
            e = low.bit_length() - 1
            if degree[e] == 1:
                essential |= elem_sets[e][0]
            rest ^= low
        if essential:
            # Count distinct essential subsets, then take them all.
            taken = {elem_sets[e][0] for e in range(40)
                     if uncovered >> e & 1 and degree[e] == 1}
            forced += len(taken)
            covered = 0
            for m in taken:
                covered |= m
            uncovered &= ~covered
            if not uncovered:
                return forced
            active = drop_dominated(
                list({m & uncovered for m in active if m & uncovered}))
            continue
        # Element dominance: occ(e) subset of occ(f) => covering e
        # also covers f, so f never needs separate attention.
        occ = [0] * 40
        for i, m in enumerate(active):
            rest = m & uncovered
            while rest:
                low = rest & -rest
                occ[low.bit_length() - 1] |= 1 << i
                rest ^= low
        elems = [e for e in range(40) if uncovered >> e & 1]
        redundant = 0
        for f in elems:
            for e in elems:
                if e != f and not occ[e] & ~occ[f] and (
                        occ[e] != occ[f] or e < f):
                    redundant |= 1 << f
                    break
        if not redundant:
            break
        uncovered &= ~redundant
        active = drop_dominated(
            list({m & uncovered for m in active if m & uncovered}))

    conflict, degree, elem_sets = context(uncovered, active)
    orders = make_orders(uncovered, active, conflict, degree)
    upper = forced + greedy_cover(uncovered, active)
    lower = forced + lower_bound(uncovered, active, conflict, orders)
    weights = dual_weights(uncovered, active)
    weight_total = 0.0
    rest_bits = uncovered
    while rest_bits:
        low = rest_bits & -rest_bits
        weight_total += weights[low.bit_length() - 1]
        rest_bits ^= low
    # Ceiling, tolerating float error just below a whole number.
    dual_lower = forced + int(weight_total - 1e-9) + 1
    if dual_lower > lower:
        lower = dual_lower
    if lower >= upper:
        return upper

    # Active subsets stay size-sorted through the reductions.
    sizes = [m.bit_count() for m in active]
    prefix = [0]
    for s in sizes:
        prefix.append(prefix[-1] + s)
    pack_order = [(1 << e, conflict[e]) for e in orders[0]]
    branch_order = sorted(
        (e for e in range(40) if uncovered >> e & 1),
        key=lambda e: degree[e])
    elem_idx = [[] for _ in range(40)]
    for i, m in enumerate(active):
        bits = m & uncovered
        while bits:
            low = bits & -bits
            elem_idx[low.bit_length() - 1].append(i)
            bits ^= low
    failed = {}

    def search(rest, d, w_rest):
        if not rest:
            return True
        if w_rest > d + 1e-9:
            return False
        if d == 1:
            for m in active:
                if not rest & ~m:
                    return True
            return False
        pc = rest.bit_count()
        if pc > prefix[d]:
            return False
        seen = failed.get(rest, -1)
        if seen >= d:
            return False
        # Packing bound with early exit past d.
        count = 0
        r = rest
        for bit, conf in pack_order:
            if r & bit:
                count += 1
                if count > d:
                    break
                r &= ~conf
                if not r:
                    break
        if count > d:
            failed[rest] = d
            return False
        # Even the d largest gains together must cover rest.  Active
        # subsets are size-sorted, so stop once no later subset can
        # beat the current d-th largest gain.
        gains = [-1] * len(active)
        top = []
        top_min = 0
        for i, m in enumerate(active):
            if len(top) == d and sizes[i] <= top_min:
                break
            g = (m & rest).bit_count()
            gains[i] = g
            if len(top) < d:
                top.append(g)
                if len(top) == d:
                    top_min = min(top)
            elif g > top_min:
                top[top.index(top_min)] = g
                top_min = min(top)
        if sum(top) < pc:
            failed[rest] = d
            return False
        need_gain = pc - prefix[d - 1]
        # Branch element: among the first few uncovered elements in
        # fewest-subsets order, the one with fewest viable subsets.
        best = None
        checked = 0
        for e in branch_order:
            if not rest >> e & 1:
                continue
            cands = []
            for i in elem_idx[e]:
                g = gains[i]
                if g < 0:
                    g = (active[i] & rest).bit_count()
                if g >= need_gain:
                    cands.append((g, active[i]))
            if best is None or len(cands) < len(best):
                best = cands
                if len(best) <= 1:
                    break
            checked += 1
            if checked >= 3:
                break
        if d == 2:
            for g, m in best:
                rem = rest & ~m
                for x in active:
                    if not rem & ~x:
                        return True
            failed[rest] = d
            return False
        best.sort(reverse=True)
        tried = []
        for g, m in best:
            gain_mask = m & rest
            dominated = False
            for t in tried:
                if not gain_mask & ~t:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(gain_mask)
            gain_weight = 0.0
            bits = gain_mask
            while bits:
                low = bits & -bits
                gain_weight += weights[low.bit_length() - 1]
                bits ^= low
            if search(rest & ~m, d - 1, w_rest - gain_weight):
                return True
        failed[rest] = d
        return False

    for d in range(lower - forced, upper - forced):
        if search(uncovered, d, weight_total):
            return forced + d
    return upper


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    pos = 1
    answers = []
    for _ in range(nums[0]):
        universe_size = nums[pos]
        subset_count = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(subset_count):
            k = nums[pos]
            pos += 1
            mask = 0
            for e in nums[pos:pos + k]:
                mask |= 1 << e
            pos += k
            masks.append(mask)
        answers.append(solve_one(universe_size, masks))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        text = "".join("%d\n" % a for a in solve(data))
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write("".join("%d\n" % a for a in solve(data)))


if __name__ == "__main__":
    main()
