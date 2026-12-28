import sys
import time
sys.setrecursionlimit(10000)

START = time.monotonic()
# Soft wall budget for the whole batch; the search for one case is
# cut at its cumulative share so one hard case cannot sink the rest.
TOTAL_BUDGET = 1.45

class SearchCut(Exception):
    pass

def dual_weights(U, masks, full):
    """Fractional packing weights: w >= 0, sum of w over any set <= 1.
    Raise all active weights uniformly until a set is tight, freeze
    that set's elements, repeat. ceil(sum w over uncovered) is a
    lower bound on the sets still needed."""
    slack = [1.0] * len(masks)
    w = [0.0] * U
    active = full
    while active:
        dt = None
        counts = []
        for i, m in enumerate(masks):
            c = (m & active).bit_count()
            counts.append(c)
            if c:
                v = slack[i] / c
                if dt is None or v < dt:
                    dt = v
        if dt is None:
            break
        freeze = 0
        for i, c in enumerate(counts):
            if c:
                slack[i] -= dt * c
                if slack[i] <= 1e-12:
                    freeze |= masks[i]
        mm = active
        while mm:
            b = mm & -mm
            w[b.bit_length() - 1] += dt
            mm ^= b
        active &= ~freeze
    return w

def solve_one(U, masks_in, deadline):
    full0 = (1 << U) - 1
    masks = list({m for m in masks_in if m})
    union = 0
    for m in masks:
        union |= m
    if union != full0:
        return -1
    if full0 in masks:
        return 1
    masks.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in masks:
        dominated = False
        for k in kept:
            if m | k == k:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    masks = kept

    elem_sets = [0] * U
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            elem_sets[b.bit_length() - 1] |= 1 << i
            mm ^= b
    # redundant elements: every set covering e also covers f
    redundant = 0
    for e in range(U):
        se = elem_sets[e]
        for f in range(U):
            if e != f and not (redundant >> f) & 1:
                sf = elem_sets[f]
                if se | sf == sf and (se != sf or e < f):
                    redundant |= 1 << f
    full = full0 & ~redundant
    if redundant:
        masks = list({m & full for m in masks if m & full})
        masks.sort(key=lambda m: -m.bit_count())
        kept = []
        for m in masks:
            dominated = False
            for k in kept:
                if m | k == k:
                    dominated = True
                    break
            if not dominated:
                kept.append(m)
        masks = kept
        elem_sets = [0] * U
        for i, m in enumerate(masks):
            mm = m
            while mm:
                b = mm & -mm
                elem_sets[b.bit_length() - 1] |= 1 << i
                mm ^= b
    elem_list = [[] for _ in range(U)]
    degrees = [0] * U
    for e in range(U):
        s = elem_sets[e]
        lst = []
        while s:
            b = s & -s
            lst.append(b.bit_length() - 1)
            s ^= b
        elem_list[e] = lst
        degrees[e] = len(lst)
    branch_order = sorted((e for e in range(U) if (full >> e) & 1),
                          key=lambda e: degrees[e])

    weights = dual_weights(U, masks, full)
    total_w = sum(weights)
    lb = int(total_w - 1e-9)
    if total_w - lb > 1e-9:
        lb += 1

    def covered_weight(g):
        gw = 0.0
        while g:
            b = g & -g
            gw += weights[b.bit_length() - 1]
            g ^= b
        return gw

    # greedy upper bound
    uncovered = full
    best = 0
    while uncovered:
        best_i = -1
        best_gain = -1
        for i, m in enumerate(masks):
            g = (m & uncovered).bit_count()
            if g > best_gain:
                best_gain = g
                best_i = i
        uncovered &= ~masks[best_i]
        best += 1
    if best <= lb:
        return best

    # beam search upper bound: keep the states with least weight left
    width = 48
    states = {full: total_w}
    depth = 0
    while states and depth + 1 < best:
        nxt = {}
        for unc, rem in states.items():
            branch_e = -1
            for e in branch_order:
                if (unc >> e) & 1:
                    branch_e = e
                    break
            for i in elem_list[branch_e]:
                nu = unc & ~masks[i]
                nr = rem - covered_weight(masks[i] & unc)
                old = nxt.get(nu)
                if old is None or nr < old:
                    nxt[nu] = nr
        depth += 1
        if 0 in nxt:
            best = depth
            break
        if len(nxt) > width:
            items = sorted(nxt.items(),
                           key=lambda kv: (kv[1], kv[0].bit_count()))
            states = dict(items[:width])
        else:
            states = nxt
    if best <= lb:
        return best

    max_size = max(m.bit_count() for m in masks)
    seen = {}
    nodes = [0]

    def dfs(uncovered, chosen, rem_w):
        nonlocal best
        if not uncovered:
            if chosen < best:
                best = chosen
            return
        budget = best - chosen - 1
        if rem_w > budget + 1e-9:
            return
        if uncovered.bit_count() > budget * max_size:
            return
        prev = seen.get(uncovered)
        if prev is not None and prev <= chosen:
            return
        seen[uncovered] = chosen
        nodes[0] += 1
        if nodes[0] & 2047 == 0 and time.monotonic() > deadline:
            raise SearchCut
        branch_e = -1
        for e in branch_order:
            if (uncovered >> e) & 1:
                branch_e = e
                break
        need_gw = rem_w - budget
        cands = []
        for i in elem_list[branch_e]:
            g = masks[i] & uncovered
            gw = covered_weight(g)
            if gw > need_gw:
                cands.append((-gw, g, i))
        cands.sort()
        tried = []
        for neg_gw, g, i in cands:
            dominated = False
            for t in tried:
                if g | t == t:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(g)
            dfs(uncovered & ~masks[i], chosen + 1, rem_w + neg_gw)
            if rem_w > best - chosen - 1 + 1e-9:
                return

    try:
        dfs(full, 0, total_w)
    except SearchCut:
        pass
    return best

def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    t = data[0]
    idx = 1
    out = []
    for case in range(t):
        if idx >= len(data):
            break
        U = data[idx]; M = data[idx + 1]; idx += 2
        masks = []
        for _ in range(M):
            k = data[idx]; idx += 1
            m = 0
            for _ in range(k):
                m |= 1 << data[idx]
                idx += 1
            masks.append(m)
        deadline = START + TOTAL_BUDGET - 0.012 * (t - case - 1)
        out.append(str(solve_one(U, masks, deadline)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))

if __name__ == "__main__":
    main()
