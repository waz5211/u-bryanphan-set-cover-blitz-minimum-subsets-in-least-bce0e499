import os
import sys
sys.setrecursionlimit(10000)


def solve_one(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Drop empty / duplicate / subsumed subsets.
    uniq = sorted(set(masks) - {0}, key=lambda m: -m.bit_count())
    kept = []
    for m in uniq:
        for k in kept:
            if m & ~k == 0:
                break
        else:
            kept.append(m)
    # Relabel elements by increasing degree: the lowest set bit of an
    # uncovered mask is then a minimum-degree element, and the lowest
    # bits are the rarest elements.
    deg = [0] * U
    maxg = [0] * U
    for m in kept:
        pc = m.bit_count()
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            deg[e] += 1
            if pc > maxg[e]:
                maxg[e] = pc
            mm ^= lsb
    order = sorted(range(U), key=lambda e: (deg[e], maxg[e]))
    remap = [0] * U
    for new, old in enumerate(order):
        remap[old] = 1 << new
    sets = []
    for m in kept:
        nm = 0
        mm = m
        while mm:
            lsb = mm & -mm
            nm |= remap[lsb.bit_length() - 1]
            mm ^= lsb
        sets.append(nm)
    # Per-element covering sets (largest first) and conflict masks
    # (elements sharing a subset with e, including e).
    elem_sets = [[] for _ in range(U)]
    conflict = [0] * U
    maxsz = 0
    for m in sets:
        pc = m.bit_count()
        if pc > maxsz:
            maxsz = pc
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            elem_sets[e].append(m)
            conflict[e] |= m
            mm ^= lsb
    for lst in elem_sets:
        lst.sort(key=lambda m: -m.bit_count())
    elem_sets = [tuple(x) for x in elem_sets]
    rare_mask = (1 << (U // 3)) - 1 if U >= 3 else full

    def packing(cand, reverse=False):
        cnt = 0
        while cand:
            cnt += 1
            if reverse:
                e = cand.bit_length() - 1
            else:
                e = (cand & -cand).bit_length() - 1
            cand &= ~conflict[e]
        return cnt

    lb = -(-U // maxsz)
    p = packing(full)
    if p > lb:
        lb = p
    p = packing(full, True)
    if p > lb:
        lb = p

    # Greedy upper bounds: largest gain overall, and covering the
    # minimum-degree uncovered element with its largest-gain set.
    def greedy(mode):
        unc = full
        chosen = []
        while unc:
            cand = sets if mode == 0 else elem_sets[(unc & -unc).bit_length() - 1]
            best = 0
            best_gain = -1
            for m in cand:
                g = (m & unc).bit_count()
                if g > best_gain:
                    best_gain = g
                    best = m
            chosen.append(best)
            unc &= ~best
        i = 0
        while i < len(chosen):
            others = 0
            for j, o in enumerate(chosen):
                if j != i:
                    others |= o
            if others == full:
                chosen.pop(i)
            else:
                i += 1
        return len(chosen)

    ub = greedy(0)
    g1 = greedy(1)
    if g1 < ub:
        ub = g1
    if ub <= lb:
        return ub

    memo = {}
    failed2 = set()

    def can2(unc, pc):
        # Can unc be covered with at most 2 subsets?
        if unc in failed2:
            return False
        e = (unc & -unc).bit_length() - 1
        seen = set()
        for m in elem_sets[e]:
            rem = unc & ~m
            if not rem:
                return True
            if rem in seen:
                continue
            seen.add(rem)
            if pc - (m & unc).bit_count() > maxsz:
                continue
            f = (rem & -rem).bit_length() - 1
            for m2 in elem_sets[f]:
                if m2 & rem == rem:
                    return True
        failed2.add(unc)
        return False

    def dfs(unc, r, pc):
        # Can unc (pc elements) be covered with at most r subsets?
        if not unc:
            return True
        if pc > r * maxsz:
            return False
        if r == 2:
            return can2(unc, pc)
        if r == 1:
            e = (unc & -unc).bit_length() - 1
            for m in elem_sets[e]:
                if m & unc == unc:
                    return True
            return False
        if memo.get(unc, -1) >= r:
            return False
        # Packing lower bound, early exit above r.
        cand = unc
        cnt = 0
        while cand:
            cnt += 1
            if cnt > r:
                memo[unc] = r
                return False
            e = (cand & -cand).bit_length() - 1
            cand &= ~conflict[e]
        if cnt == r:
            # Tight: a second packing in reverse order may exceed r.
            cand = unc
            cnt = 0
            while cand:
                cnt += 1
                if cnt > r:
                    memo[unc] = r
                    return False
                e = cand.bit_length() - 1
                cand &= ~conflict[e]
        # Branch over subsets covering the minimum-degree uncovered
        # element, ordered by gain (rare-element coverage as tiebreak),
        # skipping subsets dominated on the uncovered part.
        e = (unc & -unc).bit_length() - 1
        cands = [(((inter.bit_count() << 5) + (inter & rare_mask).bit_count()), inter)
                 for m in elem_sets[e] if (inter := m & unc)]
        cands.sort(reverse=True)
        tried = []
        for score, inter in cands:
            dominated = False
            for t in tried:
                if inter & ~t == 0:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(inter)
            if r == 3:
                if can2(unc & ~inter, pc - (score >> 5)):
                    return True
            elif dfs(unc & ~inter, r - 1, pc - (score >> 5)):
                return True
        memo[unc] = r
        return False

    while ub > lb and dfs(full, ub - 1, U):
        ub -= 1
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for fn in os.listdir(in_dir):
        if fn.endswith(".in"):
            name = fn
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    answers = []
    i = 1
    t = data[0] if data else 0
    for _ in range(t):
        U = data[i]
        M = data[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = data[i]
            i += 1
            m = 0
            for e in data[i:i + k]:
                m |= 1 << e
            i += k
            masks.append(m)
        answers.append(str(solve_one(U, masks)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers))
        if answers:
            f.write("\n")


if __name__ == "__main__":
    main()
