"""Random B*-tree islands: standard packing vs. the lower-contour clamp (left child never
floats free below its parent). Measures disconnection rate and whitespace.
Run from the repo root: .venv/bin/python analysis/clamp_experiment.py  (needs build/fpcore)
"""
import random, sys
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "build"))
import fpcore

def random_tree(m, rnd):
    left, right = [-1]*m, [-1]*m
    for v in range(1, m):                      # attach v to a random free child slot
        while True:
            u = rnd.randrange(v); side = rnd.randrange(2)
            arr = left if side == 0 else right
            if arr[u] == -1: arr[u] = v; break
    return left, right

def pack(m, sizes, left, right, clamp):
    pos = [None]*m
    def contour(x0, x1):
        return max([0] + [p[1]+p[3] for p in pos if p and p[0] < x1 and p[0]+p[2] > x0])
    stack = [(0, None, None)]                  # (node, parent, is_left_child)
    while stack:
        v, par, is_left = stack.pop()
        w, h = sizes[v]
        if par is None: x = 0
        elif is_left: x = pos[par][0] + pos[par][2]   # right-adjacent
        else: x = pos[par][0]                         # above, same x
        y = contour(x, x + w)
        if clamp and is_left and y == 0 and h <= pos[par][1]: y = pos[par][1]   # only when it would float free on the floor
        pos[v] = (x, y, w, h)
        if right[v] != -1: stack.append((right[v], v, False))
        if left[v] != -1: stack.append((left[v], v, True))   # left subtree first (preorder)
    return pos

rnd = random.Random(0)
for m in (3, 5, 7, 10):
    disc = 0; disc_clamp = 0; ws_std = []; ws_clamp = []; ws_clamp_fixed = []
    N = 20000
    for _ in range(N):
        sizes = [(rnd.randint(1, 8), rnd.randint(1, 8)) for _ in range(m)]
        L, R = random_tree(m, rnd)
        area = sum(w*h for w, h in sizes)
        ps = pack(m, sizes, L, R, False); pc = pack(m, sizes, L, R, True)
        cs = fpcore.group_components(np.array(ps, float))
        cc = fpcore.group_components(np.array(pc, float))
        disc += cs > 1; disc_clamp += cc > 1
        ba = lambda P: (max(p[0]+p[2] for p in P)) * (max(p[1]+p[3] for p in P)) / area - 1
        if cs == 1: ws_std.append(ba(ps))
        else: ws_clamp_fixed.append(ba(pc))
        ws_clamp.append(ba(pc))
    print(f"m={m:2d}: standard disconnected {disc/N:6.1%} | clamp disconnected {disc_clamp}/{N} | "
          f"median whitespace: std(connected only) {np.median(ws_std):.2f}, clamp(all) {np.median(ws_clamp):.2f}, "
          f"clamp on trees std got wrong {np.median(ws_clamp_fixed) if ws_clamp_fixed else float('nan'):.2f}"
)

# identical-when-already-connected check, and best-of-K comparison (what SA effectively optimizes)
rnd = random.Random(1)
for m in (5, 10):
    changed = 0; best_std = []; best_clamp = []
    for _ in range(300):
        sizes = [(rnd.randint(1, 8), rnd.randint(1, 8)) for _ in range(m)]
        area = sum(w*h for w, h in sizes); bs = bc = float("inf")
        for _ in range(300):
            L, R = random_tree(m, rnd)
            ps = pack(m, sizes, L, R, False); pc = pack(m, sizes, L, R, True)
            ba = lambda P: (max(p[0]+p[2] for p in P)) * (max(p[1]+p[3] for p in P)) / area - 1
            if fpcore.group_components(np.array(ps, float)) == 1:
                changed += ps != pc; bs = min(bs, ba(ps))
            bc = min(bc, ba(pc))
        best_std.append(bs); best_clamp.append(bc)
    print(f"m={m}: connected std packings changed by minimal clamp: {changed} | "
          f"best-of-300 whitespace median: std(connected) {np.median(best_std):.3f}, clamp {np.median(best_clamp):.3f}")
