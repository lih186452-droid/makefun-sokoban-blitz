# Sokoban push-count solver using a matching heuristic and deadlock pruning.
import os
import sys

INF = 1000000
BIT = [1 << i for i in range(256)]


def solve_level(R, C, rows):
    walls = 0
    wall_grid = bytearray(R * C)
    goals = []
    goal_mask = 0
    boxes = 0
    player = -1
    idx = 0
    for row in rows:
        row_start = idx
        for ch in row[:C]:
            bit = BIT[idx]
            if ch == 35:  # '#'
                walls |= bit
                wall_grid[idx] = 1
            elif ch == 71:  # 'G'
                goals.append(idx)
                goal_mask |= bit
            elif ch == 66:  # 'B'
                boxes |= bit
            elif ch == 80:  # 'P'
                player = idx
            elif ch == 42:  # '*'
                boxes |= bit
                goals.append(idx)
                goal_mask |= bit
            elif ch == 43:  # '+'
                player = idx
                goals.append(idx)
                goal_mask |= bit
            idx += 1
        idx = row_start + C
    k = boxes.bit_count()
    g = len(goals)
    if k == 0 or not (boxes & ~goal_mask):
        return 0
    if k > g or player < 0:
        return -1

    N = R * C
    open_all = ((1 << N) - 1) & ~walls

    # Push moves per cell and reverse (pull) predecessors per cell.
    moves = [()] * N
    pred = [[] for _ in range(N)]
    for r in range(R):
        base = r * C
        for c in range(C):
            cell = base + c
            if wall_grid[cell]:
                continue
            lst = []
            if r > 0 and r + 1 < R:
                dest = cell - C
                stand = cell + C
                if not wall_grid[dest] and not wall_grid[stand]:
                    lst.append((dest, BIT[dest], BIT[stand]))
                    pred[dest].append(cell)
                dest = cell + C
                stand = cell - C
                if not wall_grid[dest] and not wall_grid[stand]:
                    lst.append((dest, BIT[dest], BIT[stand]))
                    pred[dest].append(cell)
            if c > 0 and c + 1 < C:
                dest = cell - 1
                stand = cell + 1
                if not wall_grid[dest] and not wall_grid[stand]:
                    lst.append((dest, BIT[dest], BIT[stand]))
                    pred[dest].append(cell)
                dest = cell + 1
                stand = cell - 1
                if not wall_grid[dest] and not wall_grid[stand]:
                    lst.append((dest, BIT[dest], BIT[stand]))
                    pred[dest].append(cell)
            moves[cell] = tuple(lst)

    # Push distance from every cell to each goal (pull BFS, other boxes ignored).
    dist_cols = []
    for goal in goals:
        d = [INF] * N
        d[goal] = 0
        queue = [goal]
        head = 0
        while head < len(queue):
            y = queue[head]
            head += 1
            dy = d[y] + 1
            for x in pred[y]:
                if d[x] == INF:
                    d[x] = dy
                    queue.append(x)
        dist_cols.append(d)
    dist_t = list(zip(*dist_cols))
    dead = 0
    for cell in range(N):
        if not wall_grid[cell] and min(dist_t[cell]) >= INF:
            dead |= BIT[cell]
    if boxes & dead:
        return -1
    # Never push a box onto a dead cell.
    moves = [
        tuple(m for m in lst if not (dead >> m[0]) & 1) for lst in moves
    ]

    # 2x2 squares containing each cell, for freeze-deadlock pruning.
    squares = [[] for _ in range(N)]
    for r in range(R - 1):
        base = r * C
        for c in range(C - 1):
            a = base + c
            sq = BIT[a] | BIT[a + 1] | BIT[a + C] | BIT[a + C + 1]
            squares[a].append(sq)
            squares[a + 1].append(sq)
            squares[a + C].append(sq)
            squares[a + C + 1].append(sq)
    squares = [tuple(s) for s in squares]

    # Player reachable region by bitboard dilation.
    first_col = 0
    for r in range(R):
        first_col |= BIT[r * C]
    full = (1 << N) - 1
    not_first = full & ~first_col
    not_last = full & ~(first_col << (C - 1))

    def region(start_bit, boxes_mask):
        open_m = open_all & ~boxes_mask
        reg = start_bit
        frontier = start_bit
        while frontier:
            nxt = (
                ((frontier & not_last) << 1)
                | ((frontier & not_first) >> 1)
                | (frontier << C)
                | (frontier >> C)
            ) & open_m & ~reg
            if not nxt:
                break
            reg |= nxt
            frontier = nxt
        return reg

    # Admissible heuristic: minimum-cost one-to-one box/goal matching of
    # push distances (cached per box set). -1 means no matching exists.
    hcache = {}

    def heuristic(bm):
        h = hcache.get(bm)
        if h is not None:
            return h
        cells = []
        q = bm
        while q:
            lsb = q & -q
            cells.append(lsb.bit_length() - 1)
            q ^= lsb
        if k == g and k <= 4:
            if k == 1:
                h = dist_t[cells[0]][0]
            elif k == 2:
                a = dist_t[cells[0]]
                b = dist_t[cells[1]]
                h = a[0] + b[1]
                alt = a[1] + b[0]
                if alt < h:
                    h = alt
            elif k == 3:
                a0, a1, a2 = dist_t[cells[0]]
                b0, b1, b2 = dist_t[cells[1]]
                c0, c1, c2 = dist_t[cells[2]]
                h = min(
                    a0 + b1 + c2, a0 + b2 + c1,
                    a1 + b0 + c2, a1 + b2 + c0,
                    a2 + b0 + c1, a2 + b1 + c0,
                )
            else:
                a0, a1, a2, a3 = dist_t[cells[0]]
                b0, b1, b2, b3 = dist_t[cells[1]]
                c0, c1, c2, c3 = dist_t[cells[2]]
                d0, d1, d2, d3 = dist_t[cells[3]]
                h = min(
                    a0 + b1 + c2 + d3, a0 + b1 + c3 + d2,
                    a0 + b2 + c1 + d3, a0 + b2 + c3 + d1,
                    a0 + b3 + c1 + d2, a0 + b3 + c2 + d1,
                    a1 + b0 + c2 + d3, a1 + b0 + c3 + d2,
                    a1 + b2 + c0 + d3, a1 + b2 + c3 + d0,
                    a1 + b3 + c0 + d2, a1 + b3 + c2 + d0,
                    a2 + b0 + c1 + d3, a2 + b0 + c3 + d1,
                    a2 + b1 + c0 + d3, a2 + b1 + c3 + d0,
                    a2 + b3 + c0 + d1, a2 + b3 + c1 + d0,
                    a3 + b0 + c1 + d2, a3 + b0 + c2 + d1,
                    a3 + b1 + c0 + d2, a3 + b1 + c2 + d0,
                    a3 + b2 + c0 + d1, a3 + b2 + c1 + d0,
                )
        elif g <= 8:
            # DP over goal subsets (boxes fewer than goals, or 5-8 boxes).
            size = 1 << g
            dp = [INF] * size
            dp[0] = 0
            for i, cell in enumerate(cells):
                ndp = [INF] * size
                dt = dist_t[cell]
                for mask in range(size):
                    cur = dp[mask]
                    if cur >= INF:
                        continue
                    avail = (~mask) & (size - 1)
                    while avail:
                        lsb = avail & -avail
                        gi = lsb.bit_length() - 1
                        val = cur + dt[gi]
                        nmask = mask | lsb
                        if val < ndp[nmask]:
                            ndp[nmask] = val
                        avail ^= lsb
                dp = ndp
            h = min(dp)
        else:
            # Many boxes/goals: sum of nearest-goal distances stays admissible.
            h = 0
            for cell in cells:
                h += min(dist_t[cell])
        if h >= INF:
            h = -1
        hcache[bm] = h
        return h

    h0 = heuristic(boxes)
    if h0 < 0:
        return -1
    reg0 = region(BIT[player], boxes)
    key0 = (boxes << 8) | ((reg0 & -reg0).bit_length() - 1)
    seen = {key0: 0}
    # Bucket queue on f = g + h (integer, nondecreasing: h is consistent).
    buckets = [[] for _ in range(128)]
    buckets[h0].append((0, boxes, reg0, key0))
    cur_f = h0
    not_goal = ~goal_mask
    while cur_f < len(buckets):
        bucket = buckets[cur_f]
        while bucket:
            gcur, bm, reg, key = bucket.pop()
            if seen.get(key, -1) < gcur:
                continue
            ng = gcur + 1
            q = bm
            while q:
                lsb = q & -q
                box = lsb.bit_length() - 1
                q ^= lsb
                for dest, dbit, sbit in moves[box]:
                    if dbit & bm or not (sbit & reg):
                        continue
                    nbm = bm ^ lsb ^ dbit
                    if not (nbm & not_goal):
                        # First goal generated from the lowest-f node is
                        # optimal (h is consistent, h(parent) == 1 here).
                        return ng
                    blocked = walls | nbm
                    frozen = False
                    for sq in squares[dest]:
                        if sq & blocked == sq and sq & nbm & not_goal:
                            frozen = True
                            break
                    if frozen:
                        continue
                    h = hcache.get(nbm)
                    if h is None:
                        h = heuristic(nbm)
                    if h < 0:
                        continue
                    # Player region after the push, by bitboard dilation.
                    open_m = open_all & ~nbm
                    nreg = lsb
                    frontier = lsb
                    while frontier:
                        nxt = (
                            ((frontier & not_last) << 1)
                            | ((frontier & not_first) >> 1)
                            | (frontier << C)
                            | (frontier >> C)
                        ) & open_m & ~nreg
                        if not nxt:
                            break
                        nreg |= nxt
                        frontier = nxt
                    nkey = (nbm << 8) | ((nreg & -nreg).bit_length() - 1)
                    old = seen.get(nkey)
                    if old is not None and old <= ng:
                        continue
                    seen[nkey] = ng
                    f = ng + h
                    if f >= len(buckets):
                        buckets.extend(
                            [[] for _ in range(f - len(buckets) + 64)]
                        )
                    buckets[f].append((ng, nbm, nreg, nkey))
        cur_f += 1
    return -1


def solve_data(data):
    lines = data.split(b"\n")
    t = int(lines[0])
    idx = 1
    answers = []
    for _ in range(t):
        rc = lines[idx].split()
        idx += 1
        r = int(rc[0])
        c = int(rc[1])
        rows = lines[idx:idx + r]
        idx += r
        answers.append(str(solve_level(r, c, rows)))
    return ("\n".join(answers) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = solve_data(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        try:
            with open("/output/" + out_name, "wb") as fh:
                fh.write(out)
        except OSError:
            os.makedirs("/output", exist_ok=True)
            with open("/output/" + out_name, "wb") as fh:
                fh.write(out)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.buffer.write(solve_data(data))


if __name__ == "__main__":
    main()
