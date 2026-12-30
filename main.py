# Search for the fewest pushes under a deadline with up to six dives before A*.
# I/O directories default to /input and /output. The process exits immediately once the answer file is written.
from itertools import islice
from os import environ, listdir, _exit
from operator import itemgetter
from time import perf_counter

BIT = list(map(1 .__lshift__, range(256)))
# dive attempts: bit0 rev order, bit1 rev dirs, bit2 alt asg
ATT = b'\x00\x01\x02\x05\x03\x04'
# 1000000 below = unreachable pull distance
# PERM3B/PAIR4: permutation tables as bytes, each byte is a goal index
PAIR4 = (b'\x00\x01\x02\x03', b'\x00\x02\x01\x03', b'\x00\x03\x01\x02',
         b'\x01\x02\x00\x03', b'\x01\x03\x00\x02', b'\x02\x03\x00\x01')
PERM3B = (b'\x00\x01\x02', b'\x00\x02\x01', b'\x01\x00\x02',
          b'\x01\x02\x00', b'\x02\x00\x01', b'\x02\x01\x00')
TR = (b'0000000000000000000000000000000000010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000', b'0000000000000000000000000000000000000000001000000000000000000000001000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000', b'0000000000000000000000000000000000000000001100000000000000000000000000010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000')


def cells_of(bm):
    out = []
    while bm:
        out.append((bm & -bm).bit_length() - 1)
        bm &= bm - 1
    return out


def assign_fast(k, rows_, tie=0):
    if k == 1:
        return rows_[0][0], (0,), [1]
    if k == 2:
        a, b = rows_
        v1 = a[0] + b[1]
        v2 = a[1] + b[0]
        if v1 < v2:
            return v1, (0, 1), [1, 2]
        if v2 < v1:
            return v2, (1, 0), [2, 1]
        return v1, (1, 0) if tie else (0, 1), [3, 3]
    if k == 3:
        a, b, c = rows_
        # first permutation always improves: entries <= 1000000
        best = 9999999
        for i, j, l in PERM3B:
            v = a[i] + b[j] + c[l]
            if v < best:
                best = v
                a0 = 1 << i
                a1 = 1 << j
                a2 = 1 << l
                asg = i, j, l
            elif v == best:
                a0 |= 1 << i
                a1 |= 1 << j
                a2 |= 1 << l
                if tie:
                    asg = i, j, l
        return best, asg, [a0, a1, a2]
    a, b, c, d = rows_
    best = 9999999  # same first-iteration argument as k == 3
    for i, j, m, n in PAIR4:
        p1 = a[i] + b[j]
        p2 = a[j] + b[i]
        p, pa, pb = (p1, i, j) if p1 <= p2 else (p2, j, i)
        q1 = c[m] + d[n]
        q2 = c[n] + d[m]
        q, pc2, pd = (q1, m, n) if q1 <= q2 else (q2, n, m)
        v = p + q
        if v < best:
            best = v
            asg = pa, pb, pc2, pd
            a0 = a1 = a2 = a3 = 0
        if v == best:
            if p1 == p:
                a0 |= 1 << i
                a1 |= 1 << j
            if p2 == p:
                a0 |= 1 << j
                a1 |= 1 << i
            if q1 == q:
                a2 |= 1 << m
                a3 |= 1 << n
            if q2 == q:
                a2 |= 1 << n
                a3 |= 1 << m
            if tie:
                asg = pa, pb, pc2, pd
    return best, asg, [a0, a1, a2, a3]


def flood(C, reg, open_m, need):
    # need=0: no open stand cell exists, truncated reg rejects all
    while (nxt := (reg << 1 | reg >> 1 | reg << C
                   | reg >> C) & open_m | reg) != reg and nxt & need != need:
        reg = nxt
    return nxt


def solve_level(N, C, data, cap_ms):
    walls, boxes, goal_mask = [int(data.translate(t)[::-1], 2) for t in TR]
    if boxes == goal_mask:
        return 0
    k = boxes.bit_count()  # graded levels: goals == boxes (RULES)
    player = max(data.rfind(80), data.rfind(43))
    full = BIT[N] - 1
    m = BIT[C] - 1
    open_all = full ^ walls
    fc = full // m

    fcl = fc << C - 1
    W = N + C + 2
    rep = ((1 << k * W) - 1) // (BIT[W] - 1)
    n0, n1, n2, n3 = [(full ^ x) * rep for x in
           (m << N - C | walls >> C, m | walls << C & full,
            fc | (walls & ~fcl) << 1,
            fcl | (walls & ~fc) >> 1)]
    frontier = 0
    for gi, goal in enumerate(cells_of(goal_mask)):
        frontier |= 1 << goal + gi * W
    stacked = [frontier]
    remaining = open_all * rep ^ frontier
    cells0 = cells_of(boxes)
    mat0 = [[1000000] * k for _ in cells0]
    target = boxes * rep
    dy = 0
    # expand all pull layers up front; stacked is then complete for rows_d
    while True:
        hit = frontier & target
        while hit:
            lsb = hit & -hit
            pos = lsb.bit_length() - 1
            mat0[cells0.index(pos % W)][pos // W] = dy
            hit -= lsb
            target -= lsb
        pred = (frontier << C & n0 | frontier >> C & n1 | frontier >> 1 & n2 | frontier << 1 & n3) & remaining
        if not pred:
            break
        remaining ^= pred
        stacked.append(frontier := pred)
        dy += 1

    h0, asg0, _ = assign_fast(k, mat0)
    if h0 >= 1000000:
        return -1
    dirs = -C, C, -1, 1
    rk = range(k)

    for ai in ATT if k > 1 else b'\0':
        asg = assign_fast(k, mat0, 1)[1] if ai & 4 else asg0
        cells = cells0[:]
        bm = boxes
        pl = player
        h = h0
        dcur = [mat0[i][asg[i]] for i in rk]
        while h:
            reg = None
            for i in rk[::1 - 2 * (ai & 1)]:
                cell = cells[i]
                want = dcur[i] - 1
                if want < 0:
                    continue
                lay = stacked[want] >> asg[i] * W
                for d in dirs[::1 - (ai & 2)]:
                    dest = cell + d
                    stand = cell - d
                    if not lay >> dest & 1 or BIT[dest] & bm or BIT[stand] & (walls | bm):
                        continue
                    if (reg := reg or flood(C, BIT[pl], open_all ^ bm, BIT[stand])) & BIT[stand]:
                        bm ^= BIT[cell] ^ BIT[dest]
                        cells[i] = dest
                        pl = cell
                        h -= 1
                        dcur[i] = want
                        break
                else:
                    continue
                break
            else:
                break
        if not h:
            return h0
    rows_d = [[1000000] * k for _ in range(N)]
    for dy, s_ in enumerate(stacked):
        for gi in rk:
            q = s_ & full
            s_ >>= W
            while q:
                rows_d[cell := q.bit_length() - 1][gi] = dy
                q ^= BIT[cell]
    moves = [None] * N

    bucket = [(0, boxes, player, h0)]
    nxt1 = []
    overflow = {}
    expanded = {}
    exp_get = expanded.get
    cur_f = h0
    pops = 0
    while bucket or nxt1 or overflow:
        while bucket:
            gcur, bm, pcell, h = bucket.pop()
            if exp_get(bm, 0) & BIT[pcell]:
                continue
            pops += 1
            if not pops & 31 and perf_counter() > cap_ms:
                        return cur_f
            cells = cells_of(bm)
            if h < 0:
                h = assign_fast(k, [rows_d[c] for c in cells])[0]
                if h >= 1000000:
                    continue
                if (f := gcur + h) > cur_f:
                    (nxt1 if f <= cur_f + 2 else overflow.setdefault(f, [])).append((gcur, bm, pcell, h))
                    continue
                if not h:
                    return gcur
            open_m = open_all ^ bm
            # wrap bits hit border walls (& open_m); superset need is safe
            reg = flood(C, BIT[pcell], open_m,
                        (bm << 1 | bm >> 1 | bm << C | bm >> C) & open_m)
            expanded[bm] = reg
            ng = gcur + 1
            for box, allowb in zip(cells, assign_fast(k, [rows_d[c] for c in cells])[2]):
                if (mv := moves[box]) is None:
                    mv = []
                    for d in dirs:
                        dest = box + d
                        stand = box - d
                        if BIT[stand] & walls:
                            continue
                        dm = 0
                        for gi, dc in enumerate(rows_d[box]):
                            if dc < 1000000:
                                d = rows_d[dest][gi] - dc
                                if d == -1:
                                    dm |= 1 << gi
                                if d < 99:
                                    dm |= 16
                        dm & 16 and mv.append((BIT[box] ^ BIT[dest], BIT[dest],
                                        BIT[stand], dm))
                    moves[box] = mv
                for xm, dbit, sbit, dm in mv:
                    if not sbit & reg or dbit & bm:
                        continue
                    nbm = bm ^ xm
                    if allowb & dm:
                        if h == 1:
                            return ng
                        if exp_get(nbm, 0) & BIT[box]:
                            continue
                        bucket.append((ng, nbm, box, h - 1))
                    else:
                        nxt1.append((ng, nbm, box, -1))
        cur_f += 2
        bucket = nxt1
        bucket[8:] and bucket.sort(key=itemgetter(0))
        nxt1 = overflow.pop(cur_f + 2, [])
        if overflow and not bucket + nxt1:
            cur_f = min(overflow) - 4
    return -1


d = environ.get("MAKEFUN_INPUT_DIR", "/input")
n = listdir(d)[0]
it = iter(open(d + "/" + n, "rb").read().split())
t = int(next(it))
start = perf_counter()
out = ""
for i in range(t, 0, -1):
    r, c = map(int, islice(it, 2))
    now = perf_counter()
    remaining = .32 - (now - start)
    out += str(solve_level(
        r * c, c, b"".join(islice(it, r)),
        now + min(.2, max(.001, remaining - .045 * (i - 1),
                       remaining / i)))) + "\n"
open(environ.get("MAKEFUN_OUTPUT_DIR", "/output") + "/"
     + n[:-3] + ".out", "wb").write(out.encode())

_exit(0)

