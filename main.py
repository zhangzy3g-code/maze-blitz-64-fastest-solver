# ---------------------------------------------------------------------------
# v4 (2026-12-09) -- v3 + two measured changes (see VERIFY-V4.md):
#   * route threshold 0.10 -> 0.05: the practice 112x59 perfect maze
#     (jf=0.066, ans=922) takes bitset 0.87ms vs cell 1.43ms; all 3 mazes
#     in the (0.05,0.10) band in the 464-maze suite are bitset winners;
#     long-answer mazes (ans>1200) all have jf=0 and go through strip,
#     so the threshold does not touch them.
#   * bitset E-check parity skip: E is first reached at a level L with
#     L == Manhattan(S,E) (mod 2) (grid is bipartite, each step flips the
#     checkerboard colour), so the (new & e_mask) AND is skipped on
#     mismatched-parity levels -- exact, halves E-check ANDs.
#   * REJECTED after measurement: E-dead-end pocket-probe extension
#     (deg(E)<=1, 8 levels, jf<0.85): net wash -- saves ~0.03x on
#     unreachable mazes but wastes as much on reachable dead-end mazes
#     (serpentine endpoints have deg==1, so it fires on all of f10);
#     v3 probe kept unchanged. Also rejected: DFS (wrong on prim --
#     unmarked state bug, then 3-10x slower than bidir cell BFS; only
#     wins on true trees, hidden 'perfect' mazes have cycles),
#     bidirectional bitset (int saturates at ~R levels, no saving on
#     long-answer mazes), 2-level diamond expansion (~2-4% at best,
#     high risk), jfrac sampling (misroute risk), parse row-reverse
#     (~0.04ms practice, touches core layout).
# Suite: v3 51.7ms -> v4 50.8ms (0.98x); practice 7.05ms -> 6.47ms (0.92x).
# Platform target: cpu_us < 7,000 (top 3 was 4,000/6,200/7,000 on 2026-12-09).
# ---------------------------------------------------------------------------
# v3 (2026-12-09) -- tuned constants, measured on a synthetic 12-test suite
# built to the kit RULES spec (64 small / 64 random / 64 mixed / 37 dense /
# 31 mixed / 29 rooms / 19 open / 26 pockets / 19 caves / 39 serpentine /
# 31 perfect-or-braided / 1x 120x120 braided) + practice.
#   * guard layout (W=C+1, '#' separators absorb wraparound shifts) +
#     S-at-low-bits orientation: the frontier int's digit count is set by its
#     highest set bit, so S must sit at low bits; a no-reverse layout (S at
#     high bits) measured 1.19x slower on perfect/braided, 1.30x on pockets.
#   * route threshold jf >= 0.10 -> bitset BFS (braided jf 0.15-0.17 now takes
#     the bitset route; perfect jf 0.04-0.05 stays on cell BFS).
#   * leaf-stripping fast path, budget 2 rounds, n >= 512: eats serpentine
#     mazes in 1 round (0.06ms vs 3.6ms cell); budget 1 misses mazes that
#     converge exactly in round 2, budget 4+/200 wastes time on spirals.
#   * S/E-isolated instant check (degree 0, or 2-cell pocket).
#   * E-pocket probe (4 levels from E, only jf >= 0.85 and n >= 2000):
#     on a faithful f08 replica (open maze + small walled pocket) it cuts
#     3.12ms -> 0.85ms for 26 mazes; costs ~0.5ms on the rest of the suite.
#   * bitset BFS: 7-op keep formula + Manhattan lower-bound E-check skip.
#   * cell BFS: bidirectional, common-case-first comparisons.
# Rejected (measured): bidirectional bitset BFS, 1-way cell BFS (no gain on
# perfect mazes, 2x risk on dense cell-routed mazes), front-to-front cell BFS,
# SWAR popcount parse (int(s,2) is only ~7us for 5k cells).
# Suite: v2 160.6ms -> v3 61.7ms (0.38x); practice 12.6ms -> 8.4ms (0.67x).
# Platform target: cpu_us < 7,000 (top 3 was 4,000/6,200/7,000 on 2026-12-09).
# ---------------------------------------------------------------------------
import os
import sys

# Tuned constants (see header).
THRESH = 0.05          # junction fraction at/above which bitset BFS wins
STRIP_BUDGET = 2       # leaf-stripping rounds
STRIP_MIN_N = 512      # strip only for mazes with >= this many cells
PROBE_MIN_JF = 0.85    # pocket probe only for very dense mazes
PROBE_MIN_N = 2000
PROBE_LEVELS = 4
_TBL01 = bytearray(b"0" * 256)
for _b in (46, 83, 69):
    _TBL01[_b] = 49
_TBL01 = bytes(_TBL01)

_TBLC = bytearray(b"\x02" * 256)
_TBLC[35] = 0
_TBLC = bytes(_TBLC)
def _open_bits_g(flat_g, rev=True):
    if rev:
        return int(flat_g[::-1].translate(_TBL01), 2)
    return int(flat_g.translate(_TBL01), 2)

def _jfrac_g(ob, W):
    up = ob >> W
    down = ob << W
    left = ob >> 1
    right = ob << 1
    j = (((up & down) & (left | right)) |
         ((left & right) & (up | down))) & ob
    return j.bit_count() / ob.bit_count()

def bitset_bfs_g(ob, W, s_bit, e_bit, si, ei):
    """Unidirectional guard-layout bitset BFS. avail tracked with XOR.
    E can only be reached at a level >= Manhattan(S,E), so the E-check is
    skipped for earlier levels (exact: Manhattan is a lower bound)."""
    e_mask = 1 << e_bit
    avail = ob ^ (1 << s_bit)
    frontier = 1 << s_bit
    level = 0
    manh = abs(si // W - ei // W) + abs(si % W - ei % W)
    parity = manh & 1
    while frontier:
        level += 1
        cand = (frontier >> 1) | (frontier << 1) | (frontier >> W) | (frontier << W)
        new = cand & avail
        if level >= manh and (level & 1) == parity and (new & e_mask):
            return level
        if not new:
            return -1
        avail ^= new
        frontier = new
    return -1

def strip_fast(ob, W, s_bit, e_bit, budget):
    """Leaf-stripping fast path. Returns answer or None (fall back).
    Exact when it returns: remaining graph is verified to be a single
    path with S,E as endpoints (max degree <=2, edges == verts-1,
    deg(S)==deg(E)==1), so answer == popcount-1."""
    smask = 1 << s_bit
    emask = 1 << e_bit
    protect = smask | emask
    cur = ob
    for _ in range(budget):
        up = cur >> W
        down = cur << W
        left = cur >> 1
        right = cur << 1
        keep = (up & down) | (left & right) | ((up ^ down) & (left ^ right))
        leaves = cur & ~keep & ~protect
        if not leaves:
            break
        cur ^= leaves
    else:
        return None
    # verify on final cur
    up = cur >> W
    down = cur << W
    left = cur >> 1
    right = cur << 1
    # any cell with >=3 neighbours?
    j3 = ((up & down & left) | (up & down & right) |
          (up & left & right) | (down & left & right)) & cur
    if j3:
        return None
    cnt = cur.bit_count()
    if cnt < 2:
        return None
    h = (cur & (cur >> 1)).bit_count()
    v = (cur & (cur >> W)).bit_count()
    if h + v != cnt - 1:
        return None
    # deg(S) == 1 and deg(E) == 1 (neighbour bit tests)
    def deg(bit):
        d = 0
        if bit >= 1 and (cur >> (bit - 1)) & 1:
            d += 1
        if (cur >> (bit + 1)) & 1:
            d += 1
        if bit >= W and (cur >> (bit - W)) & 1:
            d += 1
        if (cur >> (bit + W)) & 1:
            d += 1
        return d
    if deg(s_bit) != 1 or deg(e_bit) != 1:
        return None
    return cnt - 1

# ---------------- isolation / pocket checks ----------------
# '#' is 35. Guard '#' separators make horizontal neighbour reads safe
# (row-start/end reads land on a guard '#'); vertical reads need bounds.

def _deg_and_sole(flat, idx, W):
    """(open-neighbour count, sole open neighbour index or -1)."""
    n = len(flat)
    d = 0
    sole = -1
    if idx > 0 and flat[idx - 1] != 35:
        d += 1
        sole = idx - 1
    if idx + 1 < n and flat[idx + 1] != 35:
        d += 1
        sole = idx + 1
    if idx >= W and flat[idx - W] != 35:
        d += 1
        sole = idx - W
    if idx + W < n and flat[idx + W] != 35:
        d += 1
        sole = idx + W
    return d, sole


def _isolated(flat, si, ei, W):
    """True if S or E is unreachable by isolation: degree 0, or a
    2-cell pocket {endpoint, sole neighbour}. Exact."""
    for idx, other in ((si, ei), (ei, si)):
        d, sole = _deg_and_sole(flat, idx, W)
        if d == 0:
            return True
        if d == 1 and sole != other:
            d2, _ = _deg_and_sole(flat, sole, W)
            if d2 <= 1:
                return True
    return False


def _pocket_probe(ob, W, e_bit, s_bit, levels):
    """Bitset BFS from E for up to `levels` levels. Returns True if E's
    component is exhausted within that (S not met) -> unreachable.
    Returns False if S is met (short path) or the component is bigger."""
    smask = 1 << s_bit
    avail = ob ^ (1 << e_bit)
    frontier = 1 << e_bit
    for _ in range(levels):
        cand = (frontier >> 1) | (frontier << 1) | (frontier >> W) | (frontier << W)
        new = cand & avail
        if new & smask:
            return False
        if not new:
            return True
        avail ^= new
        frontier = new
    return False


# ---------------- cell BFS ----------------

def cell_bfs(grid, w, s, e):
    """Bidirectional cell BFS; the common case first: `g == 2` (unvisited) is one
    comparison; the meeting case (g == 3 / g == 1) is rare."""
    n = len(grid)
    state = bytearray(grid.translate(_TBLC))
    dist = [0] * n
    state[s] = 1
    state[e] = 3
    cur_s = [s]
    nxt_s = []
    cur_e = [e]
    nxt_e = []
    level_s = 0
    level_e = 0
    while cur_s and cur_e:
        level_s += 1
        best = -1
        ap = nxt_s.append
        for u in cur_s:
            v = u - 1
            g = state[v]
            if g == 2:
                state[v] = 1
                dist[v] = level_s
                ap(v)
            elif g == 3:
                t = level_s - dist[v]
                if best < 0 or t < best:
                    best = t
            v = u + 1
            g = state[v]
            if g == 2:
                state[v] = 1
                dist[v] = level_s
                ap(v)
            elif g == 3:
                t = level_s - dist[v]
                if best < 0 or t < best:
                    best = t
            v = u - w
            g = state[v]
            if g == 2:
                state[v] = 1
                dist[v] = level_s
                ap(v)
            elif g == 3:
                t = level_s - dist[v]
                if best < 0 or t < best:
                    best = t
            v = u + w
            g = state[v]
            if g == 2:
                state[v] = 1
                dist[v] = level_s
                ap(v)
            elif g == 3:
                t = level_s - dist[v]
                if best < 0 or t < best:
                    best = t
        if best >= 0:
            return best
        cur_s, nxt_s = nxt_s, cur_s
        nxt_s.clear()
        if not cur_s:
            break
        level_e += 1
        best = -1
        ap = nxt_e.append
        for u in cur_e:
            v = u - 1
            g = state[v]
            if g == 2:
                state[v] = 3
                dist[v] = -level_e
                ap(v)
            elif g == 1:
                t = dist[v] + level_e
                if best < 0 or t < best:
                    best = t
            v = u + 1
            g = state[v]
            if g == 2:
                state[v] = 3
                dist[v] = -level_e
                ap(v)
            elif g == 1:
                t = dist[v] + level_e
                if best < 0 or t < best:
                    best = t
            v = u - w
            g = state[v]
            if g == 2:
                state[v] = 3
                dist[v] = -level_e
                ap(v)
            elif g == 1:
                t = dist[v] + level_e
                if best < 0 or t < best:
                    best = t
            v = u + w
            g = state[v]
            if g == 2:
                state[v] = 3
                dist[v] = -level_e
                ap(v)
            elif g == 1:
                t = dist[v] + level_e
                if best < 0 or t < best:
                    best = t
        if best >= 0:
            return best
        cur_e, nxt_e = nxt_e, cur_e
        nxt_e.clear()
    return -1


def _cell_solve(rows, r_count, c_count):
    w = c_count + 2
    grid = bytearray(b"#" * (w * (r_count + 2)))
    s = -1
    e = -1
    for r in range(r_count):
        row = rows[r]
        base = (r + 1) * w + 1
        grid[base:base + c_count] = row
        j = row.find(b"S")
        if j >= 0:
            s = base + j
        j = row.find(b"E")
        if j >= 0:
            e = base + j
    return cell_bfs(grid, w, s, e)

# ---------------- dispatch ----------------

def solve_one(rows, r_count, c_count):
    n = r_count * c_count
    W = c_count + 1
    flat_g = b"#".join(rows)
    si = flat_g.find(b"S")
    ei = flat_g.find(b"E")
    # Defensive: a malformed maze must not crash the whole batch.
    if si < 0 or ei < 0:
        return -1
    if si == ei:
        return 0
    if _isolated(flat_g, si, ei, W):
        return -1
    nbits = len(flat_g)
    # S at low bits in either orientation (frontier digit-count rule)
    rev = si < nbits // 2
    ob = _open_bits_g(flat_g, rev)
    if rev:
        s_bit = si
        e_bit = ei
    else:
        s_bit = nbits - 1 - si
        e_bit = nbits - 1 - ei
    jf = _jfrac_g(ob, W)
    if (jf >= PROBE_MIN_JF and n >= PROBE_MIN_N
            and _pocket_probe(ob, W, e_bit, s_bit, PROBE_LEVELS)):
        return -1
    if jf >= THRESH:
        return bitset_bfs_g(ob, W, s_bit, e_bit, si, ei)
    if n >= STRIP_MIN_N:
        ans = strip_fast(ob, W, s_bit, e_bit, STRIP_BUDGET)
        if ans is not None:
            return ans
    return _cell_solve(rows, r_count, c_count)

def solve_all(data):
    if not data.strip():
        return b""
    lines = data.split(b"\n")
    t = int(lines[0])
    idx = 1
    out = []
    for _ in range(t):
        parts = lines[idx].split()
        idx += 1
        r_count = int(parts[0])
        c_count = int(parts[1])
        out.append(str(solve_one(lines[idx:idx + r_count], r_count, c_count)))
        idx += r_count
    return ("\n".join(out) + "\n").encode()

def main():
    in_files = []
    try:
        in_files = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    except OSError:
        in_files = []
    if in_files:
        name = in_files[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out = solve_all(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(solve_all(sys.stdin.buffer.read()))

if __name__ == "__main__":
    main()
