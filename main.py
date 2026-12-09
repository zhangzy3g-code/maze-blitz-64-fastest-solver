"""64-Maze Blitz: fastest exact shortest-path solver for batches of grid mazes.

Reads one batch (T mazes) and writes one answer line per maze: the fewest
4-directional steps from 'S' to 'E', or -1 when unreachable.

Modes (per the competition rules):
  * grading: /input holds exactly one <id>.in file; answers go to
    /output/<id>.out. Standard input is closed and standard output is not
    read in grading, so the file mode is tried first.
  * sample check: no /input file present; read stdin, write stdout.

Algorithm (v2 hybrid, per maze):
  * Build the open-cell bit int (bit i = cell i open) with a C-level
    translate + int(s, 2) parse, and the junction fraction: the share of
    open cells with >= 3 open neighbours, from ~11 whole-grid bit ops.
  * Junction fraction >= 0.30 -> whole-grid bitset BFS (unidirectional,
    exact): one Python int per frontier, neighbours by shifts. On wide
    frontiers (open / rooms / cave / dense / pocket shapes) this is ~5x
    faster than per-cell BFS because a whole layer costs a handful of
    big-int ops instead of one Python step per cell.
  * Otherwise -> optimised per-cell bidirectional BFS (single state
    bytearray: 0 wall, 1 S-side, 2 unvisited, 3 E-side; one signed
    distance list). Used for corridor shapes (serpentine / perfect /
    spiral), where bitset BFS would pay a whole-grid int op per layer
    for thousands of layers while the frontier is 1-2 cells wide.
  * Meeting rule (cell path): expand one full level per side in turn;
    within a level collect every meeting and return the minimum total
    (returning on the first meeting inside a level can overshoot).
  * The padded border removes all bounds checks in the cell path;
    neighbours of an open cell are always in range.
"""

import os
import sys

# translate table for the open-bit int: '.' 'S' 'E' -> '1', everything else -> '0'
_TBL01 = bytearray(b"0" * 256)
for _b in (46, 83, 69):
    _TBL01[_b] = 49
_TBL01 = bytes(_TBL01)

# translate table for the cell-BFS state: default open -> 2, '#' -> 0 (wall)
_TBLC = bytearray(b"\x02" * 256)
_TBLC[35] = 0
_TBLC = bytes(_TBLC)

JTHRESH = 0.30
_MASK_CACHE = {}


def _masks(n, c_count):
    """(not_first_col, not_last_col) bit masks for an n-bit grid of width c."""
    key = (n, c_count)
    m = _MASK_CACHE.get(key)
    if m is None:
        full = (1 << n) - 1
        first_col = full // ((1 << c_count) - 1)  # bits 0, C, 2C, ...
        last_col = first_col << (c_count - 1)
        m = (full ^ first_col, full ^ last_col)
        _MASK_CACHE[key] = m
    return m


def _open_bits(flat):
    """flat: maze rows concatenated, no newlines. Returns int, bit i = cell i open."""
    return int(flat[::-1].translate(_TBL01), 2)


def _jfrac(openbits, n, c_count):
    """Fraction of open cells with >= 3 open neighbours (junction density)."""
    not_first, not_last = _masks(n, c_count)
    up = openbits >> c_count
    down = (openbits << c_count) & ((1 << n) - 1)
    left = (openbits << 1) & not_first
    right = (openbits >> 1) & not_last
    j = ((up & down & left) | (up & down & right) |
         (up & left & right) | (down & left & right)) & openbits
    return j.bit_count() / openbits.bit_count()


def bitset_bfs(openbits, n, c_count, s, e):
    """Unidirectional bitset BFS. Returns steps S->E, or -1."""
    not_first, not_last = _masks(n, c_count)
    e_mask = 1 << e
    visited = 1 << s
    frontier = visited
    level = 0
    while frontier:
        level += 1
        cand = ((frontier << 1) & not_first) | ((frontier >> 1) & not_last) | \
               (frontier << c_count) | (frontier >> c_count)
        new = cand & openbits & ~visited
        if new & e_mask:
            return level
        if not new:
            return -1
        visited |= new
        frontier = new
    return -1


def cell_bfs(grid, w, s, e):
    """Bidirectional per-cell BFS on a flat grid padded with walls.

    state: 0 wall, 1 S-side, 2 unvisited open, 3 E-side.
    dist: one signed int list, +d for S-side, -d for E-side.
    """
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
            if g >= 2:
                if g == 2:
                    state[v] = 1
                    dist[v] = level_s
                    ap(v)
                else:
                    t = level_s - dist[v]
                    if best < 0 or t < best:
                        best = t
            v = u + 1
            g = state[v]
            if g >= 2:
                if g == 2:
                    state[v] = 1
                    dist[v] = level_s
                    ap(v)
                else:
                    t = level_s - dist[v]
                    if best < 0 or t < best:
                        best = t
            v = u - w
            g = state[v]
            if g >= 2:
                if g == 2:
                    state[v] = 1
                    dist[v] = level_s
                    ap(v)
                else:
                    t = level_s - dist[v]
                    if best < 0 or t < best:
                        best = t
            v = u + w
            g = state[v]
            if g >= 2:
                if g == 2:
                    state[v] = 1
                    dist[v] = level_s
                    ap(v)
                else:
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


def solve_one(rows, r_count, c_count):
    """Solve one maze given its R row byte-strings."""
    flat = b"".join(rows)
    n = r_count * c_count
    si = flat.find(b"S")
    ei = flat.find(b"E")
    openbits = _open_bits(flat)
    if _jfrac(openbits, n, c_count) >= JTHRESH:
        return bitset_bfs(openbits, n, c_count, si, ei)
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


def solve_all(data):
    """Solve a whole batch; returns the answer bytes (one line per maze)."""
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
