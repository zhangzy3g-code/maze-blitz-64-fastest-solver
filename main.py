"""64-Maze Blitz: fastest exact shortest-path solver for batches of grid mazes.

Reads one batch (T mazes) and writes one answer line per maze: the fewest
4-directional steps from 'S' to 'E', or -1 when unreachable.

Modes (per the competition rules):
  * grading: /input holds exactly one <id>.in file; answers go to
    /output/<id>.out. Standard input is closed and standard output is not
    read in grading, so the file mode is tried first.
  * sample check: no /input file present; read stdin, write stdout.

Algorithm: bidirectional breadth-first search over a flat grid padded with
walls, expanding one full level from each side in turn. Within one level
expansion every meeting with the other side is collected and the minimum
total is returned after the level finishes (returning on the first meeting
found inside a level can overshoot: a meeting found later in the same level,
or by the other side in the same round, can be shorter). The padded border
removes all bounds checks: neighbours of an open cell are always in range.
"""

import os
import sys

WALL = 35  # ord('#')


def shortest(grid, w, s, e):
    """Shortest S->E steps on padded flat grid `grid` (bytes-like, '#' walls).

    `w` is the padded row width; `s`, `e` are flat indices. Returns -1 when
    unreachable.
    """
    n = len(grid)
    dist_s = [0] * n
    dist_e = [0] * n
    seen_s = bytearray(n)
    seen_e = bytearray(n)
    seen_s[s] = 1
    seen_e[e] = 1
    front_s = [s]
    front_e = [e]
    level_s = 0
    level_e = 0
    while front_s and front_e:
        # Expand one level from S.
        level_s += 1
        nxt = []
        best = -1
        for u in front_s:
            v = u - 1
            if grid[v] != WALL:
                if seen_e[v]:
                    t = level_s + dist_e[v]
                    if best < 0 or t < best:
                        best = t
                elif not seen_s[v]:
                    seen_s[v] = 1
                    dist_s[v] = level_s
                    nxt.append(v)
            v = u + 1
            if grid[v] != WALL:
                if seen_e[v]:
                    t = level_s + dist_e[v]
                    if best < 0 or t < best:
                        best = t
                elif not seen_s[v]:
                    seen_s[v] = 1
                    dist_s[v] = level_s
                    nxt.append(v)
            v = u - w
            if grid[v] != WALL:
                if seen_e[v]:
                    t = level_s + dist_e[v]
                    if best < 0 or t < best:
                        best = t
                elif not seen_s[v]:
                    seen_s[v] = 1
                    dist_s[v] = level_s
                    nxt.append(v)
            v = u + w
            if grid[v] != WALL:
                if seen_e[v]:
                    t = level_s + dist_e[v]
                    if best < 0 or t < best:
                        best = t
                elif not seen_s[v]:
                    seen_s[v] = 1
                    dist_s[v] = level_s
                    nxt.append(v)
        if best >= 0:
            return best
        front_s = nxt
        if not front_s:
            break
        # Expand one level from E.
        level_e += 1
        nxt = []
        best = -1
        for u in front_e:
            v = u - 1
            if grid[v] != WALL:
                if seen_s[v]:
                    t = dist_s[v] + level_e
                    if best < 0 or t < best:
                        best = t
                elif not seen_e[v]:
                    seen_e[v] = 1
                    dist_e[v] = level_e
                    nxt.append(v)
            v = u + 1
            if grid[v] != WALL:
                if seen_s[v]:
                    t = dist_s[v] + level_e
                    if best < 0 or t < best:
                        best = t
                elif not seen_e[v]:
                    seen_e[v] = 1
                    dist_e[v] = level_e
                    nxt.append(v)
            v = u - w
            if grid[v] != WALL:
                if seen_s[v]:
                    t = dist_s[v] + level_e
                    if best < 0 or t < best:
                        best = t
                elif not seen_e[v]:
                    seen_e[v] = 1
                    dist_e[v] = level_e
                    nxt.append(v)
            v = u + w
            if grid[v] != WALL:
                if seen_s[v]:
                    t = dist_s[v] + level_e
                    if best < 0 or t < best:
                        best = t
                elif not seen_e[v]:
                    seen_e[v] = 1
                    dist_e[v] = level_e
                    nxt.append(v)
        if best >= 0:
            return best
        front_e = nxt
    return -1


def solve_one(rows, r_count, c_count):
    """Solve one maze given its R row byte-strings."""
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
    return shortest(grid, w, s, e)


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
