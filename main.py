import os

# Maze shortest path, tuned for least CPU in pure Python 3.13.
#
# Two engines, chosen per maze while the search is running:
#
# 1. Bitset BFS (the default).  The whole grid becomes one Python int,
#    one bit per cell, with the newline at each row end kept as a zero
#    bit so it acts as a wall column and moves can never wrap from one
#    row to the next.  One BFS level is then a handful of big-int
#    shifts/ORs executed in C:
#        frontier = ((f << 1) | (f >> 1) | (f << stride) | (f >> stride)) & avail
#    `avail` is the set of open cells not yet visited; because the new
#    frontier is always a subset of it, `avail ^= frontier` removes the
#    level just reached, which is cheaper than masking with ~visited.
#    The exit test is done once per chunk of 32 levels against the
#    cells visited in that chunk (avail_before ^ avail_after); only
#    the final chunk is replayed level by level to pin the exact
#    distance.  That saves one big-int AND on every level.
#
# 2. Bidirectional cell BFS (the escape hatch).  Bitset BFS costs the
#    same per level however narrow the frontier is, so a long
#    serpentine corridor or a perfect maze -- thousands of levels,
#    a frontier a few cells wide -- is far cheaper cell by cell,
#    where the cost is proportional to cells actually visited.
#    After 32 and 64 bitset levels we look at the frontier width:
#    if it is narrow for the grid size and not growing fast, we
#    abandon the bitset and restart with the cell search.  The cell
#    search expands the smaller frontier (biased toward the start
#    side, so a wall splitting the grid in two does not make it
#    explore both halves), which also makes an exit shut in a small
#    room die almost immediately.
#
# Before the main search, large mazes get a short probe outward from
# the exit: if the exit's region is small and enclosed, the probe
# frontier dies within a few levels and the answer is -1 without
# exploring the start's whole region.  The probe stops as soon as
# its frontier grows wide, so on an open grid it wastes only a
# handful of levels.
#
# Special cases handled directly: a grid with no walls at all is the
# Manhattan distance, and a single row or column is a straight line
# that either contains a wall or does not.

_TABLE = bytes.maketrans(b"#.\nSE", b"01011")
_NL_TABLE = bytes.maketrans(b"\n", b"#")


def _cell_solve(block, stride, start, exit_):
    """Bidirectional BFS over individual cells.

    The grid is padded with a wall row above and below; the newline
    column (translated to '#') walls off the left and right, so no
    neighbour index ever needs a bounds check.  Visited cells are
    marked in the grid copy itself: 1 for the start side, 2 for the
    exit side, '#' for walls, '.' for open and unvisited.

    Correctness of stopping at the first meeting, even though the
    two sides expand unevenly: before an expansion, if the shortest
    path were at most da + db, some cell on it would already be
    visited from both sides and the meeting would have been seen.
    So the shortest path is more than da + db; a meeting during the
    expansion shows a path of at most da + db + 1, hence exactly
    da + db + 1.
    """
    grid = bytearray(b"#" * stride + block.translate(_NL_TABLE) + b"#" * stride)
    start += stride
    exit_ += stride
    grid[start] = 1
    grid[exit_] = 2
    front_a = [start]
    front_b = [exit_]
    depth_a = 0
    depth_b = 0
    while front_a and front_b:
        # Expand the exit side only when its frontier is much the
        # smaller one; otherwise expand the start side.
        if len(front_b) * 4 < len(front_a):
            frontier, other, mark = front_b, 1, 2
            expanding_b = True
        else:
            frontier, other, mark = front_a, 2, 1
            expanding_b = False
        nxt = []
        append = nxt.append
        g = grid
        for pos in frontier:
            nb = pos - 1
            v = g[nb]
            if v == 46:  # '.'
                g[nb] = mark
                append(nb)
            elif v == other:
                return depth_a + depth_b + 1
            nb = pos + 1
            v = g[nb]
            if v == 46:
                g[nb] = mark
                append(nb)
            elif v == other:
                return depth_a + depth_b + 1
            nb = pos - stride
            v = g[nb]
            if v == 46:
                g[nb] = mark
                append(nb)
            elif v == other:
                return depth_a + depth_b + 1
            nb = pos + stride
            v = g[nb]
            if v == 46:
                g[nb] = mark
                append(nb)
            elif v == other:
                return depth_a + depth_b + 1
        if expanding_b:
            front_b = nxt
            depth_b += 1
        else:
            front_a = nxt
            depth_a += 1
    return -1


def _solve(block):
    if block.endswith(b"\n"):
        block = block[:-1]
    n = len(block)
    nl = block.find(10)
    if nl < 0:
        width = n
        stride = n + 1
        rows = 1
    else:
        width = nl
        stride = nl + 1
        rows = (n + 1) // stride
    start = block.find(83)  # 'S'
    exit_ = block.find(69)  # 'E'

    if rows == 1 or width == 1:
        # A straight line: blocked iff a wall lies between S and E.
        lo, hi = (start, exit_) if start < exit_ else (exit_, start)
        step = 1 if rows == 1 else stride
        if block[lo:hi:step].count(35):  # '#'
            return -1
        return (hi - lo) // step

    if not block.count(35):
        # No walls: shortest path is the Manhattan distance.
        sr, sc = divmod(start, stride)
        er, ec = divmod(exit_, stride)
        return abs(sr - er) + abs(sc - ec)

    # Bitset representation: first character is the most significant
    # bit, so cell i is bit (n - 1 - i).  Neighbours are +-1 and
    # +-stride in index, hence the same shifts on the frontier.
    open_cells = int(block.translate(_TABLE), 2)
    start_bit = 1 << (n - 1 - start)
    exit_bit = 1 << (n - 1 - exit_)

    if n >= 10000:
        # Probe outward from the exit, in chunks of 8 levels, while
        # its frontier stays narrow.  Death means no path; reaching
        # the start gives the exact distance by replaying the chunk.
        frontier = exit_bit
        avail = open_cells ^ frontier
        depth = 0
        for _ in range(3):
            saved_frontier, saved_avail, saved_depth = frontier, avail, depth
            for _ in range(8):
                if not frontier:
                    break
                depth += 1
                frontier = (
                    (frontier << 1)
                    | (frontier >> 1)
                    | (frontier << stride)
                    | (frontier >> stride)
                ) & avail
                avail ^= frontier
            if (saved_avail ^ avail) & start_bit:
                frontier, avail, depth = saved_frontier, saved_avail, saved_depth
                while True:
                    depth += 1
                    frontier = (
                        (frontier << 1)
                        | (frontier >> 1)
                        | (frontier << stride)
                        | (frontier >> stride)
                    ) & avail
                    if frontier & start_bit:
                        return depth
                    avail ^= frontier
            if not frontier:
                return -1
            if frontier.bit_count() > 96:
                break

    frontier = start_bit
    avail = open_cells ^ frontier
    depth = 0
    width_at_32 = 0
    while frontier:
        saved_frontier, saved_avail, saved_depth = frontier, avail, depth
        for _ in range(32):
            if not frontier:
                break
            depth += 1
            frontier = (
                (frontier << 1)
                | (frontier >> 1)
                | (frontier << stride)
                | (frontier >> stride)
            ) & avail
            avail ^= frontier
        if (saved_avail ^ avail) & exit_bit:
            # The exit was reached inside this chunk; replay it to
            # find the exact level.
            frontier, avail, depth = saved_frontier, saved_avail, saved_depth
            while True:
                depth += 1
                frontier = (
                    (frontier << 1)
                    | (frontier >> 1)
                    | (frontier << stride)
                    | (frontier >> stride)
                ) & avail
                if frontier & exit_bit:
                    return depth
                avail ^= frontier
        if not frontier:
            break
        # Frontier-width checks: a narrow, slow-growing frontier on
        # a large grid means many expensive bitset levels ahead and
        # few cells visited per level -- the cell search wins there.
        if depth == 32:
            width_at_32 = frontier.bit_count()
        elif depth == 64:
            width_now = frontier.bit_count()
            if width_now * 3000 < n and width_now < 2 * width_at_32 + 8:
                return _cell_solve(block, stride, start, exit_)
        elif depth % 128 == 0:
            if frontier.bit_count() * 6000 < n:
                return _cell_solve(block, stride, start, exit_)
    return -1


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = ""
    for entry in os.listdir(input_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(input_dir, name), "rb") as handle:
        data = handle.read()
    answers = [str(_solve(block)) for block in data.split(b"\n\n") if block.strip()]
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(output_dir, out_name), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
