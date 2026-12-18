"""Shortest S-to-E distances for a batch of mazes, tuned for CPython 3.13.

Strategy, in the order a maze meets it:

* Degenerate shapes first.  A one-row or one-column maze is a straight
  line, a wall-free rectangle is its Manhattan distance, and neighbours
  are one step apart by definition -- none of these needs a search.
* A short outward probe from the exit on large grids.  An exit sealed
  inside a small pocket is exposed after a few expansions, sparing a
  walk over the start's entire region just to learn there is no path.
* Bitset BFS as the workhorse.  The grid is packed into a single int,
  one bit per byte of the input block; the newline ending each row
  packs to a zero bit, which doubles as a wall column, so horizontal
  shifts can never leak into the neighbouring row.  Expanding a whole
  BFS level is then four shifts, three ORs and one AND on big ints,
  all executed in C.  Levels run in chunks of 32 and the exit is only
  tested against the cells a chunk newly claimed; the chunk that
  claims it is replayed level by level to recover the exact depth.
  Unvisited open cells are maintained by XOR-ing each new frontier
  out of the pool, valid because a frontier is always a subset of it.
* A bidirectional cell-by-cell BFS as the escape hatch.  Bitset levels
  cost the same however thin the frontier is, so on serpentine
  corridors and perfect mazes -- thousands of levels, a handful of
  cells per level -- paying per visited cell is far cheaper.  When the
  frontier is still narrow and slow-growing at depth 64 (or very
  narrow at a later 128-level checkpoint), the bitset search is
  abandoned and the maze is re-solved cell by cell, always expanding
  the smaller side but with a bias toward the start, so a wall that
  splits the grid does not force exploring both halves.
"""

import os

# '#' and '\n' become 0 (blocked); '.', 'S' and 'E' become 1 (open).
_PACK_TABLE = bytes.maketrans(b"#.\nSE", b"01011")
# For the cell search the newline column is simply another wall.
_WALL_TABLE = bytes.maketrans(b"\n", b"#")


def _expand(frontier, unvisited, stride):
    """One BFS level: every unvisited cell touching ``frontier``."""
    return (
        (frontier << 1)
        | (frontier >> 1)
        | (frontier << stride)
        | (frontier >> stride)
    ) & unvisited



def _cell_distance(block, stride, start, goal):
    """Bidirectional BFS visiting one cell at a time.

    A wall row is padded above and below the grid and the newline
    column becomes wall, so every neighbour index is in range and no
    bounds check is ever needed.  Ownership is written into the grid
    copy itself: byte 1 for cells claimed from the start, byte 2 for
    cells claimed from the goal, '#' for walls, '.' still unclaimed.

    Stopping at the first meeting is exact even though the sides take
    uneven numbers of steps: had a path of length at most
    depth_start + depth_goal existed, one of its cells would already
    be claimed from both sides and the meeting would have surfaced
    earlier, while a meeting during this expansion exhibits a path of
    length depth_start + depth_goal + 1.
    """
    field = bytearray(
        b"#" * stride + block.translate(_WALL_TABLE) + b"#" * stride
    )
    start += stride
    goal += stride
    field[start] = 1
    field[goal] = 2
    frontiers = [[start], [goal]]
    depths = [0, 0]
    while frontiers[0] and frontiers[1]:
        # Grow the goal side only when it is much the smaller frontier;
        # otherwise keep pushing from the start.
        side = 1 if len(frontiers[1]) * 4 < len(frontiers[0]) else 0
        mine = side + 1
        theirs = 2 - side
        upcoming = []
        push = upcoming.append
        total = depths[0] + depths[1] + 1
        for pos in frontiers[side]:
            nb = pos - stride
            cell = field[nb]
            if cell == 46:  # '.'
                field[nb] = mine
                push(nb)
            elif cell == theirs:
                return total
            nb = pos + stride
            cell = field[nb]
            if cell == 46:
                field[nb] = mine
                push(nb)
            elif cell == theirs:
                return total
            nb = pos - 1
            cell = field[nb]
            if cell == 46:
                field[nb] = mine
                push(nb)
            elif cell == theirs:
                return total
            nb = pos + 1
            cell = field[nb]
            if cell == 46:
                field[nb] = mine
                push(nb)
            elif cell == theirs:
                return total
        frontiers[side] = upcoming
        depths[side] += 1
    return -1


def _probe_from_goal(open_cells, stride, start_bit, goal_bit):
    """Scout outward from the goal for at most 24 bitset levels.

    Returns the exact distance if the scout reaches the start, -1 if
    its frontier dies out (the goal is sealed in, so no path exists),
    or None when the frontier grows wide and the main search should
    simply take over -- the few levels spent are then the only waste.
    """
    frontier = goal_bit
    unvisited = open_cells ^ frontier
    depth = 0
    expand = _expand  # local binding: one global lookup saved per level
    for _chunk in range(3):
        checkpoint = (frontier, unvisited, depth)
        for _level in range(8):
            if not frontier:
                break
            depth += 1
            frontier = expand(frontier, unvisited, stride)
            unvisited ^= frontier
        if (checkpoint[1] ^ unvisited) & start_bit:
            # Reached inside this chunk: replay it for the exact depth.
            frontier, unvisited, depth = checkpoint
            while True:
                depth += 1
                frontier = expand(frontier, unvisited, stride)
                if frontier & start_bit:
                    return depth
                unvisited ^= frontier
        if not frontier:
            return -1
        if frontier.bit_count() > 96:
            break
    return None


def _bitset_distance(block, size, stride, start, goal, open_cells):
    """Chunked bitset BFS from the start, with the narrow escape hatch."""
    # The first byte is the most significant bit, so byte i of the
    # block is bit (size - 1 - i); index neighbours +-1 and +-stride
    # are therefore the same shifts on a frontier.
    start_bit = 1 << (size - 1 - start)
    goal_bit = 1 << (size - 1 - goal)
    if size >= 10000:
        verdict = _probe_from_goal(open_cells, stride, start_bit, goal_bit)
        if verdict is not None:
            return verdict
    frontier = start_bit
    unvisited = open_cells ^ frontier
    depth = 0
    width_at_32 = 0
    expand = _expand
    while frontier:
        checkpoint = (frontier, unvisited, depth)
        for _level in range(32):
            if not frontier:
                break
            depth += 1
            frontier = expand(frontier, unvisited, stride)
            unvisited ^= frontier
        if (checkpoint[1] ^ unvisited) & goal_bit:
            frontier, unvisited, depth = checkpoint
            while True:
                depth += 1
                frontier = expand(frontier, unvisited, stride)
                if frontier & goal_bit:
                    return depth
                unvisited ^= frontier
        if not frontier:
            break
        # Width checkpoints: a thin, slow-growing frontier on a big
        # grid promises many expensive bitset levels visiting few
        # cells each, which is exactly where the cell search wins.
        if depth == 32:
            width_at_32 = frontier.bit_count()
        elif depth == 64:
            width_now = frontier.bit_count()
            if width_now * 3000 < size and width_now < 2 * width_at_32 + 8:
                return _cell_distance(block, stride, start, goal)
        elif depth % 128 == 0 and frontier.bit_count() * 6000 < size:
            return _cell_distance(block, stride, start, goal)
    return -1


def _distance(block):
    """Shortest-path length for one maze block, or -1 if unreachable."""
    if block.endswith(b"\n"):
        block = block[:-1]
    size = len(block)
    first_newline = block.find(10)
    if first_newline < 0:
        width, stride, rows = size, size + 1, 1
    else:
        width = first_newline
        stride = first_newline + 1
        rows = (size + 1) // stride
    start = block.find(83)  # 'S'
    goal = block.find(69)  # 'E'

    if rows == 1 or width == 1:
        # A straight line, blocked exactly when a wall sits between
        # the two markers along it.
        near, far = (start, goal) if start < goal else (goal, start)
        step = 1 if rows == 1 else stride
        if block[near:far:step].count(35):  # '#'
            return -1
        return (far - near) // step

    start_row, start_col = divmod(start, stride)
    goal_row, goal_col = divmod(goal, stride)
    manhattan = abs(start_row - goal_row) + abs(start_col - goal_col)
    if manhattan == 1:
        return 1
    if not block.count(35):
        return manhattan

    open_cells = int(block.translate(_PACK_TABLE), 2)
    return _bitset_distance(block, size, stride, start, goal, open_cells)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        payload = handle.read()
    answers = [
        str(_distance(part)) for part in payload.split(b"\n\n") if part.strip()
    ]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
