# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/jmjuve/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/jmjuve/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

A Python 3.13 program (`main.py`, standard library only) that reads the
mazes in `/input/<id>.in` — several grids separated by one empty line —
and writes one shortest-path length per maze to `/output/<id>.out`,
or `-1` when the exit cannot be reached.

## How it is fast

Two engines, chosen per maze while the search runs:

- **Bitset BFS** (default). The grid becomes one Python int, one bit
  per cell, with each row's newline kept as a zero bit so it walls off
  row ends and moves never wrap. One BFS level is a few big-int
  shifts and ORs in C. The exit test runs once per 32-level chunk
  against the cells visited in that chunk; only the final chunk is
  replayed to pin the exact distance.
- **Bidirectional cell BFS** (escape hatch). Bitset levels cost the
  same however narrow the frontier is, so long serpentine corridors
  and perfect mazes are cheaper cell by cell. If the frontier is
  still narrow and slow-growing after 64 levels, the search restarts
  cell by cell, expanding the smaller frontier (biased toward the
  start, so a wall splitting the grid does not force exploring both
  halves).

Large mazes also get a short probe outward from the exit first: an
exit shut in a small room is detected in a few levels instead of
after exploring the start's whole region. Wall-free grids answer
with the Manhattan distance directly, and single rows/columns are
checked as straight lines.

Verified against all three public examples (brief, edges, practice)
and fuzzed against a plain BFS on hundreds of random small grids.
