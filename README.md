# Shortest Path Blitz: Fastest Solver Wins

[![make.fun bounty](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![make.fun rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/Hagai17/shortest-path-dec09/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![make.fun reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/Hagai17/shortest-path-dec09/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

A Python 3.13 single-source shortest path solver for large sparse directed
graphs with non-negative integer weights. It reads the one case file in
`/input/` and writes one exact answer per query to `/output/`, with `-1`
for unreachable targets.

## Approach

- One Dijkstra search per distinct query source, stopping as soon as every
  distinct target of that source is settled.
- Edges and heap entries are packed into single integers
  (`(weight << 15) | head`, `(distance << 15) | node`; node ids fit in
  15 bits), so the hot loops never allocate or compare tuples.
  Distances stay exact Python integers, past 2^53 included.
- When the largest edge weight is at most 64, a circular-bucket Dial
  search replaces the binary heap; if distances run far beyond the node
  count, the queue is handed over to a heap instead of scanning buckets.
- With many distinct sources, distances live in a dict so no fresh
  N-entry list is built for each of hundreds of small searches.
- Very large query lists are deduplicated by (source, target) pair and
  answered from a cache; an edgeless graph is answered directly.

## Verification

Checked against all four public examples from the kit (including the
practice case) and against an independent heapq reference on synthetic
random, chain, many-ties, grid, fan-out, many-source and repeated-query
graphs, plus hundreds of small random graphs with zero weights,
self-loops, parallel edges and unreachable targets.
