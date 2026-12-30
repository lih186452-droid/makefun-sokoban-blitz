# Sokoban Blitz Push Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)

The solver shares about 0.32 seconds across the file and sets a deadline for each level. It estimates the fewest pushes by matching boxes to goals using distances computed backward from each goal. Up to six greedy dives try to reach that estimate by varying box order, push direction and how ties are broken. Single-box levels use one dive. If the dives stall, A* searches by the number of pushes made plus the estimated number remaining. At the deadline, A* returns its current lower bound, which may underestimate the minimum. The process exits immediately after writing the output to skip interpreter teardown.

## Run

Use Python 3.13 with the standard library only. Place a single `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`). The solver writes the matching `.out` file to an existing `MAKEFUN_OUTPUT_DIR` (default `/output`), with one integer per level.

```sh
MAKEFUN_INPUT_DIR=./input MAKEFUN_OUTPUT_DIR=./output python3 main.py
```
