# Sokoban Blitz Push Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)

The solver estimates the fewest pushes by tracing possible box moves backward from each goal and finding the cheapest pairing of boxes and goals. It first tries pushes that reduce the estimate by one. If those attempts stall, A* explores alternatives in order of pushes made plus estimated pushes remaining. All levels in a file share about 0.32 seconds of search time. When a level reaches its deadline, the solver returns the current lower bound, which may fall short of the minimum.

## Run

Use Python 3.13 with the standard library only. Place a single `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`). The solver writes the matching `.out` file to an existing `MAKEFUN_OUTPUT_DIR` (default `/output`), with one integer per level.

```sh
MAKEFUN_INPUT_DIR=./input MAKEFUN_OUTPUT_DIR=./output python3 main.py
```
