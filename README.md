# Sokoban Blitz Push Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)

The solver works backward from the goals to estimate the fewest pushes needed for each box. On multi-box levels it tries up to six greedy dives, varying which box and direction it tries first and how it breaks ties between goal assignments. A single box needs only one dive. If the dives stall, A* ranks positions by pushes already made plus the estimated pushes left. Each level gets a deadline from a shared budget of about 0.32 seconds per file. If time runs out, A* returns its current lower bound, which can underestimate the true minimum.

## Run

Use Python 3.13 with the standard library only. Place a single `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`). The solver writes the matching `.out` file to an existing `MAKEFUN_OUTPUT_DIR` (default `/output`), with one integer per level.

```sh
MAKEFUN_INPUT_DIR=./input MAKEFUN_OUTPUT_DIR=./output python3 main.py
```
