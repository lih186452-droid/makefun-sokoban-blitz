# Sokoban Blitz Push Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)

The solver searches box-push states with an admissible box-to-goal matching heuristic. It prunes unreachable box cells and simple frozen 2x2 deadlocks while tracking the player’s reachable region.

## Run

Use Python 3.13 with the standard library. With the competition layout, place the input file in `/input`; the program writes the matching `.out` file to `/output`. For local use, pass input on stdin and read the answer from stdout:

```sh
python3 main.py < level.in
```
