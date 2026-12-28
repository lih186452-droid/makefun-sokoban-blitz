# Sokoban Blitz Push Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)
[![rank](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83/lih186452-droid/makefun-sokoban-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sokoban-blitz-fewest-push-solver-in-least-b13c8c83)

The solver works backward from the goals, packing several pull-distance searches into the bits of a single integer. It uses those distances to match boxes to goals at minimum total cost. For up to four boxes with equally many goals, assignment-gradient dives try legal pushes that lower this cost by one each time. If the dives stall or do not apply, an exact A* search explores push sequences. The solver shares a 740 ms budget across the file and uses spare time to retry levels that hit their limits. If a search still times out, its answer is a lower bound and may differ from the minimum push count.

## Run

Use Python 3.13 with the standard library only. Place a single input file in `MAKEFUN_INPUT_DIR` (default `/input`). The solver writes the matching `.out` file to `MAKEFUN_OUTPUT_DIR` (default `/output`), with one integer per level.

If the input directory is empty or missing, the solver reads stdin and writes stdout.

```sh
python3 main.py < level.in
```
