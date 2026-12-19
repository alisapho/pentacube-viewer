# Pentacube cube solver

A modern rewrite of the 1992 solver for a handmade 25-piece 5×5×5 pentacube puzzle.

It uses the original `CUBPUZC.INP` rotation table and searches in exactly the same order as
`cub.exe`, so the solution numbers and piece/rotation numbers match the old program. This
has been checked against the original answer files: every solution in `CUBA22864.ANS` (5,372) and
`CUBB2858.ANS` (9,208) is reproduced in the same order.

## Build

Needs a C compiler (gcc or clang).

```
gcc -O3 -march=native -fopenmp -o cubesolver cubesolver.c -lm
```

- **Mac:** install Xcode Command Line Tools (`xcode-select --install`). Apple's clang has no
  OpenMP, so either `brew install gcc` and use `gcc-14`, or build without `-fopenmp` to run on
  one core.
- **Windows:** use WSL (Ubuntu) or MSYS2.

`CUBPUZC.INP` must be in the current folder. Or set `CUBPUZC=/path/to/file`.

## Commands

| Command | What it does |
|---|---|
| `./cubesolver verify` | Checks the piece file: rotations per piece, 21,930 possible placements |
| `./cubesolver decode CUBA22864.ANS 228630001 3` | Reads an old answer file, checks every solution, prints 3 of them |
| `./cubesolver next CUBA22864.ANS 228630001` | Shows the new search gives the same solution order as the original |
| `./cubesolver find 5` | Prints 5 random solutions (different every run) |
| `./cubesolver count "1:1,2:1,3:1,5:2,4:3,6:3,7:12,9:3,17:10,16:23,20:22,13:5"` | Exact count of all solutions that start with those pieces (piece:rotation) |
| `./cubesolver count-rst CUBA.RST 13` | Exact count of solutions sharing the first 13 pieces of the old program's saved position |
| `./cubesolver estimate 60` | Runs 60 minutes and estimates the total number of solutions, with error bars |

## How the estimate works

Listing every solution is impossible: there are roughly 10²³ of them. `estimate` uses a
population ("go with the winners") estimator:

1. Start with the empty cube. At each of the 25 steps, extend every partial fill in the
   population by every legal next piece.
2. If that gives more than P children (default 100,000), keep a random P of them. Multiply
   their shared weight by (children / P) to make up for the ones dropped.
3. Dead ends have no children, so they drop out instead of wasting effort.
4. At the last step, weight × the number of complete fills is one unbiased estimate of the total.

Many independent runs give the average and an honest error bar. 4× the time halves the error.

Why not the simpler method (one random path at a time, Knuth's estimator)? For this puzzle
99.6% of random paths hit a dead end. In one test, a single lucky path made up 40% of the
total, so its error bars barely shrank with more time. The population method gave about 15×
more precision for the same computer time.
