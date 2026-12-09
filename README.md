# 64-Maze Blitz solver

Fast exact shortest-path solver for batches of grid mazes, written in pure
Python 3.13 standard library.

For each maze it prints the minimum number of 4-directional steps from `S`
to `E`, or `-1` when `E` cannot be reached. Algorithm: bidirectional
breadth-first search over a flat grid padded with walls, expanding one full
level from each side in turn and taking the minimum total over all meetings
inside a level.

## Running

Grading mode (files): place the test batch at `/input/<id>.in`, then run

```
python3 main.py
```

and read the answers from `/output/<id>.out` (one integer per line, in input
order).

Sample mode (standard input/output, as in the competition's free-sample
check): when no `/input/*.in` file is present, the program reads the batch
from stdin and writes the answers to stdout:

```
python3 main.py < sample.txt
```

## Input format

```
T
R C
< R lines of C characters: '.' open, '#' wall, 'S' start, 'E' exit >
... (repeated T times)
```

with `1 <= T <= 64` and `2 <= R, C <= 120`.
