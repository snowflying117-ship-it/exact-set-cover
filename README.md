# exact-set-cover

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/snowflying117-ship-it/exact-set-cover/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/snowflying117-ship-it/exact-set-cover/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python (standard library only), built for
the make.fun "Exact Set Cover Benchmark (Python)" bounty: batches of
instances (U ≤ 40, M ≤ 64), the exact minimum number of subsets covering
the universe — or -1 when impossible — in the least CPU time.

How it works: subsets are int bitmasks; dominated subsets are dropped; a
greedy cover gives an upper bound; the fractional packing bound (LP dual
of fractional set cover, solved by a revised dual simplex method) gives
element weights whose sum over the uncovered elements lower-bounds any
cover; an exact decision search (branch on the element in the fewest
subsets, dominated branches dropped, failed masks memoised) closes the
gap between the bounds.

## Run it

The grader gives each batch as `/input/<id>.in` and reads
`/output/<id>.out`. Locally, with no `/input` file, it uses stdin/stdout:

```sh
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 main.py
# 2
# -1
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=1qwprxvn&utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
