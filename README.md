# set-cover-exact

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/atu098/set-cover-exact/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/atu098/set-cover-exact/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure-stdlib Python. Each subset is an int
bitmask; dominated subsets are dropped, greedy covering gives an upper
bound, size and packing bounds give a lower bound, and when they do not
meet an iterative-deepening search branches on the uncovered element
contained in the fewest subsets. Reads `/input/<id>.in` (or
`MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out`.
