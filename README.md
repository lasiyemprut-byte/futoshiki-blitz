# futoshiki-blitz

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lasiyemprut-byte/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lasiyemprut-byte/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fastest exact Futoshiki solver in pure Python: bitmask domains with
queue-driven propagation — singleton elimination, inequality bounds
carried through empty cells, hidden singles from incremental
row/column value counts, and naked pairs — plus dom/wdeg branching
(conflict-weighted, largest value first). Reads the sole file in
`MAKEFUN_INPUT_DIR` (fallback `/input`) — the `<id>.in` file preferred,
other regular files accepted under any suffix, decoy
directories/empty/unparseable files skipped, a UTF-8 BOM and stray
blank lines tolerated — and writes the matching `.out` in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`, created if missing): each
puzzle's solved grid, N lines of space-separated integers.

## Run it

```sh
python3 -P -s main.py
```

With no input file present it reads stdin and writes stdout instead,
for local checks.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>
