"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles (Latin square plus inequality clues,
unique solution, N in 4..8, up to 32 puzzles) from the sole file in
MAKEFUN_INPUT_DIR (fallback /input) and writes the solved grids to the
matching .out file in MAKEFUN_OUTPUT_DIR (fallback /output).  The
``<id>.in`` file is preferred; other regular files are accepted under
any suffix, decoy directories/empty/unparseable files are skipped, a
UTF-8 BOM and stray blank lines are tolerated, and a missing output
directory is created.  With no input file present it reads stdin and
writes stdout, for local checks.

Method: bitmask domains with queue-driven propagation.

* A cell reduced to one value removes that value from its row and column.
* An inequality a < b trims a below b's largest remaining value and b
  above a's smallest remaining value, so bounds travel through empty
  cells and along inequality chains.
* Hidden singles: per row/column value-occurrence counts are maintained
  incrementally; when a value can still go in only one cell of a unit,
  that cell is assigned immediately.
* Naked pairs: when a cell shrinks to two values and another cell of
  its row or column holds exactly the same pair, those values leave
  every other cell of the unit.

Search branches on the cell minimising domain size over a conflict
weight (dom/wdeg: weight starts at inequality degree + 1 and grows each
time a branch on that cell fails), trying values largest first.  Every
deduction above only removes values no solution can use, so the search
is exact and deterministic.
"""

import os
import sys

POP = [bin(i).count("1") for i in range(512)]
BITVAL = [0] * 512
for _v in range(1, 9):
    BITVAL[1 << _v] = _v

_TOPO = {}


def _topo(n):
    """Row/column cell lists and per-cell count bases for size n (cached)."""
    t = _TOPO.get(n)
    if t is not None:
        return t
    rows = [[r * n + c for c in range(n)] for r in range(n)]
    cols = [[r * n + c for r in range(n)] for c in range(n)]
    row_of = [i // n for i in range(n * n)]
    col_of = [i % n for i in range(n * n)]
    rbase = [r * 9 for r in row_of]
    cbase = [n * 9 + c * 9 for c in col_of]
    rowcells = [rows[row_of[i]] for i in range(n * n)]
    colcells = [cols[col_of[i]] for i in range(n * n)]
    t = (row_of, col_of, rbase, cbase, rowcells, colcells)
    _TOPO[n] = t
    return t


def solve_puzzle(n, givens, ineq):
    """Return the solved grid as a flat list of n*n ints.

    givens: flat list, 0 for empty.  ineq: list of (a, b) flat indices
    meaning grid[a] < grid[b].  The puzzle has exactly one solution.
    """
    row_of, col_of, rbase, cbase, rowcells, colcells = _topo(n)
    nn = n * n
    succ = [[] for _ in range(nn)]
    pred = [[] for _ in range(nn)]
    for a, b in ineq:
        succ[a].append(b)
        pred[b].append(a)
    weight = [len(succ[i]) + len(pred[i]) + 1 for i in range(nn)]

    full = (1 << (n + 1)) - 2
    dom = [full] * nn
    row_empty = [n] * n
    col_empty = [n] * n
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << v
            row_empty[row_of[i]] -= 1
            col_empty[col_of[i]] -= 1
    # cnt[unit_base + v] = how many cells of the unit can still take v.
    # Empty cells start with the full domain, so they count for every v.
    cnt = [0] * (2 * n * 9)
    for r in range(n):
        base = r * 9
        e = row_empty[r]
        for v in range(1, n + 1):
            cnt[base + v] = e
    for c in range(n):
        base = n * 9 + c * 9
        e = col_empty[c]
        for v in range(1, n + 1):
            cnt[base + v] = e
    for i, v in enumerate(givens):
        if v:
            cnt[rbase[i] + v] += 1
            cnt[cbase[i] + v] += 1

    solution = [None]

    def propagate(dom, cnt, queue, init=None):
        inq = bytearray(nn)
        q = []

        def shrink(j, new, dom=dom, cnt=cnt, q=q, inq=inq):
            old = dom[j]
            if new == old:
                return True
            if new == 0:
                return False
            dom[j] = new
            removed = old & ~new
            rb = rbase[j]
            cb = cbase[j]
            while removed:
                b = removed & -removed
                v = BITVAL[b]
                removed ^= b
                k = rb + v
                c1 = cnt[k] - 1
                cnt[k] = c1
                if c1 == 0:
                    return False
                if c1 == 1:
                    for x in rowcells[j]:
                        if dom[x] & b:
                            if dom[x] != b and not shrink(x, b):
                                return False
                            break
                k = cb + v
                c1 = cnt[k] - 1
                cnt[k] = c1
                if c1 == 0:
                    return False
                if c1 == 1:
                    for x in colcells[j]:
                        if dom[x] & b:
                            if dom[x] != b and not shrink(x, b):
                                return False
                            break
            if POP[new] == 2 and POP[old] > 2:
                for unit in (rowcells[j], colcells[j]):
                    partner = -1
                    for x in unit:
                        if x != j and dom[x] == new:
                            partner = x
                            break
                    if partner >= 0:
                        for x in unit:
                            if x != j and x != partner and dom[x] & new:
                                if not shrink(x, dom[x] & ~new):
                                    return False
            if not inq[j]:
                inq[j] = 1
                q.append(j)
            return True

        if init is not None and not shrink(init[0], init[1]):
            return False
        for i in queue:
            if not inq[i]:
                inq[i] = 1
                q.append(i)
        while q:
            i = q.pop()
            inq[i] = 0
            m = dom[i]
            if m & (m - 1) == 0:
                for x in rowcells[i]:
                    if x != i and dom[x] & m:
                        if not shrink(x, dom[x] & ~m):
                            return False
                for x in colcells[i]:
                    if x != i and dom[x] & m:
                        if not shrink(x, dom[x] & ~m):
                            return False
            if succ[i]:
                lo = BITVAL[m & -m]
                keep = ~((1 << (lo + 1)) - 1)
                for j in succ[i]:
                    if dom[j] & ~keep:
                        if not shrink(j, dom[j] & keep):
                            return False
            if pred[i]:
                hi = m.bit_length() - 1
                keep = (1 << hi) - 1
                for j in pred[i]:
                    if dom[j] & ~keep:
                        if not shrink(j, dom[j] & keep):
                            return False
        return True

    def search(dom, cnt):
        best = -1
        bestsz = 99
        bestscore = 1e9
        for i, m in enumerate(dom):
            s = POP[m]
            if s > 1:
                sc = s / weight[i]
                if sc < bestscore or (sc == bestscore and s < bestsz):
                    best = i
                    bestsz = s
                    bestscore = sc
        if best < 0:
            solution[0] = [BITVAL[m] for m in dom]
            return True
        m = dom[best]
        vals = []
        while m:
            b = m & -m
            vals.append(b)
            m ^= b
        vals.reverse()
        for b in vals:
            d2 = dom[:]
            c2 = cnt[:]
            if propagate(d2, c2, (), (best, b)) and search(d2, c2):
                return True
            weight[best] += 1
        return False

    queue = [i for i in range(nn) if givens[i] or succ[i] or pred[i]]
    if propagate(dom, cnt, queue):
        search(dom, cnt)
    return solution[0]


def solve_batch(data):
    """Solve a whole input file's bytes; return the output text.

    Tolerates a UTF-8 byte-order mark and arbitrary whitespace (blank
    lines, CRLF, no trailing newline) via split(); empty input yields
    empty output instead of crashing.
    """
    if data.startswith(b"\xef\xbb\xbf"):
        data = data[3:]
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve_puzzle(n, givens, ineq)
        for r in range(n):
            out.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out) + "\n" if out else ""


def _input_candidates(in_dir):
    """Regular files in in_dir, likeliest batch first.

    The graded layout is a sole ``<id>.in``; that stays first.  Other
    regular files follow (so a sole file under another suffix is still
    read instead of falling through to stdin), hidden files last, and
    directories -- even ones named ``*.in`` -- are never candidates.
    """
    try:
        names = os.listdir(in_dir)
    except OSError:
        return []
    files = [f for f in names if os.path.isfile(os.path.join(in_dir, f))]
    files.sort(key=lambda f: (not f.endswith(".in"), f.startswith("."), f))
    return files


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = _input_candidates(in_dir)
    if not names:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    result = None
    name = names[0]
    for candidate in names:
        try:
            with open(os.path.join(in_dir, candidate), "rb") as fh:
                result = solve_batch(fh.read())
        except (OSError, ValueError, IndexError, TypeError):
            continue  # decoy/unreadable file; try the next candidate
        if result:
            name = candidate
            break
        result = None  # empty file: not a batch, keep looking
    if result is None:
        # No candidate parsed; re-raise on the likeliest one so the
        # failure is loud rather than a silently missing output.
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            result = solve_batch(fh.read())
        name = names[0]
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    stem = os.path.splitext(name)[0]
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
