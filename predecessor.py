#!/usr/bin/env python3
"""Build an explicit predecessor of any 8x8 Life pattern from the witness file.

  python3 predecessor.py cert.txt pattern.txt      8 lines of 8 characters, '#','O','*','1' = alive
  python3 predecessor.py cert.txt --random N SEED [DENSITY]   self-test on N random patterns

The printed 10x10 board is checked by one plain generation of Life.
"""
import random
import sys
from functools import lru_cache


def life_row(up, mid, down):
    r = 0
    for c in range(1, 9):
        n = sum((up >> k & 1) + (down >> k & 1) for k in (c - 1, c, c + 1)) + (mid >> (c - 1) & 1) + (mid >> (c + 1) & 1)
        if n == 3 or (n == 2 and mid >> c & 1):
            r |= 1 << (c - 1)
    return r


@lru_cache(maxsize=None)
def ups(mid, down):
    """rows `up` grouped by the pattern row they give together with (mid, down)"""
    d = {}
    for up in range(1024):
        d.setdefault(life_row(up, mid, down), []).append(up)
    return d


def rev(x, n):
    return int(format(x, "0%db" % n)[::-1], 2)


def extend(p4, p5, r4, r3, r2, r1):
    """rows p3,p2,p1,p0 above (p4,p5), or None"""
    dead = set()

    def go(a, b, targets):  # a is above b
        if not targets:
            return []
        if (a, b, len(targets)) in dead:
            return None
        for u in ups(a, b).get(targets[0], ()):
            t = go(u, a, targets[1:])
            if t is not None:
                return [u] + t
        dead.add((a, b, len(targets)))
        return None

    return go(p4, p5, [r4, r3, r2, r1])


def load(path):
    w = {}
    for line in open(path):
        p = line.split()
        w[int(p[0], 16), int(p[1], 16)] = [int(q.split(":")[0], 16) for q in p[3:]]
    return w


def predecessor(rows, w):
    for flip in (0, 1):
        for mirror in (0, 1):
            t = [rev(x, 8) if mirror else x for x in (rows[::-1] if flip else rows)]
            if (t[3], t[4]) not in w:
                continue
            for s in w[t[3], t[4]]:
                p4, p5 = s & 1023, s >> 10
                up = extend(p4, p5, t[3], t[2], t[1], t[0])
                if up is None:
                    continue
                dn = extend(p5, p4, t[4], t[5], t[6], t[7])
                if dn is None:
                    continue
                board = up[::-1] + [p4, p5] + dn
                if mirror:
                    board = [rev(x, 10) for x in board]
                return board[::-1] if flip else board
            return None
    raise SystemExit("middle rows %02x %02x not in the witness file" % (rows[3], rows[4]))


def step(board):
    return [life_row(board[i - 1], board[i], board[i + 1]) for i in range(1, 9)]


def show(rows, n):
    print("\n".join("".join("#" if x >> c & 1 else "." for c in range(n)) for x in rows))


if __name__ == "__main__":
    wit = load(sys.argv[1])
    if sys.argv[2] == "--random":
        n, rng = int(sys.argv[3]), random.Random(int(sys.argv[4]))
        dens = float(sys.argv[5]) if len(sys.argv) > 5 else None
        for i in range(n):
            d = dens or rng.uniform(0.3, 0.8)
            rows = [sum((rng.random() < d) << c for c in range(8)) for _ in range(8)]
            b = predecessor(rows, wit)
            if b is None or step(b) != rows:
                print("NO PREDECESSOR FOUND", rows)
                sys.exit(1)
        print("ok: %d random patterns, explicit predecessor built and checked for each" % n)
    else:
        rows = [sum((ch in "#O*1") << c for c, ch in enumerate(l.rstrip("\n")[:8])) for l in open(sys.argv[2]) if l.strip()]
        b = predecessor(rows, wit)
        if b is None:
            print("no listed witness works: the witness file would be wrong here")
            sys.exit(1)
        show(b, 10)
        print("next generation of the inner 8x8 equals the pattern:", step(b) == rows)
