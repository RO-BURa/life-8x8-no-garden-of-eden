#!/usr/bin/env python3
"""Stress test: pair up the hardest halves met by the search (hard_halves.txt: r4 then r1r2r3 in hex) and
build an explicit predecessor for each resulting 8x8 pattern.   python3 hardtest.py cert.txt hard_halves.txt SEED SECONDS"""
import random, sys, time
import predecessor as P
w = P.load(sys.argv[1]); H = {}
for l in open(sys.argv[2]):
    p = l.split(); H[int(p[0], 16)] = [(int(x[:2], 16), int(x[2:4], 16), int(x[4:], 16)) for x in p[1:]]
g = random.Random(int(sys.argv[3])); t = time.time(); n = 0
while time.time() - t < float(sys.argv[4]):
    r4, r5 = g.randrange(256), g.randrange(256); a, b = g.choice(H[r4]), g.choice(H[r5])
    rows = [*a, r4, r5, b[2], b[1], b[0]]; q = P.predecessor(rows, w)
    if q is None or P.step(q) != rows: print("FAILED", rows); sys.exit(1)
    n += 1
print("ok:", n, "hard patterns")
