# Every 8×8 pattern of Conway's Life has a predecessor

(한국어 설명은 [README.ko.md](README.ko.md))

**Result (computer-assisted).** Every one of the 2^64 patterns on an 8×8 box is the inner 8×8 part of the next
generation of some 10×10 board. So no Garden of Eden (orphan) fits in an 8×8 box, in any smaller box, or in any
m×n box with m, n ≤ 8.

What "fits in a box" means: an orphan is a pattern whose *specified* cells, dead ones included, cannot arise. The result
is about patterns that specify only the cells of the box. It does not say that an 8×8 pattern surrounded by an infinite
field of dead cells always has a predecessor; that is a condition on more cells.

Before this, the published state was: none in 7×7 (R. D. Beer, *Cultivating the Garden of Eden*, arXiv 2210.07837,
2022), and for 8×8 only that no *symmetric* one exists (Hartman, Heule, Kwekkeboom, Noels, *Symmetry in Gardens of
Eden*, 2013). Beer expected none in 8×8. The smallest known orphan by area is 8×12 (S. Eker, 2016).
A second literature
search on 2026-12-28 (papers, preprints, GitHub, LifeWiki, web search in several languages) found no earlier solution of
the 8×8 case. Sølvsten and van de Pol (arXiv 2408.14216) write in passing that no Garden of Eden of size 8×8 or smaller
exists, citing Beer's paper; that paper proves this for 7×7 and lists 8×8 patterns with 12 to 48 live cells as unknown.
The public project `bishopg12/goe_search` (2026) reports its own 7×7 proof and a 7×8 search. The ConwayLife forum
could not be opened, so a remark there cannot be excluded. The result has not been refereed.

## The argument

Number the pattern rows r1…r8 (8 cells each) and the predecessor rows p0…p9 (10 cells each). Row ri is determined by
p(i−1), pi, p(i+1).

1. **Fix the two middle rows (r4, r5)**: 65,536 cases. Mirroring left-right and turning upside down leave 16,576.
2. **Cut at the state s = (p4, p5)**, 20 bits. Write a = (r1,r2,r3) and b = (r8,r7,r6), 24 bits each. Let
   `Reach(s, r4)` be the set of all a for which rows p0…p3 exist that give r1,r2,r3,r4 together with p4,p5. The lower
   half is the same thing upside down: b must lie in `Reach(flip s, r5)`, flip s = (p5, p4).
3. The pattern (a, r4, r5, b) has a predecessor exactly when some s has a ∈ Reach(s, r4) and b ∈ Reach(flip s, r5).
4. **Witness lists.** For each case (r4, r5) the file `cert.txt` lists a few dozen states K, and the checker proves that
   *every* one of the 2^48 pairs (a, b) is served by some s in K.
5. **Why 2^48 pairs are cheap.** The states carry integer weights with total W. If a pair (a,b) is served by no state,
   the states serving a and those serving b are disjoint, so weight(a) + weight(b) ≤ W. The checker computes the weight
   of all 2^24 a's and all 2^24 b's exactly, and compares directly (bit vectors, AND ≠ 0) only the pairs whose weights
   add up to at most W. All other pairs are served automatically.

The lists were found by a counterexample-guided loop: pick states by a multiplicative-weights game against a sample of
hard patterns, scan all 2^24 + 2^24 halves exactly, add the hardest ones and any unserved pair to the sample, repeat.
An unserved pair whose full predecessor sets do not meet would have been an orphan; none occurred.

## Files

| file | what it is |
|---|---|
| `cert.txt` | 16,576 lines: `r4 r5 k s:w s:w …` (hex; s = p4 + 1024·p5; w = weight; bit c = column c) |
| `verify/` | separately written checker in Rust, standard library only; rebuilds all Reach sets from the Life rule |
| `verify.log` | its output, one `OK` line per case with the number of pairs compared directly |
| `search/` | the program that found the lists (C++, AVX-512) |
| `predecessor.py` | builds an explicit predecessor for any 8×8 pattern from `cert.txt` and checks it by one Life step |
| `example.txt` | a sample pattern |
| `hardtest.py`, `hard_halves.txt` | stress test on hard patterns, described below |

## Checking it

```
cd verify && RUSTFLAGS="-C target-cpu=native" cargo build --release && cd ..
./verify/target/release/verify cert.txt my.log 4 1000000
python3 predecessor.py cert.txt example.txt
python3 predecessor.py cert.txt --random 20 1
```

The checker needs about 11 GB of memory. It first confirms that the 16,576 cases cover all 65,536 middle pairs under the
two symmetries, then checks each case, and can be stopped and restarted (it skips cases already in the log).
Numbers from the run behind `verify.log` (4 cores): 16,576 cases, 0 failures, 2 h 22 min; about 7.4·10^12 of the
16,576 · 2^48 ≈ 4.7·10^18 pairs had to be compared directly. A list has 51 states on average and 100 at most. Finding the
lists took about 2.4 hours on the same machine.

`hardtest.py` pairs up the hardest halves met by the search (`hard_halves.txt`) and builds an explicit predecessor for each
resulting pattern: 457 of 457 patterns passed, and so did 30 random patterns.

## What is trusted

The checker and the search share no code and no language, and use the same mathematical decomposition. An early version of
the search had an indexing error; the checker rejected its lists, the error was fixed, and every list here was made
afterwards. As a negative test, deleting a third of the states from the lists makes the checker report failures. The
statement still rests on the checker program and the compiler and machine that ran it; it is not a proof in a proof assistant.

AI Assistant was used for the computation and for writing this document.
