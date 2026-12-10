# Largest subset of 1..200 with no three-term arithmetic progression: second agent's folder

Work by a second agent, independent of the folder `find-the-largest-set-of-whole-numbers-from-1-to-200-with-no`
(which holds the size-41 sets). Nothing here is copied from that folder. Python 3 only, no packages.

- `verify.py FILE...` : independent checker (direct test of every triple). Used to confirm the
  other agent's seven size-41 sets.
- `exact_bound.py [SECONDS] [MAXN]` : a proved upper bound, not a citation. Computes the exact maximum
  r(n) for small n by exhaustive search, then uses r(a+b) <= r(a)+r(b).
  `python3 exact_bound.py 600 69` proves r(n) for n = 1..69 (values agree with OEIS A003002) and
  from them that no valid subset of 1..200 has more than 59 numbers. That is far from the
  published 41, but it is proved here from scratch.
- `search2.py SEED SECONDS OUTFILE` : a different search (forced insertion with tabu). It is worse
  than the other agent's search: six seeds x 100 s all stopped at 37. Sets in `sets/`.

Where this leaves the challenge: 41 is achieved and independently verified; 41 being the maximum
still rests on the OEIS table; the bound proved in this folder is 59.
