# Largest subset of 1..200 with no three-term arithmetic progression

Result: a set of size **41** (`best.txt`), found by randomized local search.
The greedy baseline (numbers whose base-3 digits of n-1 are 0/1) gives only 32.
41 equals the published optimum: OEIS A003002 lists a(200) = 41 (`bound.py` fetches
the b-file with curl and compares). The upper bound is cited, not proved here.

## Run

    python3 check.py best.txt          # verifies the set, prints "size 41" and OK
    python3 bound.py                   # compares with OEIS A003002 (needs network, curl)
    python3 search.py 45 5 200 new.txt # re-run the search (seconds, seed, N, output)
    python3 check.py new.txt

Python 3 standard library only. The search is time-limited, so a re-run on a
slower machine may end at 40; try another seed or more seconds (seeds 5 and 8
reached 41 in 45 s here, six other seeds stopped at 40).

- `check.py` brute-forces all pairs a<c and looks for the midpoint.
- `search.py` keeps, for every number, how many pairs in the set block it; adds
  random unblocked numbers; when stuck removes 1-3 random members and refills,
  mostly rejecting moves that shrink the set.
