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

## Longer runs (no 42 found)

Eight more seeds (11-18) for 180 s each, about 37 million moves in total: six
ended at 41, two at 40, none at 42, which agrees with the OEIS value. The six
size-41 sets are all different and are in `more_sets/`; verify them with

    for f in more_sets/*.txt; do python3 check2.py $f; done

`check2.py` is a second checker written a different way (bit masks, by common
difference) so the result does not rest on one script.

## Calibration on smaller ranges

`python3 search.py 40 1 N` (one seed, 40 s) gave 16, 27, 35, 40 for N = 50, 100,
150, 174, exactly the OEIS A003002 values at those N. So the search reaches the
known optimum where it is known, which makes "41 and no 42" at N = 200 credible.
