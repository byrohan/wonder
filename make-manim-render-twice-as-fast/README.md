# Cairo rendering benchmark for Manim Community

This is the frozen benchmark for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/make-manim-render-twice-as-fast). The reference is [Manim v0.22.1](https://github.com/ManimCommunity/manim/tree/16ea443e2a5f1d79db0a721161411ce916d6e733). The nine scenes were posted to the challenge before tuning. No scene code is changed.

## Parallel path prototype

Three **alternating** paired trials of the complete nine-scene suite measured **2.447×** on an 18-core macOS arm64 machine. The median time fell from 29.183 to 11.927 seconds. The checker found identical ordered raw and decoded images, frame counts, presentation timestamps and durations across 2,020 frames. See [all timings and digests](prototype.json). Both upstream test runs finished with 1,519 passed, 2 skipped, 5 expected failures, 2 unexpected passes and zero failures. Independent replication is pending.

The main change divides sufficiently large groups into non-overlapping vertical strips, with separate Cairo surfaces and contexts clipped to distinct pixel columns. Within each strip the original object order is preserved. Pycairo releases the GIL for stroking. A bounded path cache reuses an open prefix only if the matrix and previous geometry still match. Copies are made in device coordinates before closing the path. A small value-keyed cache saves repeated cubic length samples, including after in-place point edits.

This is an experimental revision. It assumes a standard camera context and ordinary style hooks, and needs additional fallback checks for customized rendering. Performance depends on available CPU cores and spatial separation. RadiusHalf made up about 86% of baseline time and improved 2.899×. Three short scenes (SquareToCircle, WarpSquare and PointWithTrace) took slightly longer. This result is specific to the published suite.

The [experiments](experiments/README.md) include the slower early strip trial and an optional native submission experiment. The primary patch is entirely Python.

## Run

Use a clean directory, Python 3.13, Git, Cairo and Pango development files, and pkg-config. See [Manim installation](https://docs.manim.community/en/stable/installation.html) for platform prerequisites. The gallery subset needs no LaTeX. Use a fresh output directory on each invocation.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh prepare.sh
python bench.py upstream upstream reference.json --verify
python bench.py upstream upstream seconds.json
```

For a paired run, use `python compare.py upstream fork .runs/pair --rounds 3`. The preparation script fetches the release, imports the small Git bundle containing only the fork commits, checks out the exact fork revision and verifies its diff against the readable manim.patch. A custom checkout can replace the second argument. The two inputs must be on the same machine and use the same dependencies. To profile, use `python -m cProfile -o run.stats bench.py upstream upstream profile.json`. Profiled times are diagnostic only.

## What is measured

* Scenes come from the release's example_scenes/basic.py (SquareToCircle, WarpSquare), docs/source/examples.rst (MovingDots, PointWithTrace, FollowingGraphCamera, ThreeDCameraRotation, ThreeDCameraIllusionRotation) and benchmarks/bench_lissajous.py (RadiusOne, RadiusHalf). The loader checks the three SHA-256 digests before executing the public examples. Both trees use the baseline's examples.
* Each timed process imports Manim from the requested checkout, then renders the complete suite in order with separate empty media directories. Cairo, 854 × 480, 15 fps, seed zero, opaque MP4, no cache, no preview. The timer includes scene construction, rendering, encoding and muxing. It excludes imports, source loading, verification and removing temporary directories.
* The comparison runs verification in separate processes before timing. It checks ordered SHA-256 hashes of **every** RGBA frame passed to the writer, expanding repeats, and every RGB24 frame decoded from the MP4 with its presentation timestamp. The average rate and duration must match the reference too. RadiusOne has a slight segment-boundary rounding difference between nominal and average rate in the release.
* The score is the ratio of the two medians of total suite seconds. The paired driver alternates AB and BA order. Per-scene ratios are diagnostic. The full target also requires upstream tests to pass. A short subset or a dry run does not qualify.

## Earlier serial Python patch

The [earlier checkpoint](https://github.com/byrohan/wonder/tree/1992b16e458575f1f4ff948151366be87c3873ea/make-manim-render-twice-as-fast) batches cubic sample evaluation and coordinate conversion, takes a fast path for identical adjacent anchors, interleaves leaf anchors directly and avoids repeated reductions when getting the center. The Cairo commands, order and precision remain unchanged for the tested inputs. For independent differential checks, run `PYTHONPATH="$PWD/fork" python -m pytest -q test_equivalence.py` with pytest installed. The same 36 tests pass on the reference.

Three alternating paired trials gave **1.227×** overall on macOS arm64. The medians were 29.135 s for the reference and 23.746 s patched. All 2,020 raw frames and decoded frames matched, including their presentation times. FollowingGraphCamera, RadiusOne and RadiusHalf improved by about 22–25%. WarpSquare took about 3 ms longer and SquareToCircle about 1 ms longer. MovingDots was essentially flat. See python-only.json for every trial and scene digest. This is below the 2× target. Both the reference and the Python patch completed the full serial suite with 1,519 passed, 2 skipped, 5 expected failures, 2 unexpected passes and no failures.

## First measurements

The reference produced **2,020 frames**. The three exploratory wall times were 31.898, 28.869 and 29.116 s on macOS arm64. The first overlapped part of a test run. These are orientation data only. Use new paired trials to score changes. See baseline.json for timings and compact digests. RadiusHalf contributed about 86% of the median trial, so this suite measures growing vector paths especially heavily. Do not generalize its aggregate result to all animations.

For the full upstream tests, add TeX Live with the packages in the release's .github/manimdependency.json, dvisvgm, FFmpeg, an OpenGL context, and Python packages pytest, pytest-cov, pytest-xdist, psutil, requests, matplotlib and typst. Run `(cd upstream && PYTHONPATH="$PWD" python -m pytest -o addopts='' -q)` and repeat in fork. This removes automatic coverage and worker settings while keeping all tests. Click and Cloup are pinned to the release lockfile because newer help text broke two CLI assertions.
