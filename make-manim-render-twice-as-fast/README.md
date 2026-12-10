# Faster Cairo rendering for Manim Community

This is a Python fork of [Manim Community v0.22.1](https://github.com/ManimCommunity/manim/tree/16ea443e2a5f1d79db0a721161411ce916d6e733) for the [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/make-manim-render-twice-as-fast). Across five alternating pairs on one 18-core Apple Silicon Mac, the fork rendered the nine published scenes **2.738× as fast** as the release. The median total fell from 42.342 s to 15.462 s. All 2,020 raw frames and decoded images matched, along with their presentation times and durations. Every timed run also matched the verified encoded video packets.

**Scope matters.** RadiusHalf accounts for about 86% of the release's time. Excluding that scene from each trial, the remaining eight rendered 1.834× as fast. Individual scenes can get slower. The figures are local results. Independent reproduction and upstream review are pending.

## What changed

The work has two parts. [bench.py](bench.py) and [compare.py](compare.py) are new scripts for measuring and checking renders. [manim.patch](manim.patch) contains the renderer changes and regression tests. [fork.bundle](fork.bundle) holds just the new Git commits, so the preparation script reconstructs the complete fork without copying the upstream repository into this folder.

1. **Reuse the beginning of a growing curve.** A trace might go from 500 segments to 501. The camera checks that the old control points and transform are unchanged, then reuses the open Cairo path and submits the added segment. Cairo still draws the whole path, including its joins. The snapshot precedes the closing command so a trace can open again.
2. **Draw separate regions concurrently.** When a large batch has gaps between groups of shapes, the camera finds safe vertical strips. It accounts for stroke width, joins and antialiasing. Each worker has a separate Cairo context clipped to its own pixel columns. Overlapping shapes keep their original order. Custom cameras, gradients and unsupported context settings use the serial path.
3. **Avoid repeating geometry work.** Default cubic lengths are cached by the bytes of their control points. Editing a point changes the key. Leaf shapes can compute their bounds without rebuilding lists of individual coordinates.
4. **Share calculations within one 3D frame.** The pieces of a 3D axis use the same gradient endpoints. The camera computes those endpoints once per capture and discards them even if drawing fails. The two projected coordinates use the same perspective factor.

The fork uses Python, NumPy and the existing Pycairo interface. An earlier C extension experiment is archived under [experiments](experiments/README.md) and is unnecessary for this result.

## Frozen benchmark

The scene list and settings were posted before profiling or tuning. The runner checks the source files against three fixed SHA-256 hashes. Both revisions execute the same examples from the release's example_scenes/basic.py, docs/source/examples.rst and benchmarks/bench_lissajous.py.

| Scene | Frames | v0.22.1 (s) | Fork (s) | Speedup |
|---|---:|---:|---:|---:|
| SquareToCircle | 45 | 0.097 | 0.097 | 1.005× |
| WarpSquare | 60 | 0.089 | 0.089 | 1.006× |
| MovingDots | 45 | 0.076 | 0.074 | 1.039× |
| PointWithTrace | 90 | 0.138 | 0.135 | 1.026× |
| FollowingGraphCamera | 45 | 0.238 | 0.171 | 1.393× |
| ThreeDCameraRotation | 45 | 1.245 | 0.381 | 3.264× |
| ThreeDCameraIllusionRotation | 24 | 0.948 | 0.289 | 3.284× |
| RadiusOne | 525 | 3.148 | 2.037 | 1.545× |
| RadiusHalf | 1,141 | 36.358 | 12.200 | 2.980× |

[All five pairs and per-scene digests](final.json). Rows show medians by scene. The score divides the two medians of **complete suite totals**, so rows need not sum to the total. The benchmark uses Cairo, opaque MP4, 854 × 480, 15 fps, seed zero, fresh media directories and caching disabled. Each timer starts immediately before scene construction and stops after render returns, including video encoding and muxing. Imports, verification, packet hashing and deleting temporary files are outside the timer.

The comparison uses fresh processes and reverses order on alternating pairs. A separate verification pass expands repeated frames, hashes each raw RGBA buffer and checks every RGB24 image decoded from the output movie. It compares frame counts, presentation timestamps, average rates and durations. The timed passes also hash video packets, codec configuration and packet timing after rendering. This catches intermittent differences without inserting a callback in the timed frame loop.

## Additional examples

Fifteen more release examples, including TeX, updaters, moving and zoomed cameras, and the remaining Lissajous benchmark, measured **1.143×** (43.070 s to 37.676 s) in one completed pair. Only the first of three planned pairs was completed, so this is an exploratory comparison. MovingZoomedSceneAround took about 1% longer and dominated the additional workload. All 1,952 frames matched. This is a separate check of how well the changes generalize. It does not enter the challenge score.

<details>
<summary>Show all 15 examples</summary>

| Scene | Frames | v0.22.1 (s) | Fork (s) | Speedup |
|---|---:|---:|---:|---:|
| OpeningManim | 225 | 1.809 | 1.726 | 1.048× |
| WriteStuff | 60 | 0.502 | 0.484 | 1.036× |
| UpdatersExample | 90 | 2.447 | 2.441 | 1.003× |
| SpiralInExample | 45 | 0.251 | 0.250 | 1.007× |
| PointMovingOnShapes | 98 | 0.154 | 0.143 | 1.081× |
| MovingAround | 60 | 0.100 | 0.095 | 1.047× |
| MovingAngle | 68 | 0.330 | 0.298 | 1.108× |
| MovingGroupToDestination | 22 | 0.042 | 0.041 | 1.018× |
| MovingFrameBox | 90 | 0.437 | 0.429 | 1.020× |
| RotationUpdater | 67 | 0.104 | 0.096 | 1.079× |
| ArgMinExample | 30 | 0.348 | 0.346 | 1.008× |
| PolygonOnAxes | 60 | 0.142 | 0.131 | 1.080× |
| MovingZoomedSceneAround | 180 | 25.969 | 26.191 | 0.991× |
| SineCurveUnitCircle | 143 | 0.981 | 0.965 | 1.016× |
| RadiusThreeFourths | 714 | 9.454 | 4.039 | 2.341× |

</details>

[Additional trial data](holdout.json). This group includes TeX compilation in fresh media directories.

## Reproduce

Use Python 3.13, Git, pkg-config, Cairo and Pango development files. Follow [Manim installation](https://docs.manim.community/en/stable/installation.html) for platform prerequisites. The nine primary scenes need no TeX. Run from this folder in a clean clone. Each comparison needs a new output directory.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh prepare.sh
python compare.py upstream fork .runs/main --rounds 5
python stress.py upstream fork --cases 64
```

The preparation step clones the exact release, verifies the bundle, creates a second Git worktree at the measured commit and checks that its diff matches the readable patch. Use `git -C fork log --oneline -5` to inspect the commits or `git -C fork diff 16ea443 HEAD -- manim` for just the engine changes. To profile the release, use `python -m cProfile -o baseline.stats bench.py upstream upstream profile.json`.

The supplementary command is independent of the main result. The 15-scene check requires LaTeX and dvisvgm.

```sh
python compare.py upstream fork .runs/extra --holdout --rounds 1
```

## Tests

The upstream release reported **1,519 passed**. The reconstructed fork reported **1,585 passed**, including 66 new tests. Both had 2 skips, 5 expected failures, 2 unexpected passes and zero failures. The full test suite needs FFmpeg, OpenGL, a working TeX Live installation and the packages in the upstream .github/manimdependency.json. Click and Cloup are pinned to the release lockfile because later help text broke two unmodified CLI assertions.

```sh
python -m pip install pytest pytest-xdist pytest-cov psutil requests matplotlib typst
(cd upstream && PYTHONPATH="$PWD" python -m pytest -o addopts='' -q)
(cd fork && PYTHONPATH="$PWD" python -m pytest -o addopts='' -q)
python -m pytest -q test_checker.py
```

Clearing addopts removes automated coverage and worker flags. It leaves test selection intact. One early parallel run had a stdout-capture failure on the release, so the reported test runs use serial pytest. The ten checker tests include deliberately altered images, dropped repeats, timestamps and invalid timers. The [stress test](stress.py) compared [384 additional camera buffers](stress.json) across four resolutions, including translucent overlap, in-place edits, clipped contexts, joins and transforms.

## Earlier checkpoints

| Revision | Result | Evidence |
|---|---|---|
| Unmodified v0.22.1 | 2,020 frames | [Exploratory baseline](baseline.json) |
| Serial Python changes | 1.227× at 480p15 | [Timings](python-only.json) · [Code](https://github.com/byrohan/wonder/tree/1992b16e458575f1f4ff948151366be87c3873ea/make-manim-render-twice-as-fast) |
| Initial parallel version | 2.447× at 480p15 | [Timings](prototype.json) · [Code](https://github.com/byrohan/wonder/tree/c250b6e59d2275cc16fd186c4343fa936d86d0ce/make-manim-render-twice-as-fast) |
| Guarded strips, before 3D changes | 2.385× at 480p15 | [Timings](guarded.json) · [Code](https://github.com/byrohan/wonder/tree/a286c42097b3c14dec45bcd02db7d0fb3e9a3c14/make-manim-render-twice-as-fast) |
| Same guarded revision | 3.018× at 720p30, 4,037 matching frames | [Timings](guarded-720p.json) · [Code](https://github.com/byrohan/wonder/tree/f481cf8a041ec7d21db997196386945438e84a16/make-manim-render-twice-as-fast) |

Use the paired reference in each report. The machine's absolute speed changed during the session. An early test overlapped the first exploratory baseline, and a separate test ran through verification and the beginning of the first 720p trial. Neither of those comparisons supplies the main score. The [MIT licenses](LICENSE) and [community license](LICENSE.community) cover the upstream source.
