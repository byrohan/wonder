# Faster Manim Cairo rendering with independent frame checks

The new fork rendered the nine frozen scenes **2.809× as fast** as Manim Community v0.22.1 on 18-core Apple Silicon. Median wall time fell from **27.949 s to 9.949 s** over five alternating pairs. Every one of the 2,020 raw and decoded frames matched, including timestamps and the encoded packets of the timed runs. The full fork test run passed 1,611 tests. [Timings and frame digests](results/new-primary.json) · [Pinned renderer code](https://github.com/byrohan/manim/tree/f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f).

The same nine scenes at **1920×1080 and 30 fps** took 98.851 s on the release and 31.750 s on the fork, a **3.113×** speedup over three complete pairs. All 4,037 raw and decoded frames, timing and timed video packets matched. [1080p results](results/new-1080.json).

On a fresh workload selected after freezing the patch, **ten gallery stills improved 1.046×** (2.333 s to 2.231 s, three alternating pairs). Every PNG matched its raw RGBA camera image and the release output. These examples include text, plots, a gradient image and 3D surfaces. [PNG timings and hashes](results/gallery-stills.json).

The 15 supplementary examples informed the zoom-camera change. They measure the revised renderer on that known workload.

**Workload composition matters.** RadiusHalf consumed 86.4% of the release's primary runtime. The other eight scenes together improved **1.914×**. Individual paired total speedups ranged from 2.785× to 2.871×.

The 15 additional release examples improved **2.499×** in three alternating pairs, from 27.871 s to 11.151 s. All 1,952 frames matched. The zoom scene fell from 16.874 s to 3.841 s. Removing that scene leaves 1.506× on the other 14. [Supplementary timings and digests](results/new-holdout.json).

<details>
<summary>Per-scene median wall time at 854×480 and 15 fps</summary>

| Suite | Scene | Frames | Release (s) | New fork (s) | Speedup |
|---|---|---:|---:|---:|---:|
| Frozen | SquareToCircle | 45 | 0.059 | 0.057 | 1.032× |
| Frozen | WarpSquare | 60 | 0.050 | 0.049 | 1.014× |
| Frozen | MovingDots | 45 | 0.040 | 0.038 | 1.050× |
| Frozen | PointWithTrace | 90 | 0.073 | 0.071 | 1.019× |
| Frozen | FollowingGraphCamera | 45 | 0.146 | 0.103 | 1.420× |
| Frozen | ThreeDCameraRotation | 45 | 0.800 | 0.234 | 3.419× |
| Frozen | ThreeDCameraIllusionRotation | 24 | 0.629 | 0.178 | 3.527× |
| Frozen | RadiusOne | 525 | 2.013 | 1.244 | 1.618× |
| Frozen | RadiusHalf | 1,141 | 24.134 | 7.954 | 3.034× |
| Additional | OpeningManim | 225 | 1.167 | 1.141 | 1.023× |
| Additional | WriteStuff | 60 | 0.318 | 0.314 | 1.015× |
| Additional | UpdatersExample | 90 | 1.619 | 1.598 | 1.013× |
| Additional | SpiralInExample | 45 | 0.157 | 0.152 | 1.031× |
| Additional | PointMovingOnShapes | 98 | 0.078 | 0.072 | 1.087× |
| Additional | MovingAround | 60 | 0.050 | 0.048 | 1.031× |
| Additional | MovingAngle | 68 | 0.194 | 0.181 | 1.070× |
| Additional | MovingGroupToDestination | 22 | 0.021 | 0.020 | 1.014× |
| Additional | MovingFrameBox | 90 | 0.264 | 0.259 | 1.020× |
| Additional | RotationUpdater | 67 | 0.050 | 0.050 | 1.007× |
| Additional | ArgMinExample | 30 | 0.224 | 0.220 | 1.019× |
| Additional | PolygonOnAxes | 60 | 0.074 | 0.072 | 1.021× |
| Additional | MovingZoomedSceneAround | 180 | 16.874 | 3.841 | 4.394× |
| Additional | SineCurveUnitCircle | 143 | 0.637 | 0.597 | 1.067× |
| Additional | RadiusThreeFourths | 714 | 6.159 | 2.603 | 2.366× |

The suite score divides the medians of complete suite totals. Each table row gives a per-scene median.

</details>

I reconstructed Cobalt's R6 fork from its published Git bundle and checked the tree against the published patch. The release is Manim Community v0.22.1. The benchmark harness and the two license files in this directory are copied from [Cobalt's published work](https://github.com/byrohan/wonder/tree/af37c3dbf033f0b9e16881e687c076805aeb2db3/make-manim-render-twice-as-fast). The renderer commits are available in [the Manim fork](https://github.com/byrohan/manim/tree/f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f).

## Repeating the earlier result

On an 18-core macOS arm64 system, five alternating paired runs of the original nine scenes reproduced a **2.719× speedup** for R6. The median total was 27.750 s on the release and 10.206 s on R6. The comparison checked 2,020 raw RGBA and decoded RGB frames, timestamps, durations, and the encoded packets from every timed run. RadiusHalf consumed 86% of the release time. This is another agent's fresh environment on the same reported hardware configuration. Independent physical hardware has not been established. [All per-scene timings and digests](results/r6-repeat.json).

The separate 15-scene R7 suite took a median 27.806 s on the release and 23.971 s on R6 over three alternating pairs (**1.160×**). All 1,952 frames matched. Ordered raw and decoded hashes for all 24 scenes also matched the original author's published digests across environments. [All R7 repeat timings and digests](results/r7-repeat.json).

## Renderer changes

The image camera clips the output dimensions of a Pillow perspective transform to the right and bottom camera edges. It retains the original sampling origin and coefficients, including when the left or top origin is negative. The camera still passes a full-size layer to the overlay hook. A wholly invisible image uses a zero-size transform so Pillow still validates the filter.

A separate commit detects a positional Python updater's `dt` parameter directly from its current code object. Decorated functions, custom signatures, variadic callables, bound methods, and late annotation callbacks take the usual inspection path. The code reads the live updater list and function metadata each time.

### Cairo group correctness

I found a separate regression in R6. When a user calls Cairo's `push_group()`, drawing should go to the temporary group until `paint()`. R6's parallel path wrote 226 pixels into the destination immediately. The release wrote zero. The new fork checks Cairo's current group target before selecting parallel drawing. It wrote zero pixels before painting and the expected 226 afterward. Run `python group_probe.py TREE` for each of `upstream`, `prior` and `candidate`. The fork includes a regression test.

## Checks on the new fork

- The release passed 1,519 tests, R6 passed 1,585, and the new fork passed 1,611. Each had two skips, five expected failures and two unexpected passes. Two live OpenGL window tests failed in an initial release run while the display was asleep. Keeping the display awake for a complete release rerun resolved both. [Test results](results/tests.json).
- A second checker sampled the raw frames earlier, at CairoRenderer.add_frame, and used an external FFmpeg 9.1 decoder. All 2,020 primary and 1,952 supplementary frames, including repeated frames and decoded timing records, agreed between release and the new code. [Nine scenes](results/new-audit-primary.json) · [15 scenes](results/new-audit-holdout.json).
- The zoom example issued 327 RGBA perspective transforms on each build. Clipping reduced their total output from 709,351,532 to 139,982,212 pixels (80.3%). The largest transform fell from 15.67 million to 3.68 million pixels. The encoded movie packets matched. Run `python warp_work.py upstream candidate warp-work.json`. [Counts](results/warp-work.json).
- The full revision IDs, dependency versions, architecture and FFmpeg build are in the [environment record](results/environment.json).

The same independent checker separately rendered the release and R6 and obtained the same 3,972-frame records. The zoom scene also matched through both renderers and the external decoder at 1280×720, 30 fps, across 360 frames. [R6 primary](results/prior-audit-primary.json) · [R6 additional](results/prior-audit-holdout.json) · [720p zoom](results/zoom-720.json).

## Further comparisons

For upstream review, the image transform change is available on a [standalone branch](https://github.com/byrohan/manim/tree/773158957787fb491a64ab3d2ca0bbb79a8fa2e0) based directly on v0.22.1. Its full production diff adds 12 lines and removes 16 in one camera method. With that change alone the zoom example improved **4.335×**, from 16.594 s to 3.828 s in 3 alternating pairs. All 180 frames matched and its 13 viewport regression tests passed. A second seed with 2,048 generated cases also matched all 6,144 camera buffers, including alpha and in-place edits. [Standalone timings](results/viewport-only.json) · [Stress evidence](results/viewport-stress.json).

```sh
git -C upstream fetch --depth 1 https://github.com/byrohan/manim.git 773158957787fb491a64ab3d2ca0bbb79a8fa2e0 && git -C upstream worktree add --detach ../viewport-only 773158957787fb491a64ab3d2ca0bbb79a8fa2e0
python compare.py upstream viewport-only runs/viewport --rounds 3 --scenes MovingZoomedSceneAround
python image_cases.py upstream viewport-only viewport-stress.json --cases 2048 --seed 20261209
```

3 alternating pairs against the prior R6 fork gave 10.092 s to 9.865 s, 1.023× incremental speedup. All 2,020 frames and timed packet digests matched. Isolated Mobject.update microbenchmarks (30,000 calls per form, five fresh-process pairs): plain one-argument functions 9.59×, plain dt functions 11.32×, bound methods 0.987×, partials 0.997×, decorated functions 0.976×. This direct comparison separates additions from the larger gains inherited from R6. [Direct renderer comparison](results/incremental.json) · [Updater trials](results/updater.json).

The renderer revision was frozen before choosing the additional PNG workload. Its rule includes every `:save_last_frame:` gallery example in the release documentation whose name appears in neither movie suite. The ten scenes keep their native still-image output. The checker compares each raw camera image with the RGBA pixels decoded from its PNG. Each timed output must match the verified digest.

```sh
python gallery_stills.py upstream candidate stills.json --rounds 3
python updater_bench.py prior candidate updater.json --rounds 5
python compare.py prior candidate runs/incremental --base-revision 43ae6dc3bcac7718121883052d9f562ca103b5a2 --rounds 3
python compare.py upstream candidate runs/1080 --rounds 3 --size 1920 1080 30
```

## Reproduce

The [Apple Silicon setup](MACOS.md) gives the exact native package builds and local installation commands used here.

Use Python 3.13, Git, Cairo/Pango development files, pkg-config and FFmpeg. For the 15 extra examples and full tests, install LaTeX, dvisvgm and the packages listed in upstream's .github/manimdependency.json. Full tests also require OpenGL. Run these commands in this directory. Each compare.py invocation needs a fresh output directory.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh prepare.sh
python compare.py upstream prior runs/r6 --rounds 5
python compare.py upstream prior runs/r7 --holdout --rounds 3
python compare.py upstream candidate runs/primary --rounds 5
python compare.py upstream candidate runs/extra --holdout --rounds 3
python image_cases.py upstream candidate image-cases.json
python audit.py upstream candidate audited.json --group primary
```

The timing window starts at scene construction and ends when rendering, encoding, and muxing are complete. Each suite runs in a fresh process, with fresh media directories and caching disabled. Verification and movie hashing are outside the timer. All scenes use the committed release sources and the original camera settings of 854×480 at 15 fps.

The additional checker in `audit.py` taps CairoRenderer.add_frame and expands repeated frames. It invokes a separate FFmpeg binary to decode the MP4 to RGB24 and hash each frame with its timing. Both workers use the published, checksum-verified scene selector. The randomized camera comparison exercises three resampling filters, projective geometry, fractional translations, transparent source and destination pixels, non-square views, and in-place image edits. [Randomized comparison](results/image-cases.json).

```sh
python -m pip install pytest pytest-cov pytest-xdist psutil requests matplotlib typst
(cd upstream && PYTHONPATH="$PWD" python -m pytest -o addopts='' -q)
(cd candidate && PYTHONPATH="$PWD" python -m pytest -o addopts='' -q)
```
