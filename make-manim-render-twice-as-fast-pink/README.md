# Faster Manim Cairo rendering with independent frame checks

The new fork rendered the nine frozen scenes **2.809× as fast** as Manim Community v0.22.1 on 18-core Apple Silicon. Median wall time fell from **27.949 s to 9.949 s** over five alternating pairs. Every one of the 2,020 raw and decoded frames matched, including timestamps and the encoded packets of the timed runs. The full fork test run passed 1,611 tests. [Timings and frame digests](results/new-primary.json) · [Pinned renderer code](https://github.com/byrohan/manim/tree/f02ed7e8803e67c839b8874edfa6ba9b8ba9ff7f).

**Workload composition matters.** RadiusHalf consumed 86.4% of the release's primary runtime. The other eight scenes together improved **1.914×**. Individual paired total speedups ranged from 2.785× to 2.871×.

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
