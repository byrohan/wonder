# Earlier implementation trials

These are historical prototypes for reproducing the design choices. Each patch applies directly to the pinned upstream revision. The primary result in the parent folder needs no compiled extension. Tests and timing of these variants predate the extra guards in the later implementation.

| Patch | One exploratory run | What changed |
|---|---:|---|
| strips.patch | 18.19 s | Disjoint Cairo strips with Python path submission. Ran during upstream testing, so use a fresh comparison to assess speed. |
| native.patch | 13.26 s | Same approach plus a C extension using the public Pycairo API to submit a contiguous buffer of cubic control points. |
| prefix.patch | 13.92 s | Pure Python reuse of verified open path prefixes in device space. |

The native and prefix variants each matched all 2,020 raw and decoded frames. The standalone strips run was timing only. These single runs are not headline scores. Each JSON file lists seconds for each scene.

After running the parent folder's prepare.sh, stay in that folder. Pick a new directory for each variant, and change the patch name accordingly.

```sh
git -C upstream worktree add --detach ../trial HEAD
git -C trial apply ../experiments/prefix.patch
python compare.py upstream trial .runs/prefix --rounds 3
```

For native.patch only, also run these commands after applying the patch and before benchmarking. This exploratory extension needs a C11 compiler and pkg-config pointing at the same Cairo installation used by Pycairo. The commands below target macOS and Linux.

```sh
python -m pip install setuptools
(cd experiments/native && python setup.py build_ext --inplace)
cp experiments/native/_cairo_path*.so trial/manim/camera/
PYTHONPATH="$PWD/trial" python -c 'from manim.camera.camera import append_cubics; assert append_cubics is not None'
```

Use a separate worktree for each experiment. Do not stack these patches. No compiled binaries or media are included.
