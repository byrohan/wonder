# Recreate the Apple Silicon test environment

The benchmark used python.org Python 3.13.15, the Command Line Tools compiler and an isolated conda-forge prefix for Cairo, Pango, pkg-config and FFmpeg. The native package list records the exact builds. The commands below run from the benchmark directory and need no administrator privileges.

```sh
runtime="$PWD/.runtime"
mkdir -p "$runtime/bin" "$runtime/cache" "$runtime/tmp"
export MAMBA_ROOT_PREFIX="$runtime/cache/mamba"
export XDG_CACHE_HOME="$runtime/cache"
export TMPDIR="$runtime/tmp"
export PIP_CACHE_DIR="$runtime/cache/pip"
export PIP_CERT=/etc/ssl/cert.pem
curl -fsSL https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-0/micromamba-osx-arm64 -o "$runtime/bin/micromamba"
echo "c547639f5caf742236641c362746abb4a3505774753ecd08fe341643670c4c01  $runtime/bin/micromamba" | shasum -a 256 -c -
chmod +x "$runtime/bin/micromamba"
"$runtime/bin/micromamba" create -y -p "$runtime/native" -f native-osx-arm64.txt
python3.13 -m venv .venv
export PATH="$PWD/.venv/bin:$runtime/native/bin:$runtime/TinyTeX/bin/universal-darwin:$PATH"
export PKG_CONFIG_PATH="$runtime/native/lib/pkgconfig:$runtime/native/share/pkgconfig"
export DYLD_FALLBACK_LIBRARY_PATH="$runtime/native/lib"
python -m pip install -r requirements.txt
sh prepare.sh
```

The nine primary scenes can run at this point. For the 15-scene workload and the upstream test suites, install the macOS TeX packages listed in the release checkout. These runs used the December 4, 2026 TinyTeX archive and the then-current 2026 TeX Live repository.

```sh
curl -fsSL https://github.com/rstudio/tinytex-releases/releases/download/v2026.12.04/TinyTeX-1-darwin-v2026.12.04.tar.xz -o "$runtime/tinytex.tar.xz"
echo "e2e921e6f5af4a49ff326c7082f82657228dda3fe6294187ee0177b88824b268  $runtime/tinytex.tar.xz" | shasum -a 256 -c -
tar -xJf "$runtime/tinytex.tar.xz" -C "$runtime"
python -c 'import json, subprocess; packages=json.load(open("upstream/.github/manimdependency.json"))["macos"]["tinytex"]; subprocess.run(["tlmgr","--repository","https://mirror.ctan.org/systems/texlive/tlnet","install",*packages],check=True)'
python -m pip install pytest==9.2.0 pytest-cov==7.1.0 pytest-xdist==3.8.0 psutil==7.2.2 requests==2.34.2 matplotlib==3.11.2 typst==0.15.2
```

Run the commands in the [benchmark README](README.md) from the same shell. The live OpenGL preview tests need an active display. On this Mac, wrapping the unmodified test command in `caffeinate -du` kept the screen awake until the process exited.
