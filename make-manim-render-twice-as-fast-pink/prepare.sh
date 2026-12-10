#!/bin/sh
set -eu
base=16ea443e2a5f1d79db0a721161411ce916d6e733
prior=43ae6dc3bcac7718121883052d9f562ca103b5a2
candidate=181a23a5d5794c4ec959b5ab62d34ee48366dab2
git clone --depth 1 --branch v0.22.1 https://github.com/ManimCommunity/manim.git upstream
test "$(git -C upstream rev-parse HEAD)" = "$base"
git -C upstream fetch --depth 1 https://github.com/byrohan/manim.git "$prior" "$candidate"
git -C upstream worktree add --detach ../prior "$prior"
git -C upstream worktree add --detach ../candidate "$candidate"
