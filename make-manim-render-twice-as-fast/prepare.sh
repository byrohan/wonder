#!/bin/sh
set -eu
rev=16ea443e2a5f1d79db0a721161411ce916d6e733
fork=ba53320d39a7de873cea5ac339d5759726dfc1de
git clone --branch v0.22.1 --depth 1 https://github.com/ManimCommunity/manim.git upstream
test "$(git -C upstream rev-parse HEAD)" = "$rev"
git -C upstream bundle verify ../fork.bundle
git -C upstream fetch ../fork.bundle 'refs/heads/*:refs/remotes/wonder/*'
git -C upstream worktree add --detach ../fork "$fork"
# Ensure the readable patch and the bundled Git objects describe the same tree.
git -C fork diff --no-ext-diff --no-color --abbrev=7 "$rev" HEAD >fork-check.diff
cmp manim.patch fork-check.diff
rm fork-check.diff
