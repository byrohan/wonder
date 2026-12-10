#!/bin/sh
set -eu
rev=16ea443e2a5f1d79db0a721161411ce916d6e733
git clone --branch v0.22.1 --depth 1 https://github.com/ManimCommunity/manim.git upstream
test "$(git -C upstream rev-parse HEAD)" = "$rev"
git -C upstream worktree add --detach ../fork "$rev"
if test -f manim.patch; then
    git -C fork apply ../manim.patch
fi
