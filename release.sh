#!/usr/bin/env bash
#
# Cut a release of maf2bed.
#
# Bump `version` in Cargo.toml, write the matching `# vX.Y.Z` section in
# CHANGELOG.md, commit, then run this. It verifies everything it can before
# touching anything irreversible, then tags, pushes and publishes -- in that
# order, so a version can never reach crates.io without a tag on GitHub
# pointing at the commit it was built from.
#
set -euo pipefail
cd "$(dirname "$0")"

readonly UA="maf2bed-release"
readonly REMOTE="origin"

die()  { printf '\033[31merror:\033[0m %s\n' "$*" >&2; exit 1; }
ok()   { printf '  \033[32m+\033[0m %s\n' "$*"; }
step() { printf '  \033[36m>\033[0m %s\n' "$*"; }

version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
[ -n "$version" ] || die "could not read version from Cargo.toml"
tag="v$version"

printf '\033[1mreleasing maf2bed %s\033[0m\n' "$version"

# --- checks: everything that can fail should fail here, before the tag ------

[ -z "$(git status --porcelain)" ] ||
  die "working tree is dirty -- commit the version bump and changelog first"
ok "working tree clean"

branch=$(git rev-parse --abbrev-ref HEAD)
[ "$branch" = master ] || die "on branch '$branch', expected master"
ok "on master"

if git rev-parse -q --verify "refs/tags/$tag" >/dev/null; then
  die "tag $tag already exists -- did you forget to bump the version?"
fi
ok "tag $tag is free"

# Matches '# v1.2.3' and '# v1.2.3 (2026-01-01)' alike.
grep -qE "^# ${tag//./\\.}([[:space:]]|\$)" CHANGELOG.md ||
  die "CHANGELOG.md has no '# $tag' section -- write one before releasing"
ok "CHANGELOG.md documents $tag"

if curl -sf -A "$UA" "https://crates.io/api/v1/crates/maf2bed/$version" >/dev/null; then
  die "$version is already published to crates.io -- bump the version"
fi
ok "$version is not yet on crates.io"

cargo fmt --check || die "cargo fmt --check failed -- run 'cargo fmt'"
cargo clippy --all-targets --quiet -- -D warnings || die "clippy failed"
cargo test --quiet || die "tests failed"
ok "fmt, clippy and tests pass"

cargo publish --dry-run --quiet || die "cargo publish --dry-run failed"
ok "package builds and verifies"

# --- irreversible from here ------------------------------------------------
# GitHub goes first: if the publish then fails the tag is still pushed and the
# release is simply retryable, whereas publishing first can strand a version on
# crates.io with nothing on GitHub to match it.

step "git tag $tag"
git tag -a "$tag" -m "maf2bed $version"

step "git push --follow-tags $REMOTE $branch"
if ! git push --follow-tags "$REMOTE" "$branch"; then
  git tag -d "$tag" >/dev/null
  die "push failed -- local tag $tag removed, nothing was published"
fi

step "cargo publish"
if ! cargo publish; then
  die "publish failed, but $tag is already pushed. Fix the problem and run
         cargo publish
       directly; do not re-run this script, it will stop on the existing tag."
fi

printf '\033[32m\033[1mpublished maf2bed %s\033[0m\n' "$version"
echo "  https://crates.io/crates/maf2bed/$version"
echo "  https://github.com/cmdcolin/maf2bed/releases/tag/$tag"
