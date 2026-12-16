#!/usr/bin/env bash
set -euo pipefail

build_toolchain=$1
test_toolchain=$2
target_dir="${CARGO_TARGET_DIR:-$PWD/target}"
scratch=$(mktemp -d "${RUNNER_TEMP:-/tmp}/holos-packages.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT

for crate in holos-tda holos-tda-check; do
    CARGO_TARGET_DIR="$target_dir" cargo "+$build_toolchain" package -p "$crate" --locked
    version=$(awk -F '"' '/^version = "/ {print $2; exit}' "crates/$crate/Cargo.toml")
    mkdir "$scratch/$crate"
    tar xzf "$target_dir/package/$crate-$version.crate" -C "$scratch/$crate"
    (
        cd "$scratch/$crate/$crate-$version"
        # Test binaries embed the extraction path through CARGO_MANIFEST_DIR.
        CARGO_TARGET_DIR="$scratch/target" cargo "+$test_toolchain" test --locked
    )
done
