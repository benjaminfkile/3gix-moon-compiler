#!/bin/sh
# Builds the moon module: the library's cdylib for wasm32-unknown-unknown,
# copied to target/module/moon.wasm, and prints its size and SHA-256 (the
# module hash the hub stores it under, client-compute.md section 2.1).
set -eu

cd "$(dirname "$0")/.."

cargo build -q --locked --release -p moon-module --lib --target wasm32-unknown-unknown
mkdir -p target/module
cp target/wasm32-unknown-unknown/release/moon_module.wasm target/module/moon.wasm
size=$(wc -c < target/module/moon.wasm | tr -d ' ')
hash=$(sha256sum target/module/moon.wasm | cut -d ' ' -f 1)
echo "target/module/moon.wasm $size bytes sha256 $hash"
