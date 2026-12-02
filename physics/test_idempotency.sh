#!/bin/sh
# 冪等性テスト: 同一入力でカーネルを2回実行し、出力JSONがバイト一致することを確認する。
# 使い方: sh test_idempotency.sh   （終了コード 0 = 一致）
set -eu
cd "$(dirname "$0")"
JULIA="${JULIA:-$HOME/workspace/tools/julia-home/bin/julia}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
"$JULIA" --project=. kernel.jl "$TMP/run1.json" >/dev/null
"$JULIA" --project=. kernel.jl "$TMP/run2.json" >/dev/null
if cmp -s "$TMP/run1.json" "$TMP/run2.json"; then
  echo "IDEMPOTENT: outputs are byte-identical"
  sha256sum "$TMP/run1.json"
else
  echo "MISMATCH: outputs differ" >&2
  exit 1
fi
