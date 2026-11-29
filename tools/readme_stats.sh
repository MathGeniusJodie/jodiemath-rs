#!/usr/bin/env bash
# Re-run every readme number and rewrite readme.md's generated sections:
# accuracy (exhaustive 2^32 sweep + powfsearch + clogsearch) and
# quickbench wall-clock (3 rounds under the jm bench lock). ~10 minutes on the 32-core
# Zen 5 box, an hour on the i5-1145G7.
#   tools/readme_stats.sh            run everything, then rewrite readme.md
#   tools/readme_stats.sh --tables   only rewrite readme.md from the last run
set -euo pipefail
cd "$(dirname "$0")/.."
if [ -z "${IN_NIX_SHELL:-}" ]; then exec nix-shell --run "$(printf '%q ' "$0" "$@")"; fi
out=target/readme-stats

# step <file> <command...>: run it into $new/<file>, echoing each line numbered
# out of how many the last run had.
step() {
  local file=$1 total; shift
  total=$(wc -l 2>/dev/null < "$out/$file") || total='?'
  "$@" | tee "$new/$file" |
    awk -v file="$file" -v total="$total" '{ printf "%s [%d/%s] %s\n", file, NR, total, $0; fflush() }'
}

if [ "${1:-}" != "--tables" ]; then
  cargo build --release --example accuracy --example powfsearch --example clogsearch \
    --example quickbench
  ex=target/release/examples
  # Staged, so that $out only ever holds complete runs.
  new=$out.new
  rm -rf "$new"
  mkdir -p "$new"
  {
    echo "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs), $(nproc) threads"
    rustc --version
    echo "RUSTFLAGS from .cargo/config.toml: $(sed -n 's/^rustflags = //p' .cargo/config.toml)"
    echo "commit $(git rev-parse --short HEAD)$(git diff --quiet HEAD -- src || echo " + uncommitted src changes"), $(date -u +%Y-%m-%d)"
  } > "$new/machine.txt"
  step accuracy.txt "$ex/accuracy" thorough
  step powfsearch.txt "$ex/powfsearch"
  step clogsearch.txt "$ex/clogsearch"
  # Min over rounds: a single min-of-7 still swings up to ~1.5x on a few rows.
  for round in 1 2 3; do
    step "quickbench.$round.txt" ./tools/jm bench -- "$ex/quickbench"
  done
  rm -rf "$out"
  mv "$new" "$out"
fi

python3 tools/readme_tables.py "$out" readme.md
