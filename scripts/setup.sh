#!/usr/bin/env bash
# Install the benchmark tools into env/ and tools/. Needs git, curl and rustup.
# Skope builds with target-cpu=native, so run this on the benchmark machine.
set -euo pipefail
cd "$(dirname "$0")"
eval "$(python3 -I paths.py)"
ENV_DIR=$ROOT/env
mkdir -p "$ROOT/tools"

SPEC_SUM=$(cksum < "$ROOT/envs/bench.yml")
if [[ -d $ENV_DIR && "$(cat "$ENV_DIR/.bench.yml.cksum" 2>/dev/null)" != "$SPEC_SUM" ]]; then
  echo "envs/bench.yml changed: recreating $ENV_DIR"; rm -rf "$ENV_DIR"
fi
if [[ ! -x $ENV_DIR/bin/sylph ]]; then
  if command -v micromamba >/dev/null; then M=micromamba
  elif command -v mamba >/dev/null; then M=mamba
  elif command -v conda >/dev/null; then M=conda
  else
    case "$(uname -s)-$(uname -m)" in
      Darwin-arm64) P=osx-arm64 ;; Linux-x86_64) P=linux-64 ;; Linux-aarch64) P=linux-aarch64 ;;
      *) echo "unsupported platform $(uname -sm)" >&2; exit 1 ;;
    esac
    curl -fsSL "https://micro.mamba.pm/api/micromamba/$P/latest" | tar -xj -C "$ROOT/tools" bin/micromamba
    M=$ROOT/tools/bin/micromamba
    export MAMBA_ROOT_PREFIX=$ROOT/tools/mamba
  fi
  echo "creating $ENV_DIR with $M"
  "$M" env create -y -p "$ENV_DIR" -f "$ROOT/envs/bench.yml" 2>/dev/null \
    || "$M" env create -p "$ENV_DIR" -f "$ROOT/envs/bench.yml"  # older conda/mamba: no -y
  echo "$SPEC_SUM" > "$ENV_DIR/.bench.yml.cksum"
fi

rustup toolchain install "$RUST_TOOLCHAIN" --profile minimal >/dev/null
build() {  # REPO_URL COMMIT OUT
  local url=$1 commit=$2 out=$3 src
  [[ -x $out ]] && return
  src=$(mktemp -d)
  git clone -q "$url" "$src" && git -C "$src" checkout -q "$commit"
  (cd "$src" && cargo "+$RUST_TOOLCHAIN" build --release --locked)
  cp "$src/target/release/$(basename "${out%-*}")" "$out" && rm -rf "$src"
}
build https://github.com/bede/skope "$SKOPE_COMMIT" "$SKOPE"
build https://github.com/rrwick/Badread "$BADREAD_COMMIT" "$BADREAD"

rustc "+$RUST_TOOLCHAIN" --version; "$SKOPE" --version; "$BADREAD" --version
for t in sylph mash sourmash minimap2 samtools zstd crabz deacon; do
  printf '%-9s %s\n' "$t" "$("$ENV_DIR/bin/$t" --version 2>&1 | head -1)"
done
{ "$ENV_DIR/bin/dwgsim" 2>&1 || true; } | grep -m1 -i "^Version" | sed 's/^/dwgsim    /'; "$ENV_DIR/bin/seqkit" version; "$ENV_DIR/bin/python" -c "import importlib.metadata as m; print(\"branchwater\", m.version(\"sourmash_plugin_branchwater\"))"
echo "setup done"
