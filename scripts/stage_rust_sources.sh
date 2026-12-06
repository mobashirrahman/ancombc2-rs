#!/usr/bin/env bash
# Stage a self-contained copy of the replacement package and build its source
# archive (IMPROVED_PLAN.md S20).
#
#   scripts/stage_rust_sources.sh OUT_DIR [R command prefix ...]
#
# The R command defaults to `R`; pass the profile's `r_cmd_argv` (for example
# `micromamba run -p ENV R`) so R CMD build sees that R's compilers.
#
# Writes OUT_DIR/ANCOMBC/ (the staged package) and OUT_DIR/ANCOMBC_<version>.tar.gz.
#
# The staged package carries, under src/rust/:
#   * a minimal Cargo workspace with only the three crates the R bridge links
#     (ancombc2-stats, ancombc2-core, ancombc2-rbridge), with the checkout's
#     workspace settings and release profile;
#   * Cargo.lock, pinned to the versions the checkout resolves;
#   * vendor/ with every third-party crate (`cargo vendor`) and a .cargo/config.toml
#     pointing cargo at it, so installing the archive needs no network;
#   * the licence files.
# src/Makevars finds src/rust/Cargo.toml before any parent directory, so an
# archive never builds from a checkout that happens to surround it.
set -euo pipefail

out=${1:?usage: stage_rust_sources.sh OUT_DIR [R command prefix ...]}
shift
r_cmd=("$@")
[ ${#r_cmd[@]} -gt 0 ] || r_cmd=(R)
repo=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
pkg="$out/ANCOMBC"
rust="$pkg/src/rust"

rm -rf "$pkg"
# The package without build products or fingerprints.
mkdir -p "$pkg"
(cd "$repo/r/ANCOMBC" && tar --exclude='src/*.so' --exclude='src/*.o' \
    --exclude='src/.ancombc2_rbridge_built' --exclude='src/symbols.rds' -cf - .) |
    (cd "$pkg" && tar -xf -)

mkdir -p "$rust/crates"
for c in ancombc2-stats ancombc2-core ancombc2-rbridge; do
  (cd "$repo/crates" && tar --exclude='target' -cf - "$c") | (cd "$rust/crates" && tar -xf -)
done
cp "$repo/LICENSE" "$repo/NOTICE.md" "$rust/"
cp -R "$repo/LICENSES" "$rust/LICENSES"

# An R install builds only the bridge library: drop the crates' tests, examples and
# benches and their [dev-dependencies] (proptest, and a test-only path dependency on
# ancombc2-io), so the archive vendors only what the library links.
for c in ancombc2-stats ancombc2-core ancombc2-rbridge; do
  rm -rf "$rust/crates/$c/tests" "$rust/crates/$c/examples" "$rust/crates/$c/benches"
  python3 - "$rust/crates/$c/Cargo.toml" <<'PY'
import re, sys
p = sys.argv[1]
t = open(p).read()
t = re.sub(r'^\[dev-dependencies\]\n.*?(?=^\[|\Z)', '', t, flags=re.S | re.M)
t = re.sub(r'^\[\[(bench|test|example)\]\]\n.*?(?=^\[|\Z)', '', t, flags=re.S | re.M)
open(p, "w").write(t)
PY
done

# The minimal workspace: the checkout's [workspace.package], the dependency
# entries these three crates use, and the release profile, verbatim.
python3 - "$repo/Cargo.toml" "$rust/Cargo.toml" <<'PY'
import re, sys
src, dst = sys.argv[1:]
text = open(src).read()
def section(name):
    m = re.search(r'^\[' + re.escape(name) + r'\]\n(.*?)(?=^\[|\Z)', text, re.S | re.M)
    if not m:
        sys.exit(f"stage_rust_sources: no [{name}] in {src}")
    return m.group(1).strip()
keep = {"ancombc2-core", "ancombc2-stats", "rayon", "thiserror"}
deps = [l for l in section("workspace.dependencies").splitlines()
        if l.split("=", 1)[0].strip() in keep]
if len(deps) != len(keep):
    sys.exit("stage_rust_sources: workspace.dependencies is missing one of " + ", ".join(sorted(keep)))
open(dst, "w").write(
    "# Staged by scripts/stage_rust_sources.sh from the ancombc2-rs checkout.\n"
    "[workspace]\nresolver = \"2\"\nmembers = [\n"
    "    \"crates/ancombc2-stats\",\n    \"crates/ancombc2-core\",\n    \"crates/ancombc2-rbridge\",\n]\n\n"
    "[workspace.package]\n" + section("workspace.package") + "\n\n"
    "[workspace.dependencies]\n" + "\n".join(deps) + "\n\n"
    "[profile.release]\n" + section("profile.release") + "\n")
PY

# Lock to the checkout's resolution: start from its lockfile and let cargo drop
# the packages this smaller workspace does not use (no version changes offline).
cp "$repo/Cargo.lock" "$rust/Cargo.lock"
(cd "$rust" && cargo metadata --offline --format-version 1 >/dev/null)
mkdir -p "$rust/.cargo"
(cd "$rust" && cargo vendor --offline --locked --versioned-dirs vendor) > "$rust/.cargo/config.toml"

# Every third-party version in the staged lock must be one the checkout locks.
python3 - "$repo/Cargo.lock" "$rust/Cargo.lock" <<'PY'
import re, sys
def pk(p):
    return set(re.findall(r'name = "([^"]+)"\nversion = "([^"]+)"', open(p).read()))
full, staged = pk(sys.argv[1]), pk(sys.argv[2])
extra = staged - full
if extra:
    sys.exit("stage_rust_sources: staged lock resolved versions the checkout does not: "
             + ", ".join(f"{n} {v}" for n, v in sorted(extra)))
print(f"staged lock: {len(staged)} packages, all pinned by the checkout's Cargo.lock")
PY

# Build products must not ship.
cat >> "$pkg/.Rbuildignore" <<'EOF'
^src/rust/target$
^src/.*\.so$
^src/.*\.o$
EOF

(cd "$out" && "${r_cmd[@]}" CMD build --no-build-vignettes --no-manual ANCOMBC)
ls -l "$out"/ANCOMBC_*.tar.gz
