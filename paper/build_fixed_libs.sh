#!/bin/bash
# Build the two libraries used for the real-data figures (Figs 4-5): the pinned upstream
# ANCOMBC 2.15.2 and this repository's replacement, each with exactly one upstream line
# from ANCOMBC 2.15.3 (commit 642b29c2, `.lmer_struct_all`): `structs[[g]] = NULL` deletes
# the list element, so a taxon group whose lmer structure cannot be built shifts or
# overruns the list. Everything else is byte-for-byte the pinned package / this commit.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
MAIN=${PAPER_MAIN:-/scratch/mdra00001/ancom-bc2-rust}       # holds reference/ANCOMBC
OUT=${PAPER_LIBS:-/scratch/mdra00001/paper-libs}
PROFILE=$MAIN/validation/exact/profiles/linux-r453-openblas.json
[ -e "$OUT/src" ] && { echo "$OUT/src exists; use a fresh PAPER_LIBS" >&2; exit 1; }
mkdir -p "$OUT/src" "$OUT/original-fix" "$OUT/rust-fix"
cp -r "$MAIN/reference/ANCOMBC" "$OUT/src/original-ANCOMBC"; rm -rf "$OUT/src/original-ANCOMBC/.git"
git -C "$REPO" worktree add --detach "$OUT/src/rust" HEAD
# Until branch fix-rbridge-fingerprint lands, the build stamp is tracked and a fresh
# checkout would skip cargo; remove it so the bridge is built from these sources.
rm -f "$OUT/src/rust/r/ANCOMBC/src/.ancombc2_rbridge_built"
python3 "$REPO/paper/apply_lmer_struct_fix.py" \
    "$OUT/src/original-ANCOMBC/R/ancombc_bias_correct.R" \
    "$OUT/src/rust/r/ANCOMBC/R/ancombc_bias_correct.R"
python3 "$MAIN/scripts/with_profile_r.py" --profile "$PROFILE" --r-cmd \
    R CMD INSTALL --library="$OUT/original-fix" "$OUT/src/original-ANCOMBC"
# Absolute path: with_profile_r.py runs R from the main checkout.
python3 "$MAIN/scripts/with_profile_r.py" --profile "$PROFILE" --r-cmd \
    R CMD INSTALL --library="$OUT/rust-fix" "$OUT/src/rust/r/ANCOMBC"
