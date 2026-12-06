"""Apply upstream ANCOMBC 2.15.3's fix to `.lmer_struct_all` (commit 642b29c2)."""
import pathlib
import sys

OLD = """        structs[[g]] = tryCatch(
            suppressWarnings(suppressMessages(
                .lmer_struct(tformula, df, lme_control)
            )),
            error = function(e) NULL)
"""
NEW = """        # Single-bracket assignment keeps a NULL element in its slot
        structs[g] = list(tryCatch(
            suppressWarnings(suppressMessages(
                .lmer_struct(tformula, df, lme_control)
            )),
            error = function(e) NULL))
"""
for arg in sys.argv[1:]:
    f = pathlib.Path(arg)
    s = f.read_text()
    if s.count(OLD) != 1:
        sys.exit(f"{f}: expected exactly one occurrence of the 2.15.2 code")
    f.write_text(s.replace(OLD, NEW))
    print("patched", f)
