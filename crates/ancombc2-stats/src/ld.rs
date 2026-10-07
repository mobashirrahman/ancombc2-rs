//! `long double` accumulation as R does it on x86-64.

/// `sum(xs)` the way R's `rowSums`/`colSums`/`rowMeans`/`colMeans` take it, on
/// x86-64: accumulated **in order in an x87 80-bit register** (64-bit mantissa),
/// then rounded once to `double`. `n` is the count to divide by, or `None` for a
/// plain sum; the division, when asked for, is also done in extended precision
/// (`LDOUBLE sum; sum /= cnt; (double) sum`).
///
/// This is what R's `LONG_DOUBLE` *is* on x86-64 Linux, so on that target the
/// result is R's by construction rather than approximately. Anywhere else R's
/// `long double` is a different type (binary128 on aarch64, plain `double` on
/// Windows), and this falls back to a `f64` accumulation that is **not** R's.
/// Callers that must be right on every platform ask R, via [`Reductions`].
#[cfg(target_arch = "x86_64")]
pub fn long_double_reduce(xs: &[f64], n: Option<usize>) -> f64 {
    use core::arch::asm;
    let mut out = 0.0f64;
    let cnt = n.map_or(0i64, |n| n as i64);
    unsafe {
        asm!(
            "fldz",
            "test {len}, {len}",
            "jz 3f",
            "2:",
            "fadd qword ptr [{ptr}]",
            "add {ptr}, 8",
            "dec {len}",
            "jnz 2b",
            "3:",
            "test {has_n}, {has_n}",
            "jz 4f",
            "fild qword ptr [{cnt}]",
            "fxch st(1)",
            "fdiv st(0), st(1)",
            "fstp st(1)",
            "4:",
            "fstp qword ptr [{out}]",
            ptr = inout(reg) xs.as_ptr() => _,
            len = inout(reg) xs.len() => _,
            has_n = in(reg) usize::from(n.is_some()),
            cnt = in(reg) &cnt,
            out = in(reg) &mut out,
            out("st(0)") _, out("st(1)") _,
            options(nostack)
        );
    }
    out
}

#[cfg(not(target_arch = "x86_64"))]
pub fn long_double_reduce(xs: &[f64], n: Option<usize>) -> f64 {
    let s: f64 = xs.iter().sum();
    n.map_or(s, |n| s / n as f64)
}
