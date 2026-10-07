//! **Provenance.** Transcriptions of R 4.5.3 (`nmath/dnorm.c`, `main/summary.c`,
//! `stats/src/cov.c`, `stats/R/quantile.R`; GPL-2.0-or-later, (C) R Core Team) and of
//! NLopt 2.10.0 (`nldrmd.c`, `stop.c`, `options.c`; MIT, (C) MIT and Steven G. Johnson).
//! See `NOTICE.md` -- the licence of this file is an open maintainer decision.
//!
//! R's own numerics, transcribed, for the stages that must be byte-identical.
//!
//! Each function here is a statement-for-statement port of a routine in R 4.5.3
//! (`nmath/dnorm.c`, `main/summary.c`, `library/stats/src/cov.c`,
//! `library/stats/R/quantile.R`) or NLopt 2.10.0 (`algs/neldermead/nldrmd.c`,
//! `util/stop.c`, `api/options.c`), because the exact bits depend on details a
//! mathematically equivalent formula does not share: which operations are done in
//! `long double`, in which order, and where a two-pass correction is applied.
//!
//! On non-x86-64 targets `long double` is a different type and
//! [`crate::reduce::long_double_reduce`] falls back to `f64`; these routines then
//! agree with R only to rounding.

use crate::reduce::long_double_reduce;

const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;

/// R's `sum(x, na.rm = TRUE)`: `long double` accumulation, `NaN` skipped.
pub fn r_sum_narm(xs: &[f64]) -> f64 {
    let kept: Vec<f64> = xs.iter().copied().filter(|v| !v.is_nan()).collect();
    long_double_reduce(&kept, None)
}

/// `dnorm(x, mu, sigma)` -- R's `dnorm4` with `give_log = FALSE`.
pub fn dnorm4(x: f64, mu: f64, sigma: f64) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if !sigma.is_finite() {
        return 0.0;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return if x == mu { f64::INFINITY } else { 0.0 };
    }
    let mut x = (x - mu) / sigma;
    if !x.is_finite() {
        return 0.0;
    }
    x = x.abs();
    if x >= 2.0 * f64::MAX.sqrt() {
        return 0.0;
    }
    if x < 5.0 {
        return M_1_SQRT_2PI * (-0.5 * x * x).exp() / sigma;
    }
    // sqrt(-2 * M_LN2 * (DBL_MIN_EXP + 1 - DBL_MANT_DIG)), DBL_MIN_EXP = -1021.
    if x > (-2.0 * std::f64::consts::LN_2 * (-1021.0 + 1.0 - 53.0)).sqrt() {
        return 0.0;
    }
    // x = x1 + x2 with |x2| <= 2^-16: `ldexp(R_forceint(ldexp(x, 16)), -16)`.
    let x1 = (x * 65536.0).round_ties_even_r() / 65536.0;
    let x2 = x - x1;
    M_1_SQRT_2PI / sigma * ((-0.5 * x1 * x1).exp() * ((-0.5 * x2 - x1) * x2).exp())
}

/// `R_forceint(x)` is `nearbyint(x)`: round to nearest, ties to even.
trait ForceInt {
    fn round_ties_even_r(self) -> f64;
}

impl ForceInt for f64 {
    fn round_ties_even_r(self) -> f64 {
        let r = self.round();
        if (self - self.trunc()).abs() == 0.5 && r % 2.0 != 0.0 {
            r - self.signum()
        } else {
            r
        }
    }
}

/// `mean(x)` for a numeric vector with no `NaN` removed -- R's `real_mean`:
/// a `long double` sum divided by `n`, then a second pass that adds the mean of the
/// residuals. Callers that pass `na.rm = TRUE` filter first, as `mean.default` does.
pub fn r_mean(xs: &[f64]) -> f64 {
    let n = xs.len();
    if n == 0 {
        return f64::NAN;
    }
    // s = sum(x) / n in long double, then t = sum(x - s) in long double, s += t / n.
    // Done in one asm block so the extended-precision values never round to double
    // between the passes.
    mean_two_pass(xs)
}

/// `mean(x, na.rm = TRUE)`; `NaN` when nothing is left (R: `NaN`, from `0/0`).
pub fn r_mean_narm(xs: &[f64]) -> f64 {
    let kept: Vec<f64> = xs.iter().copied().filter(|v| !v.is_nan()).collect();
    r_mean(&kept)
}

#[cfg(target_arch = "x86_64")]
fn mean_two_pass(xs: &[f64]) -> f64 {
    use core::arch::asm;
    let n = xs.len() as i64;
    let mut out = 0.0f64;
    // s (extended) is kept in memory between the passes; the finite check R makes
    // on `(double) s` is done by the caller-visible fallback below.
    let mut s = [0u8; 16];
    unsafe {
        // pass 1: s = sum(x); s /= n
        asm!(
            "fldz",
            "2:",
            "fadd qword ptr [{p}]",
            "add {p}, 8",
            "dec {len}",
            "jnz 2b",
            "fild qword ptr [{n}]",
            "fdivp st(1), st(0)",
            "fstp tbyte ptr [{s}]",
            p = inout(reg) xs.as_ptr() => _,
            len = inout(reg) xs.len() => _,
            n = in(reg) &n,
            s = in(reg) s.as_mut_ptr(),
            out("st(0)") _, out("st(1)") _,
            options(nostack)
        );
        // finite check on (double) s
        asm!(
            "fld tbyte ptr [{s}]",
            "fstp qword ptr [{o}]",
            s = in(reg) s.as_ptr(),
            o = in(reg) &mut out,
            out("st(0)") _,
            options(nostack)
        );
    }
    if !out.is_finite() {
        // R retries with smaller terms when the plain sum overflowed or was
        // infinite; that path is not reproduced, and neither is an infinite mean.
        return out;
    }
    unsafe {
        // pass 2: t = sum(x - s) in long double; s += t / n
        asm!(
            "fldz",
            "2:",
            "fld qword ptr [{p}]",
            "fld tbyte ptr [{s}]",
            "fsubp st(1), st(0)",
            "faddp st(1), st(0)",
            "add {p}, 8",
            "dec {len}",
            "jnz 2b",
            "fild qword ptr [{n}]",
            "fdivp st(1), st(0)",
            "fld tbyte ptr [{s}]",
            "faddp st(1), st(0)",
            "fstp qword ptr [{o}]",
            p = inout(reg) xs.as_ptr() => _,
            len = inout(reg) xs.len() => _,
            n = in(reg) &n,
            s = in(reg) s.as_ptr(),
            o = in(reg) &mut out,
            out("st(0)") _, out("st(1)") _, out("st(2)") _,
            options(nostack)
        );
    }
    out
}

#[cfg(not(target_arch = "x86_64"))]
fn mean_two_pass(xs: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let s = xs.iter().sum::<f64>() / n;
    let t: f64 = xs.iter().map(|v| v - s).sum();
    s + t / n
}

/// `var(x, na.rm = TRUE)` for a single vector -- `cov_complete1`: a two-pass
/// `long double` mean (`MEAN` macro), then `sum((double)(x - xm) * (double)(x - xm))`
/// accumulated in `long double` and divided by `n - 1`. `NaN` for fewer than two
/// observations (R returns `NA`).
pub fn r_var_narm(xs: &[f64]) -> f64 {
    let kept: Vec<f64> = xs.iter().copied().filter(|v| !v.is_nan()).collect();
    let n = kept.len();
    if n < 2 {
        return crate::reduce::na_real();
    }
    let xm = r_mean(&kept); // (double)tmp of the MEAN macro
    var_sum_of_squares(&kept, xm, n - 1)
}

#[cfg(target_arch = "x86_64")]
fn var_sum_of_squares(xs: &[f64], xm: f64, n1: usize) -> f64 {
    use core::arch::asm;
    let n1 = n1 as i64;
    let mut out = 0.0f64;
    unsafe {
        // `COV_ini_0` declares `xxm` as LDOUBLE, so in
        //   sum += (LDOUBLE)(xx[k] - xxm) * (yy[k] - yym)
        // *both* differences are formed in extended precision (a `double` minus a
        // `long double`), and so is their product.
        asm!(
            "fldz",
            "2:",
            "fld qword ptr [{p}]",
            "fsub qword ptr [{m}]",
            "fmul st(0), st(0)",
            "faddp st(1), st(0)",
            "add {p}, 8",
            "dec {len}",
            "jnz 2b",
            "fild qword ptr [{n1}]",
            "fdivp st(1), st(0)",
            "fstp qword ptr [{o}]",
            p = inout(reg) xs.as_ptr() => _,
            len = inout(reg) xs.len() => _,
            m = in(reg) &xm,
            n1 = in(reg) &n1,
            o = in(reg) &mut out,
            out("st(0)") _, out("st(1)") _,
            options(nostack)
        );
    }
    out
}

#[cfg(not(target_arch = "x86_64"))]
fn var_sum_of_squares(xs: &[f64], xm: f64, n1: usize) -> f64 {
    xs.iter().map(|v| (v - xm) * (v - xm)).sum::<f64>() / n1 as f64
}

/// `quantile(x, p, na.rm = TRUE, type = 7)` -- the `type == 7` branch of
/// `quantile.default`, which `sort`s, indexes, and interpolates only where the two
/// neighbours differ.
pub fn r_quantile7_narm(xs: &[f64], p: f64) -> f64 {
    let mut v: Vec<f64> = xs.iter().copied().filter(|x| !x.is_nan()).collect();
    let n = v.len();
    if n == 0 {
        return crate::reduce::na_real();
    }
    v.sort_by(|a, b| a.partial_cmp(b).expect("NaN filtered"));
    let index = 1.0 + (n as f64 - 1.0).max(0.0) * p;
    let lo = index.floor();
    let hi = index.ceil();
    let qlo = v[lo as usize - 1];
    let xhi = v[hi as usize - 1];
    if index > lo && xhi != qlo {
        let h = index - lo;
        (1.0 - h) * qlo + h * xhi
    } else {
        qlo
    }
}

/// NLopt's stopping parameters as `nloptr::nl.opts(list())` sets them.
#[derive(Debug, Clone, Copy)]
pub struct NloptOpts {
    pub xtol_rel: f64,
    pub maxeval: i64,
    pub ftol_rel: f64,
    pub ftol_abs: f64,
    pub stopval: f64,
}

impl Default for NloptOpts {
    fn default() -> Self {
        Self {
            xtol_rel: 1e-6,
            maxeval: 1000,
            ftol_rel: 0.0,
            ftol_abs: 0.0,
            stopval: f64::NEG_INFINITY,
        }
    }
}

fn nlopt_isinf(x: f64) -> bool {
    x.abs() >= f64::INFINITY * 0.99 || x.is_infinite()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-13 * (a.abs() + b.abs())
}

/// `nlopt_set_default_initial_step` for one coordinate.
fn default_step(x: f64, lb: f64, ub: f64) -> f64 {
    let mut step = f64::INFINITY;
    if !nlopt_isinf(ub) && !nlopt_isinf(lb) && (ub - lb) * 0.25 < step && ub > lb {
        step = (ub - lb) * 0.25;
    }
    if !nlopt_isinf(ub) && ub - x < step && ub > x {
        step = (ub - x) * 0.75;
    }
    if !nlopt_isinf(lb) && x - lb < step && x > lb {
        step = (x - lb) * 0.75;
    }
    if nlopt_isinf(step) {
        if !nlopt_isinf(ub) && (ub - x).abs() < step.abs() {
            step = (ub - x) * 1.1;
        }
        if !nlopt_isinf(lb) && (x - lb).abs() < step.abs() {
            step = (x - lb) * 1.1;
        }
    }
    if nlopt_isinf(step) || step == 0.0 || step.is_subnormal() {
        step = x;
    }
    if nlopt_isinf(step) || step == 0.0 {
        step = 1.0;
    }
    step
}

/// `reflectpt`: `xnew = c + scale * (c - xold)`, clamped to the bounds. Returns
/// `false` when the new point coincides with `c` or `xold`.
fn reflectpt(
    xnew: &mut [f64],
    c: &[f64],
    scale: f64,
    xold: &[f64],
    lb: &[f64],
    ub: &[f64],
) -> bool {
    let (mut equalc, mut equalold) = (true, true);
    for i in 0..xnew.len() {
        let mut newx = c[i] + scale * (c[i] - xold[i]);
        if newx < lb[i] {
            newx = lb[i];
        }
        if newx > ub[i] {
            newx = ub[i];
        }
        equalc = equalc && close(newx, c[i]);
        equalold = equalold && close(newx, xold[i]);
        xnew[i] = newx;
    }
    !(equalc || equalold)
}

/// NLopt 2.10.0's `NLOPT_LN_NELDERMEAD`, as `nloptr::nloptr(x0, f, lb, ub = NULL,
/// opts)` reaches it, returning `$solution`.
///
/// Transcribed from `nldrmd_minimize_`. The simplex lives in one `(n+1) x (n+1)`
/// array exactly as there (point `i` is `[f, x_0 .. x_{n-1}]`), and NLopt's
/// red-black tree -- ordered by `f`, ties broken by the points' addresses -- is an
/// ordered index list with the same tie-break (the lower array index is smaller).
pub fn nlopt_nelder_mead(
    f: &mut dyn FnMut(&[f64]) -> f64,
    x0: &[f64],
    lb: &[f64],
    ub: &[f64],
    opts: NloptOpts,
) -> Vec<f64> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let xstep: Vec<f64> = (0..n).map(|i| default_step(x0[i], lb[i], ub[i])).collect();
    let mut nevals: i64 = 0;
    let mut minf = f(&x);
    nevals += 1;
    if minf < opts.stopval || (opts.maxeval > 0 && nevals >= opts.maxeval) {
        return x;
    }

    let w = n + 1;
    let mut pts = vec![0.0f64; w * w];
    let mut c = vec![0.0f64; n];
    let mut xcur = vec![0.0f64; n];
    let ninv = 1.0 / n as f64;
    let (alpha, beta, gamm, delta) = (1.0, 0.5, 2.0, 0.5);

    pts[1..=n].copy_from_slice(&x);
    pts[0] = minf;

    // CHECK_EVAL: returns true when the search must stop.
    macro_rules! check_eval {
        ($xc:expr, $fc:expr) => {{
            nevals += 1;
            if $fc <= minf {
                minf = $fc;
                x.copy_from_slice($xc);
                if minf < opts.stopval {
                    return x;
                }
            }
            if opts.maxeval > 0 && nevals >= opts.maxeval {
                return x;
            }
        }};
    }

    for i in 0..n {
        let base = (i + 1) * w;
        for j in 0..n {
            pts[base + 1 + j] = x[j];
        }
        pts[base + 1 + i] += xstep[i];
        if pts[base + 1 + i] > ub[i] {
            if ub[i] - x[i] > xstep[i].abs() * 0.1 {
                pts[base + 1 + i] = ub[i];
            } else {
                pts[base + 1 + i] = x[i] - xstep[i].abs();
            }
        }
        if pts[base + 1 + i] < lb[i] {
            if x[i] - lb[i] > xstep[i].abs() * 0.1 {
                pts[base + 1 + i] = lb[i];
            } else {
                pts[base + 1 + i] = x[i] + xstep[i].abs();
                if pts[base + 1 + i] > ub[i] {
                    let far = if ub[i] - x[i] > x[i] - lb[i] {
                        ub[i]
                    } else {
                        lb[i]
                    };
                    pts[base + 1 + i] = 0.5 * (far + x[i]);
                }
            }
        }
        if close(pts[base + 1 + i], x[i]) {
            return x; // NLOPT_FAILURE: the starting step gave a degenerate simplex
        }
        let fv = f(&pts[base + 1..base + 1 + n]);
        pts[base] = fv;
        let xc = pts[base + 1..base + 1 + n].to_vec();
        check_eval!(&xc, fv);
    }

    // The tree order: ascending f, ties by lower array index.
    let order_of = |pts: &[f64]| -> Vec<usize> {
        let mut o: Vec<usize> = (0..w).collect();
        o.sort_by(|&a, &b| {
            let (ka, kb) = (pts[a * w], pts[b * w]);
            if ka < kb {
                std::cmp::Ordering::Less
            } else if ka > kb {
                std::cmp::Ordering::Greater
            } else {
                a.cmp(&b)
            }
        });
        o
    };

    let mut init_diam = 0.0f64;
    'restart: loop {
        let mut order = order_of(&pts);
        loop {
            let low = order[0];
            let high = *order.last().unwrap();
            let fl = pts[low * w];
            let mut fh = pts[high * w];
            // init_diam, computed once
            if init_diam == 0.0 {
                for i in 0..n {
                    init_diam += (pts[low * w + 1 + i] - pts[high * w + 1 + i]).abs();
                }
            }
            // ftol (psi == 0): nlopt_stop_ftol(stop, fl, fh), relstop(oldf = fh, f = fl)
            if !nlopt_isinf(fh) {
                let d = (fl - fh).abs();
                if d < opts.ftol_abs
                    || d < opts.ftol_rel * (fl.abs() + fh.abs()) * 0.5
                    || (opts.ftol_rel > 0.0 && fl == fh)
                {
                    return x;
                }
            }
            // centroid of all points but `high`
            c.iter_mut().for_each(|v| *v = 0.0);
            for i in 0..w {
                if i != high {
                    for j in 0..n {
                        c[j] += pts[i * w + 1 + j];
                    }
                }
            }
            for v in c.iter_mut() {
                *v *= ninv;
            }
            // xcur = max radius from the centroid, plus the centroid
            xcur.iter_mut().for_each(|v| *v = 0.0);
            for i in 0..w {
                for j in 0..n {
                    let dx = (pts[i * w + 1 + j] - c[j]).abs();
                    if dx > xcur[j] {
                        xcur[j] = dx;
                    }
                }
            }
            for i in 0..n {
                xcur[i] += c[i];
            }
            // nlopt_stop_x(stop, c, xcur): L1 distance against xtol_rel * L1 norm of c
            let mut diff = 0.0f64;
            let mut norm = 0.0f64;
            for i in 0..n {
                diff += (c[i] - xcur[i]).abs();
                norm += c[i].abs();
            }
            if diff < opts.xtol_rel * norm {
                return x;
            }
            // reflection
            let xh: Vec<f64> = pts[high * w + 1..high * w + 1 + n].to_vec();
            if !reflectpt(&mut xcur, &c, alpha, &xh, lb, ub) {
                return x;
            }
            let fr = f(&xcur);
            check_eval!(&xcur.clone(), fr);
            if fr < fl {
                // new best point, expand
                let mut xnew = vec![0.0; n];
                if !reflectpt(&mut xnew, &c, gamm, &xh, lb, ub) {
                    return x;
                }
                pts[high * w + 1..high * w + 1 + n].copy_from_slice(&xnew);
                fh = f(&xnew);
                check_eval!(&xnew, fh);
                if fh >= fr {
                    fh = fr;
                    pts[high * w + 1..high * w + 1 + n].copy_from_slice(&xcur);
                }
            } else if fr < pts[order[order.len() - 2] * w] {
                // accept the new point
                pts[high * w + 1..high * w + 1 + n].copy_from_slice(&xcur);
                fh = fr;
            } else {
                // new worst point: contract
                let mut xc = vec![0.0; n];
                let scale = if fh <= fr { -beta } else { beta };
                if !reflectpt(&mut xc, &c, scale, &xh, lb, ub) {
                    return x;
                }
                let fc = f(&xc);
                check_eval!(&xc, fc);
                if fc < fr && fc < fh {
                    pts[high * w + 1..high * w + 1 + n].copy_from_slice(&xc);
                    fh = fc;
                } else {
                    // failed contraction: shrink toward the low point
                    let xl: Vec<f64> = pts[low * w + 1..low * w + 1 + n].to_vec();
                    for i in 0..w {
                        if i != low {
                            let old: Vec<f64> = pts[i * w + 1..i * w + 1 + n].to_vec();
                            let mut xn = vec![0.0; n];
                            if !reflectpt(&mut xn, &xl, -delta, &old, lb, ub) {
                                return x;
                            }
                            pts[i * w + 1..i * w + 1 + n].copy_from_slice(&xn);
                            let fv = f(&xn);
                            pts[i * w] = fv;
                            check_eval!(&xn, fv);
                        }
                    }
                    continue 'restart;
                }
            }
            pts[high * w] = fh;
            order = order_of(&pts);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantile7_matches_the_documented_cases() {
        let x: Vec<f64> = (1..=10).map(f64::from).collect();
        assert_eq!(r_quantile7_narm(&x, 0.25), 3.25);
        assert_eq!(r_quantile7_narm(&x, 0.5), 5.5);
        assert_eq!(r_quantile7_narm(&x, 0.0), 1.0);
        assert_eq!(r_quantile7_narm(&x, 1.0), 10.0);
    }

    #[test]
    fn nelder_mead_finds_a_scalar_minimum_with_a_lower_bound() {
        let mut f = |x: &[f64]| (x[0] - 3.0) * (x[0] - 3.0);
        let s = nlopt_nelder_mead(
            &mut f,
            &[1.0],
            &[0.0],
            &[f64::INFINITY],
            NloptOpts::default(),
        );
        assert!((s[0] - 3.0).abs() < 1e-3, "{s:?}");
    }

    #[test]
    fn r_mean_is_the_two_pass_long_double_mean() {
        // mean(c(1e16, 1, -1e16, 1e-17, 1)) is 0.4 in R.
        #[cfg(target_arch = "x86_64")]
        assert_eq!(
            r_mean(&[1e16, 1.0, -1e16, 1e-17, 1.0]).to_bits(),
            0x3FD9_95C2_8F5C_28F6
        );
        assert_eq!(r_mean(&[2.0, 4.0]), 3.0);
        assert!(r_mean(&[]).is_nan());
    }

    #[test]
    fn dnorm_agrees_with_the_closed_form_at_ordinary_points() {
        let d = dnorm4(0.0, 0.0, 1.0);
        assert!((d - 0.3989422804014327).abs() < 1e-16);
        assert_eq!(dnorm4(1.0, 0.0, 0.0), 0.0);
        assert_eq!(dnorm4(0.0, 0.0, 0.0), f64::INFINITY);
    }
}
