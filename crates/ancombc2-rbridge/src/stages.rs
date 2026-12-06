//! Production stages and their probes that run on R's own BLAS/LAPACK.
//!
//! The C shim (`r/ANCOMBC/src/init.c`) installs the BLAS/LAPACK entry points R is
//! linked to at package load ([`ancombc2_rb_set_native_linalg`]); every routine here
//! then performs R's dispatch around them exactly (see
//! `ancombc2_core::matrix::native`). Buffers are owned by R; Rust only fills them.

use crate::abi::{set_error, RB_ERR_ARGS, RB_ERR_PANIC, RB_OK};
use ancombc2_core::matrix::native::{self, NativeError, NativeLinalg};
use std::panic::{catch_unwind, AssertUnwindSafe};

/// Status for a computation that stopped where R raises an error (so the caller
/// must run R's own code, which raises it with R's message).
pub const RB_DECLINE: i32 = 5;

/// Run `f`, mapping a panic to [`RB_ERR_PANIC`] and a [`NativeError`] to
/// [`RB_DECLINE`].
fn guarded(what: &str, f: impl FnOnce() -> Result<(), NativeError>) -> i32 {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(Ok(())) => RB_OK,
        Ok(Err(e)) => {
            set_error(format!("{what}: {e:?}"));
            RB_DECLINE
        }
        Err(_) => {
            set_error(format!("panic in {what}"));
            RB_ERR_PANIC
        }
    }
}

/// Install R's BLAS/LAPACK (called once from `R_init_ANCOMBC`).
///
/// # Safety
///
/// The pointers must be the C shim's wrappers with the documented signatures.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_set_native_linalg(
    dgemm: native::DgemmFn,
    dgemv: native::DgemvFn,
    dgesdd: native::DgesddFn,
    dpotrf: native::DpotFn,
    dpotri: native::DpotFn,
    ddot: native::DdotFn,
    daxpy: native::DaxpyFn,
    dscal: native::DscalFn,
    dnrm2: native::Dnrm2Fn,
) -> i32 {
    native::set_native(NativeLinalg {
        dgemm,
        dgemv,
        dgesdd,
        dpotrf,
        dpotri,
        ddot,
        daxpy,
        dscal,
        dnrm2,
    });
    RB_OK
}

/// **`%*%` probe**: `z = x %*% y` with R's dispatch on R's BLAS.
///
/// # Safety
///
/// `x` holds `nrx * ncx`, `y` `nry * ncy` and `z` `nrx * ncy` doubles.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_native_matprod(
    x: *const f64,
    nrx: i64,
    ncx: i64,
    y: *const f64,
    nry: i64,
    ncy: i64,
    z: *mut f64,
) -> i32 {
    if native::native().is_none() {
        set_error("R's BLAS was not installed");
        return RB_ERR_ARGS;
    }
    let (nrx, ncx, nry, ncy) = (nrx as usize, ncx as usize, nry as usize, ncy as usize);
    guarded("matprod", || {
        let xs = std::slice::from_raw_parts(x, nrx * ncx);
        let ys = std::slice::from_raw_parts(y, nry * ncy);
        let out = native::r_matprod(xs, nrx, ncx, ys, nry, ncy);
        std::slice::from_raw_parts_mut(z, nrx * ncy).copy_from_slice(&out);
        Ok(())
    })
}

/// **Linear-algebra probe.** `what`: 0 `MASS::ginv(x)` (`out` is `p x n`),
/// 1 `chol(x)` (`n x n`), 2 `chol2inv(x)` (`n x n`). `x` is `n x p`, column-major.
/// Returns [`RB_DECLINE`] where R raises an error.
///
/// # Safety
///
/// `x` holds `n * p` doubles and `out` `n * p` doubles.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_native_linalg_probe(
    what: i32,
    x: *const f64,
    n: i64,
    p: i64,
    out: *mut f64,
) -> i32 {
    if native::native().is_none() {
        set_error("R's LAPACK was not installed");
        return RB_ERR_ARGS;
    }
    let (n, p) = (n as usize, p as usize);
    guarded("linalg probe", || {
        let xs = std::slice::from_raw_parts(x, n * p);
        let r = match what {
            0 => native::mass_ginv(xs, n, p)?,
            1 => native::r_chol(xs, n)?,
            2 => native::r_chol2inv(xs, n)?,
            _ => return Err(NativeError::Empty),
        };
        std::slice::from_raw_parts_mut(out, r.len()).copy_from_slice(&r);
        Ok(())
    })
}

/// `p.adjust` method code shared with the R wrappers: 0 holm, 1 hochberg, 2 hommel,
/// 3 bonferroni, 4 BH, 5 BY, 6 none.
fn adjust_method(code: i32) -> Option<ancombc2_core::stats::AdjustMethod> {
    use ancombc2_core::stats::AdjustMethod as M;
    Some(match code {
        0 => M::Holm,
        1 => M::Hochberg,
        2 => M::Hommel,
        3 => M::Bonferroni,
        4 => M::Bh,
        5 => M::By,
        6 => M::None,
        _ => return None,
    })
}

/// `2 * pt(abs(w), df, lower.tail = FALSE)`, R's arithmetic.
#[inline]
pub(crate) fn two_sided_t(w: f64, df: f64) -> f64 {
    2.0 * ancombc2_core::stats::rmath::pt(w.abs(), df, false, false)
}

/// **Primary results** (`ancombc_prep.R`, `.ancombc2_core` steps 3-4), production:
///
/// ```r
/// var_hat = sweep(var_hat, 2, var_delta, "+") + 2 * sqrt(sweep(var_hat, 2, var_delta, "*"))
/// s02 = apply(var_hat, 2, function(x) quantile(x, s0_perc, na.rm = TRUE))   # or 0
/// var_hat = t(t(var_hat) + s02); var_hat[is.na(beta_hat)] = NA; se_hat = sqrt(var_hat)
/// W = beta_hat/se_hat
/// p_hat = 2 * pt(abs(W), df = dof, lower.tail = FALSE); p_hat[is.na(p_hat)] = 1
/// q_hat = apply(p_hat, 2, p.adjust, method); diff_abn = q_hat <= alpha & !is.na(q_hat)
/// ```
///
/// Every matrix is `n x p` **column-major** (R's layout). `s0_perc < 0` means `NULL`.
/// `diff` receives 0/1.
///
/// # Safety
///
/// Inputs hold `n * p` doubles (`var_delta` `p`); every output `n * p`.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_primary(
    n: i64,
    p: i64,
    beta: *const f64,
    var_hat: *const f64,
    var_delta: *const f64,
    s0_perc: f64,
    dof: *const f64,
    method: i32,
    alpha: f64,
    var_out: *mut f64,
    se_out: *mut f64,
    w_out: *mut f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    use ancombc2_core::correct::{add_bias_variance, regularised_variances, wald_statistics};
    let Some(m) = adjust_method(method) else {
        set_error("unknown p.adjust method");
        return RB_ERR_ARGS;
    };
    let (n, p) = (n as usize, p as usize);
    guarded("primary results", || {
        let col = |ptr: *const f64| std::slice::from_raw_parts(ptr, n * p);
        // column-major (R) -> row-major (core)
        let to_rows = |c: &[f64]| {
            let mut r = vec![0.0; n * p];
            for k in 0..p {
                for i in 0..n {
                    r[i * p + k] = c[i + k * n];
                }
            }
            r
        };
        let b = to_rows(col(beta));
        let v = to_rows(col(var_hat));
        let vd = std::slice::from_raw_parts(var_delta, p);
        let perc = if s0_perc < 0.0 { None } else { Some(s0_perc) };
        let var_bc = add_bias_variance(&v, n, p, vd);
        let (var, se) = regularised_variances(&var_bc, &b, n, p, perc);
        let w = wald_statistics(&b, &se);
        let dofs = col(dof);
        let (vo, so, wo, po, qo, dout) = (
            std::slice::from_raw_parts_mut(var_out, n * p),
            std::slice::from_raw_parts_mut(se_out, n * p),
            std::slice::from_raw_parts_mut(w_out, n * p),
            std::slice::from_raw_parts_mut(p_out, n * p),
            std::slice::from_raw_parts_mut(q_out, n * p),
            std::slice::from_raw_parts_mut(diff_out, n * p),
        );
        for k in 0..p {
            let mut pcol = vec![0.0; n];
            for i in 0..n {
                let (r, c) = (i * p + k, i + k * n);
                vo[c] = var[r];
                so[c] = se[r];
                wo[c] = w[r];
                let pv = two_sided_t(w[r], dofs[c]);
                pcol[i] = if pv.is_nan() { 1.0 } else { pv };
                po[c] = pcol[i];
            }
            let q = ancombc2_core::stats::p_adjust(&pcol, m, None);
            for i in 0..n {
                let c = i + k * n;
                qo[c] = q[i];
                dout[c] = i32::from(q[i] <= alpha && !q[i].is_nan());
            }
        }
        Ok(())
    })
}

/// R's `NA_real_`.
#[inline]
pub(crate) fn na_real() -> f64 {
    f64::from_bits(0x7FF0_0000_0000_07A2)
}

/// The ANCOM-BC global (Wald-type F) statistic for one taxon, `.ancombc_global_F`'s
/// loop body with `dof` given:
///
/// ```r
/// W_global <- try(t(b) %*% MASS::ginv(V) %*% b)   # error -> W = NA, p = 1
/// p = 2 * min(pf(W, n_grp, dof_i), pf(W, n_grp, dof_i, lower.tail = FALSE))
/// ```
///
/// `b` has `k` entries and `v` is `k x k` column-major. Returns `(W, p)`.
pub(crate) fn global_f_one(b: &[f64], v: &[f64], k: usize, dof_i: f64) -> (f64, f64) {
    use ancombc2_core::matrix::native::{mass_ginv, r_matprod};
    use ancombc2_core::stats::rmath::pf;
    let g = match mass_ginv(v, k, k) {
        Ok(g) => g,
        Err(_) => return (na_real(), 1.0),
    };
    // t(b) %*% G is 1 x k; then (1 x k) %*% b.
    let tg = r_matprod(b, 1, k, &g, k, k);
    let w = r_matprod(&tg, 1, k, b, k, 1)[0];
    let n_grp = k as f64;
    let lo = pf(w, n_grp, dof_i, true, false);
    let up = pf(w, n_grp, dof_i, false, false);
    // R's min(a, b): a NaN wins (NA over NaN); otherwise the smaller, first on a tie.
    let m = if lo.is_nan() || up.is_nan() {
        if lo.is_nan() {
            lo
        } else {
            up
        }
    } else if up < lo {
        up
    } else {
        lo
    };
    (w, 2.0 * m)
}

/// Group sub-vector and sub-matrix of taxon `i`: `beta[i, g]` and `vcov[[i]][g, g]`.
unsafe fn group_slices(
    beta: &[f64],
    n: usize,
    p: usize,
    vcov_i: *const f64,
    i: usize,
    g: &[i32],
) -> (Vec<f64>, Vec<f64>) {
    let k = g.len();
    let vi = std::slice::from_raw_parts(vcov_i, p * p);
    let mut b = vec![0.0; k];
    let mut v = vec![0.0; k * k];
    for (a, &ga) in g.iter().enumerate() {
        b[a] = beta[i + ga as usize * n];
        for (c, &gc) in g.iter().enumerate() {
            v[a + c * k] = vi[ga as usize + gc as usize * p];
        }
    }
    (b, v)
}

/// `(W, p)` of the global test for every taxon (before `p.adjust`).
unsafe fn global_f_all(
    beta: &[f64],
    n: usize,
    p: usize,
    vcov: &[*const f64],
    g: &[i32],
    dof: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let mut w = vec![0.0; n];
    let mut pv = vec![0.0; n];
    for i in 0..n {
        let (b, v) = group_slices(beta, n, p, vcov[i], i, g);
        let (wi, pi) = global_f_one(&b, &v, g.len(), dof[i]);
        w[i] = wi;
        pv[i] = pi;
    }
    (w, pv)
}

/// **Global test**, production (`.ancombc_global_F` with `dof` given). `beta` is
/// `n x p` column-major; `vcov` points at `n` column-major `p x p` matrices; `group`
/// holds the `k` 0-based indices of the group coefficients; `dof` has `n` entries
/// (each taxon's single residual degree of freedom). Writes `W`, `p_val`, `q_val`
/// (after `q[is.na(q)] = 1`) and `diff_abn` (0/1), each of length `n`.
///
/// # Safety
///
/// Pointer sizes as stated.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_global_f(
    n: i64,
    p: i64,
    beta: *const f64,
    vcov: *const *const f64,
    k: i64,
    group: *const i32,
    dof: *const f64,
    method: i32,
    alpha: f64,
    w_out: *mut f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    let Some(m) = adjust_method(method) else {
        set_error("unknown p.adjust method");
        return RB_ERR_ARGS;
    };
    let (n, p, k) = (n as usize, p as usize, k as usize);
    guarded("global test", || {
        let beta = std::slice::from_raw_parts(beta, n * p);
        let vcov = std::slice::from_raw_parts(vcov, n);
        let g = std::slice::from_raw_parts(group, k);
        let dof = std::slice::from_raw_parts(dof, n);
        let (wo, po) = (
            std::slice::from_raw_parts_mut(w_out, n),
            std::slice::from_raw_parts_mut(p_out, n),
        );
        let (w, pv) = global_f_all(beta, n, p, vcov, g, dof);
        wo.copy_from_slice(&w);
        po.copy_from_slice(&pv);
        // p.adjust's default n is length(p) *after* NAs are dropped (a lazy default).
        let q = ancombc2_core::stats::p_adjust(po, m, None);
        let (qo, dout) = (
            std::slice::from_raw_parts_mut(q_out, n),
            std::slice::from_raw_parts_mut(diff_out, n),
        );
        for i in 0..n {
            qo[i] = if q[i].is_nan() { 1.0 } else { q[i] };
            dout[i] = i32::from(qo[i] <= alpha);
        }
        Ok(())
    })
}

/// **Pairwise comparisons**, production (`.ancombc_pair` + `.mdfdr("pairwise")` with
/// the fixed-effects global screen). With `m = k (k + 1) / 2` columns ordered as
/// `c(groups, combn pairs)`, writes `n x m` column-major `beta`, `se`, `W`, `p`, `q`
/// and `diff` (0/1). Returns [`RB_DECLINE`] where the reference itself errors
/// (`hommel` with no taxon passing the screen).
///
/// # Safety
///
/// Pointer sizes as stated; each output holds `n * m` values.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_pairwise(
    n: i64,
    p: i64,
    beta: *const f64,
    vcov: *const *const f64,
    k: i64,
    group: *const i32,
    dof: *const f64,
    fwer_method: i32,
    alpha: f64,
    beta_out: *mut f64,
    se_out: *mut f64,
    w_out: *mut f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    use ancombc2_core::stats::{p_adjust_n_checked, AdjustMethod};
    let Some(fm) = adjust_method(fwer_method) else {
        set_error("unknown p.adjust method");
        return RB_ERR_ARGS;
    };
    let (n, p, k) = (n as usize, p as usize, k as usize);
    let m = k + k * (k - 1) / 2;
    guarded("pairwise", || {
        let beta = std::slice::from_raw_parts(beta, n * p);
        let vcov = std::slice::from_raw_parts(vcov, n);
        let g = std::slice::from_raw_parts(group, k);
        let dof = std::slice::from_raw_parts(dof, n);
        // The screen: .ancombc_global_F(p_adj_method = "BH"), R = sum(diff_abn).
        let (_, pg) = global_f_all(beta, n, p, vcov, g, dof);
        let qg = ancombc2_core::stats::p_adjust(&pg, AdjustMethod::Bh, None);
        let screen: Vec<bool> = qg
            .iter()
            .map(|&q| {
                let q = if q.is_nan() { 1.0 } else { q };
                q <= alpha
            })
            .collect();
        let r_count = screen.iter().filter(|&&s| s).count();
        if r_count == 0 && matches!(fm, AdjustMethod::Hommel | AdjustMethod::By) {
            // p.adjust(n = Inf): hommel's rep.int(1, Inf) and BY's 1L:n are errors in R.
            return Err(NativeError::Lapack("hommel with n = Inf", 0));
        }
        // (length(x) * n_tax) is an integer product, then `/ R` in double.
        let n_adj = (m * n) as f64 / r_count as f64;
        let out = |ptr: *mut f64| std::slice::from_raw_parts_mut(ptr, n * m);
        let (bo, so, wo, po, qo) = (
            out(beta_out),
            out(se_out),
            out(w_out),
            out(p_out),
            out(q_out),
        );
        let dout = std::slice::from_raw_parts_mut(diff_out, n * m);
        // combn(k, 2) in R's order: (1,2), (1,3), ..., (1,k), (2,3), ...
        let mut pairs = Vec::with_capacity(m - k);
        for a in 0..k {
            for b in a + 1..k {
                pairs.push((a, b));
            }
        }
        let ld_sum2 = |x: f64, y: f64| ancombc2_core::reduce::long_double_reduce(&[x, y], None);
        for i in 0..n {
            let (b, v) = group_slices(beta, n, p, vcov[i], i, g);
            for c in 0..m {
                let (bp, vp) = if c < k {
                    (b[c], v[c + c * k])
                } else {
                    let (a, bb) = pairs[c - k];
                    // base::diff(c(x[a], x[b])) = x[b] - x[a]
                    let d = b[bb] - b[a];
                    // .var_diff(V[c(b, a), c(b, a)]): sum(diag) - sum(odiag), each a
                    // long-double `sum`; odiag in column-major order: [2,1], [1,2].
                    let sd = ld_sum2(v[bb + bb * k], v[a + a * k]);
                    let so_ = ld_sum2(v[a + bb * k], v[bb + a * k]);
                    (d, sd - so_)
                };
                let idx = i + c * n;
                bo[idx] = bp;
                let se = ancombc2_core::reduce::r_sqrt(vp);
                so[idx] = se;
                let w = bp / se;
                wo[idx] = w;
                // p_val = 2 * pt(abs(W), dof); p_val * screen_ind; p == 0 -> 1; NA -> 1
                let mut pv = two_sided_t(w, dof[i]) * if screen[i] { 1.0 } else { 0.0 };
                if pv == 0.0 || pv.is_nan() {
                    pv = 1.0;
                }
                po[idx] = pv;
            }
        }
        for i in 0..n {
            let row: Vec<f64> = (0..m).map(|c| po[i + c * n]).collect();
            let Some(q) = p_adjust_n_checked(&row, fm, n_adj) else {
                return Err(NativeError::Lapack("p.adjust with this n", 0));
            };
            for c in 0..m {
                let idx = i + c * n;
                qo[idx] = q[c];
                dout[idx] = i32::from(q[c] <= alpha);
            }
        }
        Ok(())
    })
}

/// **Dunnett's type test**, production (`.ancombc_dunn` with `.dunn_global` and
/// `.mdfdr("dunnet")`). `beta`, `var` and `dof` are the `n x k` column-major group
/// sub-matrices; `seed` is R's `.Random.seed` (`seed_len` ints), advanced in place on
/// success exactly as `B` rounds of `rt(n * k, dof)` advance it in R. Writes `se`, `W`,
/// `p`, `q` (`n x k`) and `diff` (0/1).
///
/// Returns [`RB_DECLINE`] -- with `seed` untouched -- for an RNG state not ported or a
/// case where the reference itself errors (hommel / BY with nothing passing the screen).
///
/// # Safety
///
/// Pointer sizes as stated.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_dunnett(
    n: i64,
    k: i64,
    beta: *const f64,
    var: *const f64,
    dof: *const f64,
    b_iter: i64,
    fwer_method: i32,
    alpha: f64,
    seed: *mut i32,
    seed_len: i64,
    se_out: *mut f64,
    w_out: *mut f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        dunnett_inner(
            n,
            k,
            beta,
            var,
            dof,
            b_iter,
            fwer_method,
            alpha,
            seed,
            seed_len,
            se_out,
            w_out,
            p_out,
            q_out,
            diff_out,
        )
    })) {
        Ok(st) => st,
        Err(_) => {
            set_error("Dunnett test: Rust panic");
            RB_ERR_PANIC
        }
    }
}

#[allow(clippy::too_many_arguments)]
unsafe fn dunnett_inner(
    n: i64,
    k: i64,
    beta: *const f64,
    var: *const f64,
    dof: *const f64,
    b_iter: i64,
    fwer_method: i32,
    alpha: f64,
    seed: *mut i32,
    seed_len: i64,
    se_out: *mut f64,
    w_out: *mut f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    use ancombc2_core::stats::rmath::rng::RngState;
    use ancombc2_core::stats::{p_adjust_n_checked, AdjustMethod};
    let Some(fm) = adjust_method(fwer_method) else {
        set_error("unknown p.adjust method");
        return RB_ERR_ARGS;
    };
    let (n, k, nk) = (n as usize, k as usize, (n * k) as usize);
    let seed = std::slice::from_raw_parts_mut(seed, seed_len as usize);
    let Some((mut rng, code)) = RngState::from_seed(seed) else {
        return RB_DECLINE;
    };
    let beta = std::slice::from_raw_parts(beta, nk);
    let var = std::slice::from_raw_parts(var, nk);
    let dof = std::slice::from_raw_parts(dof, nk);
    let se: Vec<f64> = var
        .iter()
        .map(|&v| ancombc2_core::reduce::r_sqrt(v))
        .collect();
    let w: Vec<f64> = beta.iter().zip(&se).map(|(&b, &s)| b / s).collect();
    // max(abs(x), na.rm = TRUE) over a row: -Inf when every entry is NA/NaN.
    let row_max = |m: &[f64], i: usize| {
        let mut s = f64::NEG_INFINITY;
        for j in 0..k {
            let v = m[i + j * n].abs();
            if !v.is_nan() && v > s {
                s = v;
            }
        }
        s
    };
    let w_global: Vec<f64> = (0..n).map(|i| row_max(&w, i)).collect();
    let mut count = vec![0.0f64; n];
    let mut draws = vec![0.0; nk];
    for _ in 0..b_iter {
        for (d, &df) in draws.iter_mut().zip(dof) {
            *d = rng.rt(df);
        }
        for i in 0..n {
            // rowSums(W_global_null > W_global, na.rm = TRUE)
            if row_max(&draws, i) > w_global[i] {
                count[i] += 1.0;
            }
        }
    }
    let inv_b = 1.0 / b_iter as f64;
    let p_global: Vec<f64> = count.iter().map(|&c| inv_b * c).collect();
    let q_global = ancombc2_core::stats::p_adjust(&p_global, AdjustMethod::Bh, None);
    let screen: Vec<bool> = q_global
        .iter()
        .map(|&q| (if q.is_nan() { 1.0 } else { q }) <= alpha)
        .collect();
    let r_count = screen.iter().filter(|&&s| s).count();
    if r_count == 0 && matches!(fm, AdjustMethod::Hommel | AdjustMethod::By) {
        return RB_DECLINE;
    }
    let n_adj = nk as f64 / r_count as f64;
    let out = |ptr: *mut f64| std::slice::from_raw_parts_mut(ptr, nk);
    let (so, wo, po, qo) = (out(se_out), out(w_out), out(p_out), out(q_out));
    let dout = std::slice::from_raw_parts_mut(diff_out, nk);
    so.copy_from_slice(&se);
    wo.copy_from_slice(&w);
    for idx in 0..nk {
        let i = idx % n;
        let mut pv = two_sided_t(w[idx], dof[idx]) * if screen[i] { 1.0 } else { 0.0 };
        if pv == 0.0 || pv.is_nan() {
            pv = 1.0;
        }
        po[idx] = pv;
    }
    for i in 0..n {
        let row: Vec<f64> = (0..k).map(|c| po[i + c * n]).collect();
        let Some(q) = p_adjust_n_checked(&row, fm, n_adj) else {
            return RB_DECLINE;
        };
        for c in 0..k {
            qo[i + c * n] = q[c];
            dout[i + c * n] = i32::from(q[c] <= alpha);
        }
    }
    seed.copy_from_slice(&rng.to_seed(code));
    RB_OK
}

/// `.safe_inverse_spd(A)`: `chol2inv(chol((A + t(A)) / 2))`, retried once with a
/// `1e-8` ridge; `Err` where the retry also fails (R raises the error).
fn safe_inverse_spd(a: &[f64], k: usize) -> Result<Vec<f64>, NativeError> {
    use ancombc2_core::matrix::native::{r_chol, r_chol2inv};
    let mut s = vec![0.0; k * k];
    for j in 0..k {
        for i in 0..k {
            s[i + j * k] = (a[i + j * k] + a[j + i * k]) / 2.0;
        }
    }
    match r_chol(&s, k).and_then(|r| r_chol2inv(&r, k)) {
        Ok(p) => Ok(p),
        Err(_) => {
            for j in 0..k {
                for i in 0..k {
                    s[i + j * k] += 1e-8 * if i == j { 1.0 } else { 0.0 };
                }
            }
            r_chol(&s, k).and_then(|r| r_chol2inv(&r, k))
        }
    }
}

/// `.constrain_est(beta_hat, vcov_hat, contrast)` given `P = .safe_inverse_spd(vcov)`.
/// `contrast` is `m x k` column-major. `solve.QP`'s errors -- including `.Fortran`'s
/// refusal of non-finite arguments -- become zeros, as the reference's `try` makes them.
fn constrain_est(beta: &[f64], p: &[f64], k: usize, contrast: &[f64], m: usize) -> Vec<f64> {
    use ancombc2_core::matrix::native::r_matprod;
    let mut dmat = vec![0.0; k * k];
    for x in 0..k * k {
        dmat[x] = 2.0 * p[x];
    }
    let mut dsym = vec![0.0; k * k];
    for j in 0..k {
        for i in 0..k {
            dsym[i + j * k] = (dmat[i + j * k] + dmat[j + i * k]) / 2.0;
        }
    }
    for i in 0..k {
        dsym[i + i * k] += 1e-10;
    }
    let dvec: Vec<f64> = r_matprod(p, k, k, beta, k, 1)
        .iter()
        .map(|v| 2.0 * v)
        .collect();
    let mut amat = vec![0.0; k * m];
    for c in 0..m {
        for i in 0..k {
            amat[i + c * k] = contrast[c + i * m];
        }
    }
    let bvec = vec![0.0; m];
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    if !(finite(&dsym) && finite(&dvec) && finite(&amat)) {
        return vec![0.0; k];
    }
    ancombc2_core::quadprog::solve_qp(&dsym, &dvec, k, &amat, &bvec, m, 0)
        .unwrap_or_else(|_| vec![0.0; k])
}

/// `.l_infty(beta_opt, node)`: `max(abs(b[node]), abs(b[node] - b[k]), na.rm = TRUE)`.
fn l_infty(b: &[f64], node: &[i32]) -> f64 {
    let last = b[b.len() - 1];
    let mut s = f64::NEG_INFINITY;
    for v in node
        .iter()
        .map(|&j| b[j as usize].abs())
        .chain(node.iter().map(|&j| (b[j as usize] - last).abs()))
    {
        if !v.is_nan() && v > s {
            s = v;
        }
    }
    s
}

/// Inputs shared by the two trend calls. `contrast[j]` is `m[j] x k`; `sel` is the
/// `n_con x k` (row-major) 0-based columns of the unlisted optimum that `grepl(name_j)`
/// selects (exactly `k` each, checked in R); `node[j]` 0-based positions within them.
struct TrendSpec<'a> {
    k: usize,
    contrast: Vec<&'a [f64]>,
    m: Vec<usize>,
    sel: &'a [i32],
    node: Vec<&'a [i32]>,
}

impl TrendSpec<'_> {
    fn n_con(&self) -> usize {
        self.contrast.len()
    }
    /// The unlisted optimum (`n_con * k`) for one coefficient vector.
    fn optimum(&self, beta: &[f64], p: &[f64]) -> Vec<f64> {
        let mut out = Vec::with_capacity(self.n_con() * self.k);
        for j in 0..self.n_con() {
            out.extend(constrain_est(beta, p, self.k, self.contrast[j], self.m[j]));
        }
        out
    }
    /// `l[j] = .l_infty(opt[sel_j], node_j)` for each trend.
    fn l_row(&self, opt: &[f64]) -> Vec<f64> {
        (0..self.n_con())
            .map(|j| {
                let b: Vec<f64> = self.sel[j * self.k..(j + 1) * self.k]
                    .iter()
                    .map(|&c| opt[c as usize])
                    .collect();
                l_infty(&b, self.node[j])
            })
            .collect()
    }
}

unsafe fn trend_spec<'a>(
    k: usize,
    n_con: usize,
    contrast: *const *const f64,
    m: *const i32,
    sel: *const i32,
    node: *const *const i32,
    node_len: *const i32,
) -> TrendSpec<'a> {
    let m = std::slice::from_raw_parts(m, n_con);
    let cp = std::slice::from_raw_parts(contrast, n_con);
    let np = std::slice::from_raw_parts(node, n_con);
    let nl = std::slice::from_raw_parts(node_len, n_con);
    TrendSpec {
        k,
        contrast: (0..n_con)
            .map(|j| std::slice::from_raw_parts(cp[j], m[j] as usize * k))
            .collect(),
        m: m.iter().map(|&x| x as usize).collect(),
        sel: std::slice::from_raw_parts(sel, n_con * k),
        node: (0..n_con)
            .map(|j| std::slice::from_raw_parts(np[j], nl[j] as usize))
            .collect(),
    }
}

/// **Trend test, part 1** (no RNG): the constrained estimate of every taxon,
/// `W_trend`, and `beta_hat_trend` (`n x k` column-major). [`RB_DECLINE`] where the
/// reference errors (`.safe_inverse_spd` failing even with the ridge).
///
/// # Safety
///
/// Pointer sizes as stated; `vcov` points at `n` column-major `p x p` matrices.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_trend_fit(
    n: i64,
    p: i64,
    beta: *const f64,
    vcov: *const *const f64,
    k: i64,
    group: *const i32,
    n_con: i64,
    contrast: *const *const f64,
    m: *const i32,
    sel: *const i32,
    node: *const *const i32,
    node_len: *const i32,
    w_out: *mut f64,
    beta_out: *mut f64,
) -> i32 {
    let (n, p, k, n_con) = (n as usize, p as usize, k as usize, n_con as usize);
    guarded("trend fit", || {
        let spec = trend_spec(k, n_con, contrast, m, sel, node, node_len);
        let beta = std::slice::from_raw_parts(beta, n * p);
        let vcov = std::slice::from_raw_parts(vcov, n);
        let g = std::slice::from_raw_parts(group, k);
        let wo = std::slice::from_raw_parts_mut(w_out, n);
        let bo = std::slice::from_raw_parts_mut(beta_out, n * k);
        for i in 0..n {
            let (b, v) = group_slices(beta, n, p, vcov[i], i, g);
            let pinv = safe_inverse_spd(&v, k)?;
            let opt = spec.optimum(&b, &pinv);
            let l = spec.l_row(&opt);
            // max(l, na.rm = TRUE) and which.max(l) (first maximum).
            let mut w = f64::NEG_INFINITY;
            let mut best = usize::MAX;
            for (j, &v) in l.iter().enumerate() {
                if !v.is_nan() && (best == usize::MAX || v > l[best]) {
                    best = j;
                }
                if !v.is_nan() && v > w {
                    w = v;
                }
            }
            if best == usize::MAX {
                return Err(NativeError::NonFinite);
            }
            wo[i] = w;
            for c in 0..k {
                bo[i + c * n] = opt[spec.sel[best * k + c] as usize];
            }
        }
        Ok(())
    })
}

/// **Trend test, part 2**: the null distribution from the `B` doRNG streams
/// (`seeds`, `7 x B` L'Ecuyer-CMRG `.Random.seed`s), then `p`, `q` (`p.adjust`,
/// `NA -> 1`) and `diff`. `var` is `var_hat_sub` (`n x k`), `w_trend` part 1's `W`.
///
/// # Safety
///
/// Pointer sizes as stated.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_trend_null(
    n: i64,
    k: i64,
    var: *const f64,
    w_trend: *const f64,
    n_con: i64,
    contrast: *const *const f64,
    m: *const i32,
    sel: *const i32,
    node: *const *const i32,
    node_len: *const i32,
    b_iter: i64,
    seeds: *const i32,
    method: i32,
    alpha: f64,
    p_out: *mut f64,
    q_out: *mut f64,
    diff_out: *mut i32,
) -> i32 {
    use ancombc2_core::stats::rmath::rng::RngState;
    let Some(meth) = adjust_method(method) else {
        set_error("unknown p.adjust method");
        return RB_ERR_ARGS;
    };
    let (n, k, n_con, b_iter) = (n as usize, k as usize, n_con as usize, b_iter as usize);
    guarded("trend null", || {
        let spec = trend_spec(k, n_con, contrast, m, sel, node, node_len);
        let var = std::slice::from_raw_parts(var, n * k);
        let w_trend = std::slice::from_raw_parts(w_trend, n);
        let seeds = std::slice::from_raw_parts(seeds, 7 * b_iter);
        // sqrt(var_hat_sub_dup) with NA -> 1, per (row, c); the same for every trend.
        let sd: Vec<f64> = var
            .iter()
            .map(|&v| ancombc2_core::reduce::r_sqrt(if v.is_nan() { 1.0 } else { v }))
            .collect();
        let mut ident = vec![0.0; k * k];
        for i in 0..k {
            ident[i + i * k] = 1.0;
        }
        let pinv = safe_inverse_spd(&ident, k)?;
        let mut count = vec![0.0f64; n];
        let mut z = vec![0.0; n * k];
        let mut x = vec![0.0; k];
        for b in 0..b_iter {
            let Some((mut rng, _)) = RngState::from_seed(&seeds[7 * b..7 * b + 7]) else {
                return Err(NativeError::Lapack("doRNG stream", b as i32));
            };
            for v in z.iter_mut() {
                // rnorm(): mu + sigma * norm_rand()
                *v = 0.0 + 1.0 * rng.norm_rand();
            }
            for r in 0..n {
                for c in 0..k {
                    x[c] = z[r + c * n];
                }
                let mut opt = spec.optimum(&x, &pinv);
                for j in 0..n_con {
                    for c in 0..k {
                        opt[j * k + c] *= sd[r + c * n];
                    }
                }
                let mut w = f64::NEG_INFINITY;
                for v in spec.l_row(&opt) {
                    if !v.is_nan() && v > w {
                        w = v;
                    }
                }
                if w > w_trend[r] {
                    count[r] += 1.0;
                }
            }
        }
        let inv_b = 1.0 / b_iter as f64;
        let po = std::slice::from_raw_parts_mut(p_out, n);
        for r in 0..n {
            po[r] = inv_b * count[r];
        }
        let q = ancombc2_core::stats::p_adjust(po, meth, None);
        let qo = std::slice::from_raw_parts_mut(q_out, n);
        let dout = std::slice::from_raw_parts_mut(diff_out, n);
        for r in 0..n {
            qo[r] = if q[r].is_nan() { 1.0 } else { q[r] };
            dout[r] = i32::from(qo[r] <= alpha);
        }
        Ok(())
    })
}

/// R's `sum(x)` for doubles: `long double` accumulation in order.
fn ld_sum(x: &[f64]) -> f64 {
    ancombc2_core::reduce::long_double_reduce(x, None)
}

/// **Non-conservative sensitivity refit**, production (`.ancombc2_sens_fit` with
/// `.ancombc2_sens_p` for one pseudo-count): fill zeros, log, centre, subtract the
/// sampling fractions, then per taxon `lm`, `summary.lm` p-values, the pairwise
/// differences from `vcov.lm`, and the `anova.lm` F test of the group term.
///
/// `o` is `n_tax x n_samp`; `rows` (0-based) are the samples the model frame keeps and
/// `x` (`n_used x p`) its model matrix; `pairs` holds `(id1, id2)` 0-based coefficient
/// positions; `assign` is `attr(x, "assign")` and `group_term` the group's term index
/// (`-1`: no global column). Writes `p_hat` (`n_tax x (p + n_pairs + global)`, with
/// `NA -> 1`). [`RB_DECLINE`] wherever the reference warns or errors.
///
/// # Safety
///
/// Pointer sizes as stated.
#[no_mangle]
pub unsafe extern "C" fn ancombc2_rb_sens_p(
    n_tax: i64,
    n_samp: i64,
    o: *const f64,
    samp_frac: *const f64,
    pseudo: f64,
    n_used: i64,
    rows: *const i32,
    x: *const f64,
    p: i64,
    pairs: *const i32,
    n_pairs: i64,
    assign: *const i32,
    group_term: i32,
    out: *mut f64,
) -> i32 {
    use ancombc2_core::matrix::dqrls::dqrls;
    use ancombc2_core::matrix::native::{r_chol2inv, NativeBlas};
    use ancombc2_core::reduce::{long_double_reduce, r_sqrt};
    use ancombc2_core::stats::rmath::pf;
    let (nt, ns, nu, p, np) = (
        n_tax as usize,
        n_samp as usize,
        n_used as usize,
        p as usize,
        n_pairs as usize,
    );
    guarded("sensitivity refit", || {
        let decline = |why: &'static str| Err(NativeError::Lapack(why, 0));
        let o = std::slice::from_raw_parts(o, nt * ns);
        let sf = std::slice::from_raw_parts(samp_frac, ns);
        let rows = std::slice::from_raw_parts(rows, nu);
        let x = std::slice::from_raw_parts(x, nu * p);
        let pairs = std::slice::from_raw_parts(pairs, 2 * np);
        let assign = std::slice::from_raw_parts(assign, p);
        let global = group_term >= 0;
        let ncol = p + np + usize::from(global);
        let out = std::slice::from_raw_parts_mut(out, nt * ncol);
        if nu <= p {
            return decline("no residual degrees of freedom");
        }
        let rdf = (nu - p) as f64;
        // O[O == 0] = pseudo; o = log(O)
        let mut lo = vec![0.0; nt * ns];
        for (d, &v) in lo.iter_mut().zip(o) {
            if v < 0.0 {
                return decline("log of a negative count");
            }
            *d = if v == 0.0 { pseudo } else { v }.ln();
        }
        let mut row = vec![0.0; ns];
        let mut yv = vec![0.0; nu];
        for i in 0..nt {
            for j in 0..ns {
                row[j] = lo[i + j * nt];
            }
            // y = o - rowMeans(o); y_bias_crt = t(t(y) - samp_frac)
            let m = long_double_reduce(&row, Some(ns));
            for (u, &j) in rows.iter().enumerate() {
                let j = j as usize;
                yv[u] = (row[j] - m) - sf[j];
            }
            for j in 0..ns {
                if !((row[j] - m) - sf[j]).is_finite() {
                    return decline("non-finite response");
                }
            }
            let fit = dqrls::<NativeBlas>(x.to_vec(), nu, p, &yv, 1e-7);
            if fit.rank < p || fit.pivot.iter().enumerate().any(|(a, &b)| a != b) {
                return decline("rank-deficient fit");
            }
            let r = &fit.resid;
            let f: Vec<f64> = yv.iter().zip(r).map(|(y, r)| y - r).collect();
            let r2: Vec<f64> = r.iter().map(|v| v * v).collect();
            let rss = ld_sum(&r2);
            let resvar = rss / rdf;
            // summary.lm's "essentially perfect fit" warning (with a wide margin).
            let mf = f.iter().sum::<f64>() / nu as f64;
            let vf = f.iter().map(|v| (v - mf) * (v - mf)).sum::<f64>() / (nu as f64 - 1.0);
            if resvar.is_finite() && resvar < (mf * mf + vf) * 1e-27 {
                return decline("near-perfect fit");
            }
            // qr[1:p, 1:p] -> chol2inv
            let mut qtop = vec![0.0; p * p];
            for c in 0..p {
                for a in 0..p {
                    qtop[a + c * p] = fit.qr[a + c * nu];
                }
            }
            let rinv = r_chol2inv(&qtop, p)?;
            for c in 0..p {
                let se = r_sqrt(rinv[c + c * p] * resvar);
                let t = fit.coef[c] / se;
                out[i + c * nt] = two_sided_t(t, rdf);
            }
            if np > 0 {
                let sigma = r_sqrt(resvar);
                let s2 = sigma * sigma;
                let v = |a: usize, b: usize| s2 * rinv[a + b * p];
                for q in 0..np {
                    let (id1, id2) = (pairs[2 * q] as usize, pairs[2 * q + 1] as usize);
                    let vd = v(id1, id1) + v(id2, id2) - 2.0 * v(id1, id2);
                    if vd < 0.0 {
                        return decline("negative variance of a difference");
                    }
                    let bd = fit.coef[id1] - fit.coef[id2];
                    out[i + (p + q) * nt] = two_sided_t(bd / r_sqrt(vd), rdf);
                }
            }
            if global {
                let f2: Vec<f64> = f.iter().map(|v| v * v).collect();
                if rss < 1e-10 * ld_sum(&f2) {
                    return decline("ANOVA on a near-perfect fit");
                }
                let comp2: Vec<f64> = (0..p)
                    .filter(|&c| assign[c] == group_term)
                    .map(|c| fit.qty[c] * fit.qty[c])
                    .collect();
                if comp2.is_empty() {
                    return decline("group term has no columns");
                }
                let df = comp2.len() as f64;
                let ms = ld_sum(&comp2) / df;
                let fstat = ms / (rss / rdf);
                out[i + (p + np) * nt] = pf(fstat, df, rdf, false, false);
            }
        }
        for v in out.iter_mut() {
            if v.is_nan() {
                *v = 1.0;
            }
        }
        Ok(())
    })
}
