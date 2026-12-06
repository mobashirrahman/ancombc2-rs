//! R's own BLAS/LAPACK, called through function pointers the host installs.
//!
//! Matching R bit for bit on a product or a decomposition means doing what R does
//! with the *same* library R is linked to. Emulating a vendor kernel's accumulation
//! order works only as far as the emulation reaches (OpenBLAS's leftover odd column
//! is where it stopped), so inside an R session the R bridge installs the BLAS and
//! LAPACK entry points R itself uses, and the routines below reproduce R's
//! *dispatch* around them exactly:
//!
//! * [`r_matprod`] is `matprod()` from R 4.5.3 `src/main/array.c` (the default
//!   `R_Matprod`): zero-extent -> zeros; R's imprecise `mayHaveNaNOrInf` test ->
//!   `simple_matprod` (a plain `double` sum); otherwise `dgemv` for a matrix-vector or
//!   vector-matrix product and `dgemm` for the rest.
//! * [`r_svd`] is `La_svd` (`src/modules/lapack/Lapack.c`) with `jobu = "S"`: a
//!   workspace query, then `dgesdd` with exactly the queried `lwork`.
//! * [`mass_ginv`] is `MASS::ginv` (MASS 7.3) on top of those two.
//! * [`r_chol`] / [`r_chol2inv`] are `La_chol` (no pivoting) and `La_chol2inv`.
//!
//! Outside R (the CLI, the unit tests) nothing is installed, [`native`] is `None`,
//! and callers keep their own emulation. The core never links a BLAS itself.

use std::sync::OnceLock;

/// `dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)`.
pub type DgemmFn = unsafe extern "C" fn(
    u8,
    u8,
    i32,
    i32,
    i32,
    f64,
    *const f64,
    i32,
    *const f64,
    i32,
    f64,
    *mut f64,
    i32,
);
/// `dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)`.
pub type DgemvFn =
    unsafe extern "C" fn(u8, i32, i32, f64, *const f64, i32, *const f64, i32, f64, *mut f64, i32);
/// `dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork) -> info`.
pub type DgesddFn = unsafe extern "C" fn(
    u8,
    i32,
    i32,
    *mut f64,
    i32,
    *mut f64,
    *mut f64,
    i32,
    *mut f64,
    i32,
    *mut f64,
    i32,
    *mut i32,
) -> i32;
/// `dpotrf("U", n, a, lda) -> info` / `dpotri("U", n, a, lda) -> info`.
pub type DpotFn = unsafe extern "C" fn(u8, i32, *mut f64, i32) -> i32;

/// BLAS `ddot(n, x, incx, y, incy)`.
pub type DdotFn = unsafe extern "C" fn(i32, *const f64, i32, *const f64, i32) -> f64;
/// BLAS `daxpy(n, alpha, x, incx, y, incy)`.
pub type DaxpyFn = unsafe extern "C" fn(i32, f64, *const f64, i32, *mut f64, i32);
/// BLAS `dscal(n, alpha, x, incx)`.
pub type DscalFn = unsafe extern "C" fn(i32, f64, *mut f64, i32);
/// BLAS `dnrm2(n, x, incx)`.
pub type Dnrm2Fn = unsafe extern "C" fn(i32, *const f64, i32) -> f64;

/// The entry points of the BLAS/LAPACK the host process (R) is linked to.
#[derive(Clone, Copy)]
pub struct NativeLinalg {
    pub dgemm: DgemmFn,
    pub dgemv: DgemvFn,
    pub dgesdd: DgesddFn,
    pub dpotrf: DpotFn,
    pub dpotri: DpotFn,
    pub ddot: DdotFn,
    pub daxpy: DaxpyFn,
    pub dscal: DscalFn,
    pub dnrm2: Dnrm2Fn,
}

static NATIVE: OnceLock<NativeLinalg> = OnceLock::new();

/// Install the host's BLAS/LAPACK. The first installation wins; later calls are
/// ignored (a process has one R and one BLAS).
pub fn set_native(n: NativeLinalg) {
    let _ = NATIVE.set(n);
}

/// The host's BLAS/LAPACK, if one was installed.
pub fn native() -> Option<&'static NativeLinalg> {
    NATIVE.get()
}

/// R's `mayHaveNaNOrInf`: imprecise on purpose (a pair of huge finite values whose
/// sum overflows also counts), and R's dispatch depends on that imprecision.
pub fn may_have_nan_or_inf(x: &[f64]) -> bool {
    let n = x.len();
    if n & 1 != 0 && !x[0].is_finite() {
        return true;
    }
    let mut i = n & 1;
    while i < n {
        if !(x[i] + x[i + 1]).is_finite() {
            return true;
        }
        i += 2;
    }
    false
}

/// `simple_matprod`: `double` accumulation in ascending inner index.
fn simple_matprod(
    x: &[f64],
    nrx: usize,
    ncx: usize,
    y: &[f64],
    nry: usize,
    ncy: usize,
) -> Vec<f64> {
    let mut z = vec![0.0; nrx * ncy];
    for i in 0..nrx {
        for k in 0..ncy {
            let mut sum = 0.0f64;
            for j in 0..ncx {
                sum += x[i + j * nrx] * y[j + k * nry];
            }
            z[i + k * nrx] = sum;
        }
    }
    z
}

/// `x %*% y` for column-major `x` (`nrx x ncx`) and `y` (`nry x ncy`, `nry == ncx`),
/// exactly as R computes it with the installed BLAS.
///
/// # Panics
///
/// If no BLAS is installed or the operands are non-conformable.
pub fn r_matprod(x: &[f64], nrx: usize, ncx: usize, y: &[f64], nry: usize, ncy: usize) -> Vec<f64> {
    assert_eq!(ncx, nry, "non-conformable arguments");
    assert_eq!(x.len(), nrx * ncx);
    assert_eq!(y.len(), nry * ncy);
    if nrx == 0 || ncx == 0 || nry == 0 || ncy == 0 {
        return vec![0.0; nrx * ncy];
    }
    if may_have_nan_or_inf(x) || may_have_nan_or_inf(y) {
        return simple_matprod(x, nrx, ncx, y, nry, ncy);
    }
    let lib = native().expect("r_matprod needs the host BLAS");
    let mut z = vec![0.0; nrx * ncy];
    let (nrx_i, ncx_i, nry_i, ncy_i) = (nrx as i32, ncx as i32, nry as i32, ncy as i32);
    unsafe {
        if ncy == 1 {
            (lib.dgemv)(
                b'N',
                nrx_i,
                ncx_i,
                1.0,
                x.as_ptr(),
                nrx_i,
                y.as_ptr(),
                1,
                0.0,
                z.as_mut_ptr(),
                1,
            );
        } else if nrx == 1 {
            (lib.dgemv)(
                b'T',
                nry_i,
                ncy_i,
                1.0,
                y.as_ptr(),
                nry_i,
                x.as_ptr(),
                1,
                0.0,
                z.as_mut_ptr(),
                1,
            );
        } else {
            (lib.dgemm)(
                b'N',
                b'N',
                nrx_i,
                ncy_i,
                ncx_i,
                1.0,
                x.as_ptr(),
                nrx_i,
                y.as_ptr(),
                nry_i,
                0.0,
                z.as_mut_ptr(),
                nrx_i,
            );
        }
    }
    z
}

/// `t(x)` for a column-major `rows x cols` matrix.
pub fn transpose(x: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    let mut t = vec![0.0; x.len()];
    for j in 0..cols {
        for i in 0..rows {
            t[j + i * cols] = x[i + j * rows];
        }
    }
    t
}

/// What `svd(x)` returns for a real `n x p` matrix: `d`, `u` (`n x k`) and `vt`
/// (`k x p`), `k = min(n, p)`, all column-major.
#[derive(Debug, Clone)]
pub struct Svd {
    pub d: Vec<f64>,
    pub u: Vec<f64>,
    pub vt: Vec<f64>,
    pub k: usize,
}

/// Why an R-faithful routine stopped where R raises an error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NativeError {
    /// `svd`: "infinite or missing values in 'x'".
    NonFinite,
    /// A LAPACK `info != 0`, which R turns into an error.
    Lapack(&'static str, i32),
    /// A zero extent, which `svd` refuses.
    Empty,
}

/// `svd(x)` / `La.svd(x)` with `nu = nv = min(n, p)`.
pub fn r_svd(x: &[f64], n: usize, p: usize) -> Result<Svd, NativeError> {
    if x.iter().any(|v| !v.is_finite()) {
        return Err(NativeError::NonFinite);
    }
    if n == 0 || p == 0 {
        return Err(NativeError::Empty);
    }
    let lib = native().expect("r_svd needs the host LAPACK");
    let k = n.min(p);
    let mut a = x.to_vec();
    let mut s = vec![0.0; k];
    let mut u = vec![0.0; n * k];
    let mut vt = vec![0.0; k * p];
    let mut iwork = vec![0i32; 8 * k];
    let (ni, pi, ki) = (n as i32, p as i32, k as i32);
    let mut tmp = 0.0f64;
    let info = unsafe {
        (lib.dgesdd)(
            b'S',
            ni,
            pi,
            a.as_mut_ptr(),
            ni,
            s.as_mut_ptr(),
            u.as_mut_ptr(),
            ni,
            vt.as_mut_ptr(),
            ki,
            &mut tmp,
            -1,
            iwork.as_mut_ptr(),
        )
    };
    if info != 0 {
        return Err(NativeError::Lapack("dgesdd", info));
    }
    let lwork = tmp as i32;
    let mut work = vec![0.0f64; lwork.max(1) as usize];
    let info = unsafe {
        (lib.dgesdd)(
            b'S',
            ni,
            pi,
            a.as_mut_ptr(),
            ni,
            s.as_mut_ptr(),
            u.as_mut_ptr(),
            ni,
            vt.as_mut_ptr(),
            ki,
            work.as_mut_ptr(),
            lwork,
            iwork.as_mut_ptr(),
        )
    };
    if info != 0 {
        return Err(NativeError::Lapack("dgesdd", info));
    }
    Ok(Svd { d: s, u, vt, k })
}

/// `MASS::ginv(X)` (default `tol = sqrt(.Machine$double.eps)`) for a real `n x p`
/// matrix: the `p x n` Moore-Penrose inverse, column-major, computed as MASS does.
pub fn mass_ginv(x: &[f64], n: usize, p: usize) -> Result<Vec<f64>, NativeError> {
    let svd = r_svd(x, n, p)?;
    let tol = f64::EPSILON.sqrt();
    let k = svd.k;
    let thr = {
        let t = tol * svd.d[0];
        // max(tol * d[1], 0): R's max propagates NaN, but d is finite here.
        if t > 0.0 {
            t
        } else {
            0.0
        }
    };
    let positive: Vec<bool> = svd.d.iter().map(|&d| d > thr).collect();
    let n_pos = positive.iter().filter(|&&b| b).count();
    if n_pos == 0 {
        return Ok(vec![0.0; p * n]);
    }
    // v = t(vt), p x k; u is n x k.
    let v = transpose(&svd.vt, k, p);
    let keep: Vec<usize> = (0..k).filter(|&i| positive[i]).collect();
    let r = keep.len();
    // v[, Positive] (p x r) and u[, Positive] (n x r).
    let mut vs = Vec::with_capacity(p * r);
    let mut us = Vec::with_capacity(n * r);
    for &c in &keep {
        vs.extend_from_slice(&v[c * p..(c + 1) * p]);
        us.extend_from_slice(&svd.u[c * n..(c + 1) * n]);
    }
    // (1/d[Positive]) * t(u[, Positive]): t(u) is r x n, and the length-r vector
    // recycles down each column, so row i is scaled by 1/d_i.
    let inv_d: Vec<f64> = keep.iter().map(|&c| 1.0 / svd.d[c]).collect();
    let mut tu = transpose(&us, n, r);
    for j in 0..n {
        for i in 0..r {
            tu[i + j * r] *= inv_d[i];
        }
    }
    Ok(r_matprod(&vs, p, r, &tu, r, n))
}

/// `chol(A)` (no pivoting): the upper-triangular factor, lower triangle zeroed,
/// column-major `n x n`. `Err` where R raises "the leading minor ... is not positive".
pub fn r_chol(a: &[f64], n: usize) -> Result<Vec<f64>, NativeError> {
    let lib = native().expect("r_chol needs the host LAPACK");
    let mut r = a.to_vec();
    for j in 0..n {
        for i in j + 1..n {
            r[i + n * j] = 0.0;
        }
    }
    let info = unsafe { (lib.dpotrf)(b'U', n as i32, r.as_mut_ptr(), n as i32) };
    if info != 0 {
        return Err(NativeError::Lapack("dpotrf", info));
    }
    Ok(r)
}

/// `chol2inv(R)` with `size = ncol(R)`: copies the upper triangle, `dpotri`, then
/// mirrors the upper triangle into the lower.
pub fn r_chol2inv(r: &[f64], n: usize) -> Result<Vec<f64>, NativeError> {
    let lib = native().expect("r_chol2inv needs the host LAPACK");
    let mut ans = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..=j {
            ans[i + j * n] = r[i + j * n];
        }
    }
    let info = unsafe { (lib.dpotri)(b'U', n as i32, ans.as_mut_ptr(), n as i32) };
    if info != 0 {
        return Err(NativeError::Lapack("dpotri", info));
    }
    for j in 0..n {
        for i in j + 1..n {
            ans[i + j * n] = ans[j + i * n];
        }
    }
    Ok(ans)
}

/// The host BLAS as the level-1 kernels of the LINPACK transcriptions
/// ([`crate::matrix::dqrls`]): R's `dqrdc2`/`dqrsl` call exactly these.
pub struct NativeBlas;

impl crate::matrix::dqrls::Blas for NativeBlas {
    fn nrm2(x: &[f64]) -> f64 {
        let lib = native().expect("NativeBlas needs the host BLAS");
        unsafe { (lib.dnrm2)(x.len() as i32, x.as_ptr(), 1) }
    }
    fn dot(x: &[f64], y: &[f64]) -> f64 {
        let lib = native().expect("NativeBlas needs the host BLAS");
        unsafe { (lib.ddot)(x.len() as i32, x.as_ptr(), 1, y.as_ptr(), 1) }
    }
    fn axpy(a: f64, x: &[f64], y: &mut [f64]) {
        let lib = native().expect("NativeBlas needs the host BLAS");
        unsafe { (lib.daxpy)(x.len() as i32, a, x.as_ptr(), 1, y.as_mut_ptr(), 1) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nan_test_is_rs_imprecise_one() {
        assert!(!may_have_nan_or_inf(&[1.0, 2.0, 3.0]));
        assert!(may_have_nan_or_inf(&[f64::NAN, 2.0, 3.0]));
        assert!(may_have_nan_or_inf(&[1.0, f64::INFINITY]));
        // Two finite values whose sum overflows: R's test says "maybe".
        assert!(may_have_nan_or_inf(&[1e308, 1e308]));
        assert!(!may_have_nan_or_inf(&[]));
    }

    #[test]
    fn simple_matprod_is_plain_double() {
        let x = [1.0, 2.0, 3.0, 4.0]; // 2 x 2
        let y = [5.0, f64::NAN]; // 2 x 1
        let z = simple_matprod(&x, 2, 2, &y, 2, 1);
        assert!(z[0].is_nan() && z[1].is_nan());
    }
}
