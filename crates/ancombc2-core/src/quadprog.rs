//! `quadprog::solve.QP` (quadprog 1.5-8, GPL (>= 2), (C) S original by Berwin A.
//! Turlach, R port by Andreas Weingessel; see NOTICE.md), transcribed from
//! `src/solve.QP.f` (`qpgen2`) and `src/util.f` (`dposl`, `dpori`).
//!
//! The Fortran calls BLAS `ddot`/`daxpy`/`dscal`, which here are the very routines R's
//! process is linked to (through [`crate::matrix::native`]), and R's LINPACK `dpofa`
//! (`src/appl/dpofa.f`, R 4.5.3, GPL-2.0-or-later), transcribed below on the same
//! `ddot`; so the arithmetic is the reference's operation for operation. Everything else is plain loops, which gfortran compiles without FMA or
//! reassociation, kept in the Fortran's order.
//!
//! Only `factorized = FALSE` is implemented (the only form ANCOM-BC2 uses).
#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::manual_memcpy,
    clippy::explicit_counter_loop
)]

use crate::matrix::native::{native, NativeLinalg};

/// Why `solve.QP` failed (R raises an error; ANCOM-BC2's `try` turns it into zeros).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QpError {
    /// `ierr = 1`: "constraints are inconsistent, no solution!"
    Inconsistent,
    /// `ierr = 2`: "matrix D in quadratic function is not positive definite!"
    NotPd,
}

/// R's `dpofa` (R's copy of LINPACK, with its `eps = 1e-14` rank test): Cholesky
/// factor in the upper triangle; returns `info` (0 on success).
unsafe fn dpofa(lib: &NativeLinalg, a: &mut [f64], lda: usize, n: usize) -> usize {
    const EPS: f64 = 1.0e-14;
    for j in 1..=n {
        let mut s = 0.0f64;
        for k in 1..j {
            let t0 = (lib.ddot)(
                (k - 1) as i32,
                a.as_ptr().add((k - 1) * lda),
                1,
                a.as_ptr().add((j - 1) * lda),
                1,
            );
            let mut t = a[(k - 1) + (j - 1) * lda] - t0;
            t /= a[(k - 1) + (k - 1) * lda];
            a[(k - 1) + (j - 1) * lda] = t;
            s += t * t;
        }
        let jj = (j - 1) + (j - 1) * lda;
        s = a[jj] - s;
        if s <= EPS * a[jj].abs() {
            return j;
        }
        a[jj] = s.sqrt();
    }
    0
}

/// quadprog's `dposl`: solve `R'R x = b` given the `dpofa` factor (upper triangle).
unsafe fn dposl(lib: &NativeLinalg, a: &mut [f64], lda: usize, n: usize, b: &mut [f64]) {
    for k in 1..=n {
        let t = (lib.ddot)(
            (k - 1) as i32,
            a.as_ptr().add((k - 1) * lda),
            1,
            b.as_ptr(),
            1,
        );
        b[k - 1] = (b[k - 1] - t) / a[(k - 1) + (k - 1) * lda];
    }
    for kb in 1..=n {
        let k = n + 1 - kb;
        b[k - 1] /= a[(k - 1) + (k - 1) * lda];
        let t = -b[k - 1];
        (lib.daxpy)(
            (k - 1) as i32,
            t,
            a.as_ptr().add((k - 1) * lda),
            1,
            b.as_mut_ptr(),
            1,
        );
    }
}

/// quadprog's `dpori`: the inverse of the `dpofa` factor, in place.
unsafe fn dpori(lib: &NativeLinalg, a: &mut [f64], lda: usize, n: usize) {
    for k in 1..=n {
        let kk = (k - 1) + (k - 1) * lda;
        a[kk] = 1.0 / a[kk];
        let t = -a[kk];
        (lib.dscal)((k - 1) as i32, t, a.as_mut_ptr().add((k - 1) * lda), 1);
        for j in k + 1..=n {
            let kj = (k - 1) + (j - 1) * lda;
            let t = a[kj];
            a[kj] = 0.0;
            let p = a.as_mut_ptr();
            (lib.daxpy)(
                k as i32,
                t,
                p.add((k - 1) * lda),
                1,
                p.add((j - 1) * lda),
                1,
            );
        }
    }
}

/// Fortran `SIGN(a, b)`: `|a|` with the sign bit of `b`.
#[inline]
fn fsign(a: f64, b: f64) -> f64 {
    a.abs().copysign(b)
}

/// `solve.QP(Dmat, dvec, Amat, bvec, meq)$solution`.
///
/// `dmat` is `n x n`, `amat` `n x q`, both column-major. Requires the host BLAS
/// ([`native`]). Like the Fortran it may not terminate on pathological input; neither
/// does the reference.
pub fn solve_qp(
    dmat: &[f64],
    dvec: &[f64],
    n: usize,
    amat: &[f64],
    bvec: &[f64],
    q: usize,
    meq: usize,
) -> Result<Vec<f64>, QpError> {
    let lib = native().expect("solve_qp needs the host BLAS");
    solve_qp_with(lib, dmat, dvec, n, amat, bvec, q, meq)
}

/// [`solve_qp`] on an explicit set of BLAS kernels.
pub fn solve_qp_with(
    lib: &NativeLinalg,
    dmat: &[f64],
    dvec: &[f64],
    n: usize,
    amat: &[f64],
    bvec: &[f64],
    q: usize,
    meq: usize,
) -> Result<Vec<f64>, QpError> {
    let mut dmat = dmat.to_vec();
    let mut dvec = dvec.to_vec();
    let mut amat = amat.to_vec();
    let mut bvec = bvec.to_vec();
    let r = n.min(q);
    let lw = 2 * n + (r * (r + 5)) / 2 + 2 * q + 1;
    // 1-based views: index 0 unused.
    let mut work = vec![0.0f64; lw + 1];
    let mut sol = vec![0.0f64; n + 1];
    let mut iact = vec![0usize; q + 1];
    let d = |i: usize, j: usize| (i - 1) + (j - 1) * n; // dmat(i, j)
    let a = |j: usize, i: usize| (j - 1) + (i - 1) * n; // amat(j, i)

    let mut vsmall = 1.0e-60f64;
    loop {
        vsmall += vsmall;
        let tmpa = 1.0 + 0.1 * vsmall;
        let tmpb = 1.0 + 0.2 * vsmall;
        if !(tmpa <= 1.0) && !(tmpb <= 1.0) {
            break;
        }
    }
    for i in 1..=n {
        work[i] = dvec[i - 1];
    }
    // work(n+1..l) = 0 and iact = 0 already.

    // ierr = 0 (not factorized)
    let info = unsafe { dpofa(lib, &mut dmat, n, n) };
    if info != 0 {
        return Err(QpError::NotPd);
    }
    unsafe {
        dposl(lib, &mut dmat, n, n, &mut dvec);
        dpori(lib, &mut dmat, n, n);
    }

    for j in 1..=n {
        sol[j] = dvec[j - 1];
        work[j] = 0.0;
        for i in j + 1..=n {
            dmat[d(i, j)] = 0.0;
        }
    }

    let iwzv = n;
    let iwrv = iwzv + n;
    let iwuv = iwrv + r;
    let iwrm = iwuv + r + 1;
    let iwsv = iwrm + (r * (r + 1)) / 2;
    let iwnbv = iwsv + q;

    for i in 1..=q {
        let mut sum = 0.0;
        for j in 1..=n {
            sum += amat[a(j, i)] * amat[a(j, i)];
        }
        work[iwnbv + i] = sum.sqrt();
    }
    let mut nact = 0usize;
    let mut it1 = 0usize;
    let mut t1 = 0.0f64;

    'l50: loop {
        let mut l = iwsv;
        for i in 1..=q {
            l += 1;
            let mut sum = -bvec[i - 1];
            for j in 1..=n {
                sum += amat[a(j, i)] * sol[j];
            }
            if sum.abs() < vsmall {
                sum = 0.0;
            }
            if i > meq {
                work[l] = sum;
            } else {
                work[l] = -sum.abs();
                if sum > 0.0 {
                    for j in 1..=n {
                        amat[a(j, i)] = -amat[a(j, i)];
                    }
                    bvec[i - 1] = -bvec[i - 1];
                }
            }
        }
        for i in 1..=nact {
            work[iwsv + iact[i]] = 0.0;
        }
        let mut nvl = 0usize;
        let mut temp = 0.0f64;
        for i in 1..=q {
            if work[iwsv + i] < temp * work[iwnbv + i] {
                nvl = i;
                temp = work[iwsv + i] / work[iwnbv + i];
            }
        }
        if nvl == 0 {
            break 'l50;
        }

        'l55: loop {
            for i in 1..=n {
                let mut sum = 0.0;
                for j in 1..=n {
                    sum += dmat[d(j, i)] * amat[a(j, nvl)];
                }
                work[i] = sum;
            }
            let l1 = iwzv;
            for i in 1..=n {
                work[l1 + i] = 0.0;
            }
            for j in nact + 1..=n {
                for i in 1..=n {
                    work[l1 + i] += dmat[d(i, j)] * work[j];
                }
            }
            let mut t1inf = true;
            for i in (1..=nact).rev() {
                let mut sum = work[i];
                let mut l = iwrm + (i * (i + 3)) / 2;
                let l1 = l - i;
                for j in i + 1..=nact {
                    sum -= work[l] * work[iwrv + j];
                    l += j;
                }
                sum /= work[l1];
                work[iwrv + i] = sum;
                if iact[i] <= meq {
                    continue;
                }
                if sum <= 0.0 {
                    continue;
                }
                t1inf = false;
                it1 = i;
            }
            if !t1inf {
                t1 = work[iwuv + it1] / work[iwrv + it1];
                for i in 1..=nact {
                    if iact[i] <= meq {
                        continue;
                    }
                    if work[iwrv + i] <= 0.0 {
                        continue;
                    }
                    let temp = work[iwuv + i] / work[iwrv + i];
                    if temp < t1 {
                        t1 = temp;
                        it1 = i;
                    }
                }
            }
            let mut sum = 0.0;
            for i in iwzv + 1..=iwzv + n {
                sum += work[i] * work[i];
            }
            if sum.abs() <= vsmall {
                if t1inf {
                    return Err(QpError::Inconsistent);
                }
                for i in 1..=nact {
                    work[iwuv + i] -= t1 * work[iwrv + i];
                }
                work[iwuv + nact + 1] += t1;
                // goto 700
            } else {
                let mut sum = 0.0;
                for i in 1..=n {
                    sum += work[iwzv + i] * amat[a(i, nvl)];
                }
                let mut tt = -work[iwsv + nvl] / sum;
                let mut t2min = true;
                if !t1inf && t1 < tt {
                    tt = t1;
                    t2min = false;
                }
                for i in 1..=n {
                    sol[i] += tt * work[iwzv + i];
                }
                for i in 1..=nact {
                    work[iwuv + i] -= tt * work[iwrv + i];
                }
                work[iwuv + nact + 1] += tt;
                if t2min {
                    nact += 1;
                    iact[nact] = nvl;
                    let mut l = iwrm + ((nact - 1) * nact) / 2 + 1;
                    for i in 1..nact {
                        work[l] = work[i];
                        l += 1;
                    }
                    if nact == n {
                        work[l] = work[n];
                    } else {
                        let mut i = n;
                        while i > nact {
                            // do 160 i = n, nact+1, -1
                            if work[i] != 0.0 {
                                let mut gc = work[i - 1].abs().max(work[i].abs());
                                let mut gs = work[i - 1].abs().min(work[i].abs());
                                let temp =
                                    fsign(gc * (1.0 + (gs / gc) * (gs / gc)).sqrt(), work[i - 1]);
                                gc = work[i - 1] / temp;
                                gs = work[i] / temp;
                                if gc != 1.0 {
                                    if gc == 0.0 {
                                        work[i - 1] = gs * temp;
                                        for j in 1..=n {
                                            dmat.swap(d(j, i - 1), d(j, i));
                                        }
                                    } else {
                                        work[i - 1] = temp;
                                        let nu = gs / (1.0 + gc);
                                        for j in 1..=n {
                                            let temp = gc * dmat[d(j, i - 1)] + gs * dmat[d(j, i)];
                                            dmat[d(j, i)] =
                                                nu * (dmat[d(j, i - 1)] + temp) - dmat[d(j, i)];
                                            dmat[d(j, i - 1)] = temp;
                                        }
                                    }
                                }
                            }
                            i -= 1;
                        }
                        work[l] = work[nact];
                    }
                    continue 'l50;
                } else {
                    let mut sum = -bvec[nvl - 1];
                    for j in 1..=n {
                        sum += sol[j] * amat[a(j, nvl)];
                    }
                    if nvl > meq {
                        work[iwsv + nvl] = sum;
                    } else {
                        work[iwsv + nvl] = -sum.abs();
                        if sum > 0.0 {
                            for j in 1..=n {
                                amat[a(j, nvl)] = -amat[a(j, nvl)];
                            }
                            bvec[nvl - 1] = -bvec[nvl - 1];
                        }
                    }
                    // goto 700
                }
            }

            // 700: drop constraint it1
            if it1 != nact {
                loop {
                    // 797
                    let mut l = iwrm + (it1 * (it1 + 1)) / 2 + 1;
                    let mut l1 = l + it1;
                    if work[l1] != 0.0 {
                        let mut gc = work[l1 - 1].abs().max(work[l1].abs());
                        let mut gs = work[l1 - 1].abs().min(work[l1].abs());
                        let temp = fsign(gc * (1.0 + (gs / gc) * (gs / gc)).sqrt(), work[l1 - 1]);
                        gc = work[l1 - 1] / temp;
                        gs = work[l1] / temp;
                        if gc != 1.0 {
                            if gc == 0.0 {
                                for i in it1 + 1..=nact {
                                    work.swap(l1 - 1, l1);
                                    l1 += i;
                                }
                                for i in 1..=n {
                                    dmat.swap(d(i, it1), d(i, it1 + 1));
                                }
                            } else {
                                let nu = gs / (1.0 + gc);
                                for i in it1 + 1..=nact {
                                    let temp = gc * work[l1 - 1] + gs * work[l1];
                                    work[l1] = nu * (work[l1 - 1] + temp) - work[l1];
                                    work[l1 - 1] = temp;
                                    l1 += i;
                                }
                                for i in 1..=n {
                                    let temp = gc * dmat[d(i, it1)] + gs * dmat[d(i, it1 + 1)];
                                    dmat[d(i, it1 + 1)] =
                                        nu * (dmat[d(i, it1)] + temp) - dmat[d(i, it1 + 1)];
                                    dmat[d(i, it1)] = temp;
                                }
                            }
                        }
                    }
                    // 798
                    let mut l1 = l - it1;
                    for _ in 1..=it1 {
                        work[l1] = work[l];
                        l += 1;
                        l1 += 1;
                    }
                    work[iwuv + it1] = work[iwuv + it1 + 1];
                    iact[it1] = iact[it1 + 1];
                    it1 += 1;
                    if it1 >= nact {
                        break;
                    }
                }
            }
            // 799
            work[iwuv + nact] = work[iwuv + nact + 1];
            work[iwuv + nact + 1] = 0.0;
            iact[nact] = 0;
            nact -= 1;
            continue 'l55;
        }
    }
    Ok(sol[1..].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    unsafe extern "C" fn ddot(n: i32, x: *const f64, _: i32, y: *const f64, _: i32) -> f64 {
        let mut s = 0.0;
        for i in 0..n as usize {
            s += *x.add(i) * *y.add(i);
        }
        s
    }
    unsafe extern "C" fn daxpy(n: i32, a: f64, x: *const f64, _: i32, y: *mut f64, _: i32) {
        for i in 0..n as usize {
            *y.add(i) += a * *x.add(i);
        }
    }
    unsafe extern "C" fn dscal(n: i32, a: f64, x: *mut f64, _: i32) {
        for i in 0..n as usize {
            *x.add(i) *= a;
        }
    }
    unsafe extern "C" fn dnrm2(n: i32, x: *const f64, _: i32) -> f64 {
        ddot(n, x, 1, x, 1).sqrt()
    }
    unsafe extern "C" fn no_gemm(
        _: u8,
        _: u8,
        _: i32,
        _: i32,
        _: i32,
        _: f64,
        _: *const f64,
        _: i32,
        _: *const f64,
        _: i32,
        _: f64,
        _: *mut f64,
        _: i32,
    ) {
        unreachable!()
    }
    unsafe extern "C" fn no_gemv(
        _: u8,
        _: i32,
        _: i32,
        _: f64,
        _: *const f64,
        _: i32,
        _: *const f64,
        _: i32,
        _: f64,
        _: *mut f64,
        _: i32,
    ) {
        unreachable!()
    }
    unsafe extern "C" fn no_gesdd(
        _: u8,
        _: i32,
        _: i32,
        _: *mut f64,
        _: i32,
        _: *mut f64,
        _: *mut f64,
        _: i32,
        _: *mut f64,
        _: i32,
        _: *mut f64,
        _: i32,
        _: *mut i32,
    ) -> i32 {
        unreachable!()
    }
    unsafe extern "C" fn no_pot(_: u8, _: i32, _: *mut f64, _: i32) -> i32 {
        unreachable!()
    }

    /// quadprog's own `?solve.QP` example.
    #[test]
    fn solve_qp_documented_example() {
        let lib = NativeLinalg {
            dgemm: no_gemm,
            dgemv: no_gemv,
            dgesdd: no_gesdd,
            dpotrf: no_pot,
            dpotri: no_pot,
            ddot,
            daxpy,
            dscal,
            dnrm2,
        };
        let dmat = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        let dvec = [0.0, 5.0, 0.0];
        let amat = [-4.0, -3.0, 0.0, 2.0, 1.0, 0.0, 0.0, -2.0, 1.0];
        let bvec = [-8.0, 2.0, 0.0];
        let sol = solve_qp_with(&lib, &dmat, &dvec, 3, &amat, &bvec, 3, 0).unwrap();
        let want = [
            0.476_190_476_190_476_2,
            1.047_619_047_619_047_7,
            2.095_238_095_238_095_4,
        ];
        for (s, w) in sol.iter().zip(want) {
            assert!((s - w).abs() < 1e-12, "{sol:?}");
        }
        // Inconsistent constraints: x1 >= 1 and -x1 >= 0.
        let amat2 = [1.0, 0.0, 0.0, -1.0, 0.0, 0.0];
        let r = solve_qp_with(&lib, &dmat, &dvec, 3, &amat2, &[1.0, 0.0], 2, 0);
        assert_eq!(r, Err(QpError::Inconsistent));
    }
}
