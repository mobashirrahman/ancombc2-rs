//! R's `%*%` for double matrices, as the BLAS R is linked to computes it.
//!
//! `matprod` in R's `array.c` has three arithmetic regimes, and which one runs is
//! decided by the operands:
//!
//! * **any `NaN`/`Inf` in either operand** -> `simple_matprod`: each output is a sum
//!   of double products accumulated in `long double`, in ascending inner index;
//! * **otherwise** -> the BLAS (`dgemm`, or `dgemv` when one operand is a vector);
//!   its rounding is the BLAS's: netlib accumulates `c = c + a*b` sequentially and
//!   *unfused*; OpenBLAS's Haswell/Zen microkernel keeps one accumulator per output
//!   and does one *fused* multiply-add per inner index, in order.
//!
//! The OpenBLAS statement holds while the inner dimension fits one cache block (the
//! kernel then makes a single pass), **and only for the columns the main kernel
//! computes**: a leftover odd final column goes through a different kernel with a
//! different accumulation order, which this does not reproduce. Measured against R,
//! square products of every even order and of order 3 are bit-identical and every odd
//! order from 5 up differs in that last column, so callers must not rely on this for
//! odd widths above 3 (the R wrapper declines those). A long inner dimension is blocked by the BLAS and is not claimed here
//! -- the one such product, `t(x) %*% x`, is asked of R instead.

use super::{blas_kind, BlasKind, Matrix};

/// `a %*% b` with R's arithmetic for the process's selected BLAS.
pub fn matprod_selected(a: &Matrix, b: &Matrix) -> Matrix {
    assert_eq!(a.cols, b.rows, "non-conformable arguments");
    let (m, k, n) = (a.rows, a.cols, b.cols);
    let mut out = Matrix::zeros(m, n);
    let finite = a.data.iter().chain(b.data.iter()).all(|v| v.is_finite());
    let mut prods = Vec::with_capacity(k);
    for j in 0..n {
        for i in 0..m {
            let v = if !finite {
                prods.clear();
                prods.extend((0..k).map(|l| a.data[i + l * m] * b.data[l + j * k]));
                crate::reduce::long_double_reduce(&prods, None)
            } else {
                match blas_kind() {
                    BlasKind::OpenBlasHaswell => {
                        let mut acc = 0.0f64;
                        for l in 0..k {
                            acc = a.data[i + l * m].mul_add(b.data[l + j * k], acc);
                        }
                        acc
                    }
                    BlasKind::Reference => {
                        let mut acc = 0.0f64;
                        for l in 0..k {
                            acc += a.data[i + l * m] * b.data[l + j * k];
                        }
                        acc
                    }
                }
            };
            out.data[i + j * m] = v;
        }
    }
    out
}

/// `a %*% b` exactly as R computes it: on R's own BLAS when the host installed it
/// ([`super::native`]), otherwise with the calibrated emulation above.
pub fn matprod_r(a: &Matrix, b: &Matrix) -> Matrix {
    if super::native::native().is_some() {
        let z = super::native::r_matprod(&a.data, a.rows, a.cols, &b.data, b.rows, b.cols);
        Matrix::from_vec(a.rows, b.cols, z).expect("conformable product")
    } else {
        matprod_selected(a, b)
    }
}
