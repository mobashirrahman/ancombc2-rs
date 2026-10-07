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
//! kernel then makes a single pass); the sandwich's `p x p` products have `p` far
//! below that. A long inner dimension is blocked by the BLAS and is not claimed here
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
