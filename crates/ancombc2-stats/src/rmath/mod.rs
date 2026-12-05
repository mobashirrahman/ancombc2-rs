//! Exact transcriptions of R 4.5.3's `nmath` distribution functions.
//!
//! GPL-2.0-or-later, copyright the R Core Team (see NOTICE.md). Each function
//! here is a statement-for-statement port of the named C file, so that on the
//! same platform `libm` it returns the *same bits* as R. They replace the
//! accurate-but-not-identical routines in [`crate::dist`] wherever a result is
//! compared byte for byte with R.
//!
//! | Rust | R 4.5.3 source |
//! | --- | --- |
//! | [`pt`] | `src/nmath/pt.c` |
//! | [`pbeta`], [`pbeta_raw`] | `src/nmath/pbeta.c` |
//! | [`pf`] | `src/nmath/pf.c` (finite `df1`, `df2`) |
//! | [`toms708::bratio`] | `src/nmath/toms708.c` |
//! | [`lbeta`] | `src/nmath/lbeta.c` |
//! | [`gammafn`] | `src/nmath/gamma.c` |
//! | [`lgammafn`] | `src/nmath/lgamma.c` |
//! | `lgammacor`, `chebyshev_eval`, `stirlerr`, `sinpi` | `lgammacor.c`, `chebyshev.c`, `stirlerr.c`, `cospi.c` |
//! | [`logspace_add`] | `src/nmath/pgamma.c` |
//!
//! Not ported, because ANCOM-BC2 never reaches them: `pnorm` (only `pt(df = Inf)`
//! and `pf` with an infinite degree of freedom call it; `dof` is an integer), and
//! `pgamma`/`pchisq` (only the global test with `dof = NULL`). Those inputs
//! return `NaN` here rather than an approximation, so a caller cannot mistake
//! them for exact values.
#![allow(clippy::excessive_precision, clippy::approx_constant)]

pub mod rng;
pub mod toms708;

pub(crate) const D1MACH3: f64 = 0.5 * f64::EPSILON;
pub(crate) const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
pub(crate) const M_LN_SQRT_PID2: f64 = 0.225791352644727432363097614947;
pub(crate) const M_SQRT_PI: f64 = 1.772453850905516027298167483341;
const M_LN_2PI: f64 = 1.837877066409345483560659472811;
const M_LN2: f64 = std::f64::consts::LN_2;

/// `logspace_add(logx, logy) = log(exp(logx) + exp(logy))`, `pgamma.c`.
pub fn logspace_add(logx: f64, logy: f64) -> f64 {
    fmax2(logx, logy) + (-(logx - logy).abs()).exp().ln_1p()
}

/// R's `fmax2`: NaN-propagating maximum.
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y {
        y
    } else {
        x
    }
}

fn chebyshev_eval(x: f64, a: &[f64], n: usize) -> f64 {
    if !(1..=1000).contains(&n) {
        return f64::NAN;
    }
    if !(-1.1..=1.1).contains(&x) {
        return f64::NAN;
    }
    let twox = x * 2.0;
    let mut b2 = 0.0;
    let mut b1 = 0.0;
    let mut b0 = 0.0;
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + a[n - i];
    }
    (b0 - b2) * 0.5
}

fn lgammacor(x: f64) -> f64 {
    const ALGMCS: [f64; 15] = [
        0.1666389480451863247205729650822e+0,
        -0.1384948176067563840732986059135e-4,
        0.9810825646924729426157171547487e-8,
        -0.1809129475572494194263306266719e-10,
        0.6221098041892605227126015543416e-13,
        -0.3399615005417721944303330599666e-15,
        0.2683181998482698748957538846666e-17,
        -0.2868042435334643284144622399999e-19,
        0.3962837061046434803679306666666e-21,
        -0.6831888753985766870111999999999e-23,
        0.1429227355942498147573333333333e-24,
        -0.3547598158101070547199999999999e-26,
        0.1025680058010470912000000000000e-27,
        -0.3401102254316748799999999999999e-29,
        0.1276642195630062933333333333333e-30,
    ];
    const NALGM: usize = 5;
    const XBIG: f64 = 94906265.62425156;
    if x < 10.0 {
        return f64::NAN;
    } else if x < XBIG {
        let tmp = 10.0 / x;
        return chebyshev_eval(tmp * tmp * 2.0 - 1.0, &ALGMCS, NALGM) / x;
    }
    1.0 / (x * 12.0)
}

fn stirlerr(n: f64) -> f64 {
    const S0: f64 = 0.083333333333333333333;
    const S1: f64 = 0.00277777777777777777778;
    const S2: f64 = 0.00079365079365079365079365;
    const S3: f64 = 0.000595238095238095238095238;
    const S4: f64 = 0.0008417508417508417508417508;
    const S5: f64 = 0.0019175269175269175269175262;
    const S6: f64 = 0.0064102564102564102564102561;
    const S7: f64 = 0.029550653594771241830065352;
    const S8: f64 = 0.17964437236883057316493850;
    const S9: f64 = 1.3924322169059011164274315;
    const S10: f64 = 13.402864044168391994478957;
    const S11: f64 = 156.84828462600201730636509;
    const S12: f64 = 2193.1033333333333333333333;
    const S13: f64 = 36108.771253724989357173269;
    const S14: f64 = 691472.26885131306710839498;
    const S15: f64 = 15238221.539407416192283370;
    const S16: f64 = 382900751.39141414141414141;
    const SFERR_HALVES: [f64; 31] = [
        0.0,
        0.1534264097200273452913848,
        0.0810614667953272582196702,
        0.0548141210519176538961390,
        0.0413406959554092940938221,
        0.03316287351993628748511048,
        0.02767792568499833914878929,
        0.02374616365629749597132920,
        0.02079067210376509311152277,
        0.01848845053267318523077934,
        0.01664469118982119216319487,
        0.01513497322191737887351255,
        0.01387612882307074799874573,
        0.01281046524292022692424986,
        0.01189670994589177009505572,
        0.01110455975820691732662991,
        0.010411265261972096497478567,
        0.009799416126158803298389475,
        0.009255462182712732917728637,
        0.008768700134139385462952823,
        0.008330563433362871256469318,
        0.007934114564314020547248100,
        0.007573675487951840794972024,
        0.007244554301320383179543912,
        0.006942840107209529865664152,
        0.006665247032707682442354394,
        0.006408994188004207068439631,
        0.006171712263039457647532867,
        0.005951370112758847735624416,
        0.005746216513010115682023589,
        0.005554733551962801371038690,
    ];
    let mut nn;
    if n <= 23.5 {
        nn = n + n;
        if n <= 15.0 && nn == (nn as i32) as f64 {
            return SFERR_HALVES[nn as i32 as usize];
        }
        if n <= 5.25 {
            // Reached only for n <= 5.25, which `gammafn` (y > 10) never asks for.
            // R uses the C library's `lgamma` / its own `lgamma1p` here; neither is
            // ported, so this is NaN rather than a different number.
            let _ = M_LN_2PI;
            return f64::NAN;
        }
        nn = n * n;
        if n > 12.8 {
            return (S0 - (S1 - (S2 - (S3 - (S4 - (S5 - S6 / nn) / nn) / nn) / nn) / nn) / nn) / n;
        }
        if n > 12.3 {
            return (S0
                - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - S7 / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                / n;
        }
        if n > 8.9 {
            return (S0
                - (S1
                    - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - S8 / nn) / nn) / nn) / nn) / nn) / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 7.3 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6 - (S7 - (S8 - (S9 - S10 / nn) / nn) / nn) / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.6 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10 - (S11 - S12 / nn) / nn) / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.1 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10
                                                        - (S11
                                                            - (S12
                                                                - (S13 - S14 / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        (S0 - (S1
            - (S2
                - (S3
                    - (S4
                        - (S5
                            - (S6
                                - (S7
                                    - (S8
                                        - (S9
                                            - (S10
                                                - (S11
                                                    - (S12
                                                        - (S13
                                                            - (S14
                                                                - (S15 - S16 / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / nn)
            / nn)
            / n
    } else {
        nn = n * n;
        if n > 15.7e6 {
            return S0 / n;
        }
        if n > 6180.0 {
            return (S0 - S1 / nn) / n;
        }
        if n > 205.0 {
            return (S0 - (S1 - S2 / nn) / nn) / n;
        }
        if n > 86.0 {
            return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
        }
        if n > 27.0 {
            return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
        }
        (S0 - (S1 - (S2 - (S3 - (S4 - S5 / nn) / nn) / nn) / nn) / nn) / n
    }
}

/// R's portable `sinpi` (`cospi.c`, the branch used when the C library has none).
fn sinpi(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if !x.is_finite() {
        return f64::NAN;
    }
    let mut x = x % 2.0;
    if x <= -1.0 {
        x += 2.0;
    } else if x > 1.0 {
        x -= 2.0;
    }
    if x == 0.0 || x == 1.0 {
        return 0.0;
    }
    if x == 0.5 {
        return 1.0;
    }
    if x == -0.5 {
        return -1.0;
    }
    (std::f64::consts::PI * x).sin()
}

/// `gammafn(x)`, `gamma.c`.
pub fn gammafn(x: f64) -> f64 {
    const GAMCS: [f64; 42] = [
        0.8571195590989331421920062399942e-2,
        0.4415381324841006757191315771652e-2,
        0.5685043681599363378632664588789e-1,
        -0.4219835396418560501012500186624e-2,
        0.1326808181212460220584006796352e-2,
        -0.1893024529798880432523947023886e-3,
        0.3606925327441245256578082217225e-4,
        -0.6056761904460864218485548290365e-5,
        0.1055829546302283344731823509093e-5,
        -0.1811967365542384048291855891166e-6,
        0.3117724964715322277790254593169e-7,
        -0.5354219639019687140874081024347e-8,
        0.9193275519859588946887786825940e-9,
        -0.1577941280288339761767423273953e-9,
        0.2707980622934954543266540433089e-10,
        -0.4646818653825730144081661058933e-11,
        0.7973350192007419656460767175359e-12,
        -0.1368078209830916025799499172309e-12,
        0.2347319486563800657233471771688e-13,
        -0.4027432614949066932766570534699e-14,
        0.6910051747372100912138336975257e-15,
        -0.1185584500221992907052387126192e-15,
        0.2034148542496373955201026051932e-16,
        -0.3490054341717405849274012949108e-17,
        0.5987993856485305567135051066026e-18,
        -0.1027378057872228074490069778431e-18,
        0.1762702816060529824942759660748e-19,
        -0.3024320653735306260958772112042e-20,
        0.5188914660218397839717833550506e-21,
        -0.8902770842456576692449251601066e-22,
        0.1527474068493342602274596891306e-22,
        -0.2620731256187362900257328332799e-23,
        0.4496464047830538670331046570666e-24,
        -0.7714712731336877911703901525333e-25,
        0.1323635453126044036486572714666e-25,
        -0.2270999412942928816702313813333e-26,
        0.3896418998003991449320816639999e-27,
        -0.6685198115125953327792127999999e-28,
        0.1146998663140024384347613866666e-28,
        -0.1967938586345134677295103999999e-29,
        0.3376448816585338090334890666666e-30,
        -0.5793070335782135784625493333333e-31,
    ];
    const NGAM: usize = 22;
    const XMIN: f64 = -170.5674972726612;
    const XMAX: f64 = 171.61447887182298;
    const XSML: f64 = 2.2474362225598545e-308;
    if x.is_nan() {
        return x;
    }
    if x == 0.0 || (x < 0.0 && x == x.round()) {
        return f64::NAN;
    }
    let mut y = x.abs();
    let mut value;
    if y <= 10.0 {
        let mut n = x as i32;
        if x < 0.0 {
            n -= 1;
        }
        y = x - n as f64;
        n -= 1;
        value = chebyshev_eval(y * 2.0 - 1.0, &GAMCS, NGAM) + 0.9375;
        if n == 0 {
            return value;
        }
        if n < 0 {
            if y < XSML {
                return if x > 0.0 {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                };
            }
            let n = -n;
            for i in 0..n {
                value /= x + i as f64;
            }
            value
        } else {
            for i in 1..=n {
                value *= y + i as f64;
            }
            value
        }
    } else {
        if x > XMAX {
            return f64::INFINITY;
        }
        if x < XMIN {
            return 0.0;
        }
        if y <= 50.0 && y == (y as i32) as f64 {
            value = 1.0;
            let mut i = 2;
            while (i as f64) < y {
                value *= i as f64;
                i += 1;
            }
        } else {
            // C: `(2*y == (int)2*y) ? stirlerr(y) : lgammacor(y)`. `(int)2*y` is
            // `2*y`, so the test is always true and R always takes `stirlerr`.
            value = ((y - 0.5) * y.ln() - y + M_LN_SQRT_2PI + stirlerr(y)).exp();
        }
        if x > 0.0 {
            return value;
        }
        let sinpiy = sinpi(y);
        if sinpiy == 0.0 {
            return f64::INFINITY;
        }
        -std::f64::consts::PI / (y * sinpiy * value)
    }
}

/// `lgammafn(x)`, `lgamma.c`.
pub fn lgammafn(x: f64) -> f64 {
    const XMAX: f64 = 2.5327372760800758e+305;
    if x.is_nan() {
        return x;
    }
    if x <= 0.0 && x == x.trunc() {
        return f64::INFINITY;
    }
    let y = x.abs();
    if y < 1e-306 {
        return -y.ln();
    }
    if y <= 10.0 {
        return gammafn(x).abs().ln();
    }
    if y > XMAX {
        return f64::INFINITY;
    }
    if x > 0.0 {
        if x > 1e17 {
            return x * (x.ln() - 1.0);
        } else if x > 4934720.0 {
            return M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x;
        } else {
            return M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgammacor(x);
        }
    }
    let sinpiy = sinpi(y).abs();
    if sinpiy == 0.0 {
        return f64::NAN;
    }
    M_LN_SQRT_PID2 + (x - 0.5) * y.ln() - x - sinpiy.ln() - lgammacor(y)
}

/// `lbeta(a, b)`, `lbeta.c`.
pub fn lbeta(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return a + b;
    }
    let mut p = a;
    let mut q = a;
    if b < p {
        p = b;
    }
    if b > q {
        q = b;
    }
    if p < 0.0 {
        return f64::NAN;
    } else if p == 0.0 {
        return f64::INFINITY;
    } else if !q.is_finite() {
        return f64::NEG_INFINITY;
    }
    if p >= 10.0 {
        let corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
        q.ln() * -0.5
            + M_LN_SQRT_2PI
            + corr
            + (p - 0.5) * (p / (p + q)).ln()
            + q * (-p / (p + q)).ln_1p()
    } else if q >= 10.0 {
        let corr = lgammacor(q) - lgammacor(p + q);
        lgammafn(p) + corr + p - p * (p + q).ln() + (q - 0.5) * (-p / (p + q)).ln_1p()
    } else if p < 1e-306 {
        lgammafn(p) + (lgammafn(q) - lgammafn(p + q))
    } else {
        (gammafn(p) * (gammafn(q) / gammafn(p + q))).ln()
    }
}

/// `pbeta_raw(x, a, b, lower_tail, log_p)`, `pbeta.c`.
pub fn pbeta_raw(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    let d0 = if log_p { f64::NEG_INFINITY } else { 0.0 };
    let d1 = if log_p { 0.0 } else { 1.0 };
    let dt0 = if lower_tail { d0 } else { d1 };
    let dt1 = if lower_tail { d1 } else { d0 };
    if x >= 1.0 {
        return dt1;
    }
    if a == 0.0 || b == 0.0 || !a.is_finite() || !b.is_finite() {
        if a == 0.0 && b == 0.0 {
            return if log_p { -M_LN2 } else { 0.5 };
        }
        if a == 0.0 || a / b == 0.0 {
            return dt1;
        }
        if b == 0.0 || b / a == 0.0 {
            return dt0;
        }
        return if x < 0.5 { dt0 } else { dt1 };
    }
    if x <= 0.0 {
        return dt0;
    }
    let x1 = 0.5 - x + 0.5;
    let r = toms708::bratio(a, b, x, x1, log_p);
    if lower_tail {
        r.w
    } else {
        r.w1
    }
}

/// `pbeta(x, a, b, lower_tail, log_p)`, `pbeta.c`.
pub fn pbeta(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() {
        return x + a + b;
    }
    if a < 0.0 || b < 0.0 {
        return f64::NAN;
    }
    pbeta_raw(x, a, b, lower_tail, log_p)
}

/// `pt(x, n, lower_tail, log_p)`, `pt.c`.
pub fn pt(x: f64, n: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 {
        return f64::NAN;
    }
    let d0 = if log_p { f64::NEG_INFINITY } else { 0.0 };
    let d1 = if log_p { 0.0 } else { 1.0 };
    if !x.is_finite() {
        let (dt0, dt1) = if lower_tail { (d0, d1) } else { (d1, d0) };
        return if x < 0.0 { dt0 } else { dt1 };
    }
    if !n.is_finite() {
        // pnorm(x, 0, 1, ...): not ported (unreachable for an integer dof).
        return f64::NAN;
    }
    let nx = 1.0 + (x / n) * x;
    let mut val;
    if nx > 1e100 {
        let lval = -0.5 * n * (2.0 * x.abs().ln() - n.ln()) - lbeta(0.5 * n, 0.5) - (0.5 * n).ln();
        val = if log_p { lval } else { lval.exp() };
    } else {
        val = if n > x * x {
            pbeta(x * x / (n + x * x), 0.5, n / 2.0, false, log_p)
        } else {
            pbeta(1.0 / nx, n / 2.0, 0.5, true, log_p)
        };
    }
    let mut lower_tail = lower_tail;
    if x <= 0.0 {
        lower_tail = !lower_tail;
    }
    if log_p {
        if lower_tail {
            (-0.5 * val.exp()).ln_1p()
        } else {
            val - M_LN2
        }
    } else {
        val /= 2.0;
        if lower_tail {
            0.5 - val + 0.5
        } else {
            val
        }
    }
}

/// `pf(x, df1, df2, lower_tail, log_p)`, `pf.c`, for finite `df1` and `df2`.
pub fn pf(x: f64, df1: f64, df2: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || df1.is_nan() || df2.is_nan() {
        return x + df2 + df1;
    }
    if df1 <= 0.0 || df2 <= 0.0 {
        return f64::NAN;
    }
    let d0 = if log_p { f64::NEG_INFINITY } else { 0.0 };
    let d1 = if log_p { 0.0 } else { 1.0 };
    let (dt0, dt1) = if lower_tail { (d0, d1) } else { (d1, d0) };
    // R_P_bounds_01(x, 0, Inf)
    if x <= 0.0 {
        return dt0;
    }
    if x >= f64::INFINITY {
        return dt1;
    }
    if !df1.is_finite() || !df2.is_finite() {
        // pchisq paths: not ported (unreachable for integer degrees of freedom).
        return f64::NAN;
    }
    let r = if df1 * x > df2 {
        pbeta(
            df2 / (df2 + df1 * x),
            df2 / 2.0,
            df1 / 2.0,
            !lower_tail,
            log_p,
        )
    } else {
        pbeta(
            df1 * x / (df2 + df1 * x),
            df1 / 2.0,
            df2 / 2.0,
            lower_tail,
            log_p,
        )
    };
    if r.is_nan() {
        f64::NAN
    } else {
        r
    }
}
