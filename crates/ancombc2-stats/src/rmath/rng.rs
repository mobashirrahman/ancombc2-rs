//! R's random number generation, transcribed from R 4.5.3 (GPL-2.0-or-later, the
//! R Core Team; see NOTICE.md):
//!
//! | Rust | R source |
//! | --- | --- |
//! | [`RngState`] (`.Random.seed` layout), [`RngState::unif_rand`] | `src/main/RNG.c` (`MT_genrand`, `fixup`, L'Ecuyer-CMRG) |
//! | [`RngState::norm_rand`] (`INVERSION`) | `src/nmath/snorm.c` |
//! | [`RngState::exp_rand`] | `src/nmath/sexp.c` |
//! | [`RngState::rgamma`], [`RngState::rchisq`], [`RngState::rt`] | `rgamma.c`, `rchisq.c`, `rt.c` |
//! | [`qnorm5`] | `src/nmath/qnorm.c` |
//!
//! The state is read from and written back to R's `.Random.seed` integer vector, so a
//! sequence of draws here leaves R exactly where R's own draws would.
#![allow(
    clippy::excessive_precision,
    clippy::approx_constant,
    clippy::neg_cmp_op_on_partial_ord
)]

const I2_32M1: f64 = 2.328306437080797e-10;

/// R's RNG kinds this module reproduces, with `INVERSION` normals.
#[derive(Clone, Debug)]
pub enum RngState {
    /// `Mersenne-Twister`: `dummy[0] = mti` then `mt[0..624]`.
    MersenneTwister { mti: i32, mt: Box<[u32; 624]> },
    /// `L'Ecuyer-CMRG`: six 32-bit seeds (stored by R as signed `int`).
    Lecuyer { s: [u32; 6] },
}

/// `.Random.seed[1]` for each supported kind (`kind + 100 * N01 + 10000 * sample`),
/// with `N01 = INVERSION (4)`; the sample kind is carried through unchanged.
const MT_CODE: i32 = 3;
const LECUYER_CODE: i32 = 7;
const INVERSION_CODE: i32 = 4;

impl RngState {
    /// Read R's `.Random.seed`. `None` for a kind or normal generator not ported.
    pub fn from_seed(seed: &[i32]) -> Option<(RngState, i32)> {
        let code = *seed.first()?;
        if code < 0 {
            return None;
        }
        let kind = code % 100;
        let n01 = (code % 10000) / 100;
        if n01 != INVERSION_CODE {
            return None;
        }
        match kind {
            MT_CODE if seed.len() == 626 => {
                let mut mt = Box::new([0u32; 624]);
                for (d, &v) in mt.iter_mut().zip(&seed[2..]) {
                    *d = v as u32;
                }
                // FixupSeeds: `if (I624 <= 0) I624 = 624`; an all-zero state is
                // re-seeded by R from the clock, which is not reproducible: refuse it.
                let mut mti = seed[1];
                if mti <= 0 {
                    mti = 624;
                }
                // mti == 625 makes R re-seed from 4357 (MT_sgenrand); not ported.
                if mti > 624 {
                    return None;
                }
                if mt.iter().all(|&v| v == 0) {
                    return None;
                }
                Some((RngState::MersenneTwister { mti, mt }, code))
            }
            LECUYER_CODE if seed.len() == 7 => {
                let mut s = [0u32; 6];
                for (d, &v) in s.iter_mut().zip(&seed[1..]) {
                    *d = v as u32;
                }
                // R's FixupSeeds rejects (errors on, or re-randomises) out-of-range or
                // all-zero component seeds; those states are left to R.
                let ok1 = s[..3].iter().all(|&v| (v as i64) < 4294967087)
                    && s[..3].iter().any(|&v| v != 0);
                let ok2 = s[3..].iter().all(|&v| (v as i64) < 4294944443)
                    && s[3..].iter().any(|&v| v != 0);
                if !(ok1 && ok2) {
                    return None;
                }
                Some((RngState::Lecuyer { s }, code))
            }
            _ => None,
        }
    }

    /// Write the state back in `.Random.seed` layout, with `code` as element 1.
    pub fn to_seed(&self, code: i32) -> Vec<i32> {
        match self {
            RngState::MersenneTwister { mti, mt } => {
                let mut v = Vec::with_capacity(626);
                v.push(code);
                v.push(*mti);
                v.extend(mt.iter().map(|&x| x as i32));
                v
            }
            RngState::Lecuyer { s } => {
                let mut v = vec![code];
                v.extend(s.iter().map(|&x| x as i32));
                v
            }
        }
    }

    fn mt_genrand(mti: &mut i32, mt: &mut [u32; 624]) -> f64 {
        const N: usize = 624;
        const M: usize = 397;
        const MATRIX_A: u32 = 0x9908b0df;
        const UPPER: u32 = 0x8000_0000;
        const LOWER: u32 = 0x7fff_ffff;
        let mag01 = [0u32, MATRIX_A];
        let mut y: u32;
        if *mti >= N as i32 {
            // mti == N + 1 (never seeded) cannot occur: from_seed requires a state.
            let mut kk = 0;
            while kk < N - M {
                y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                y = (mt[kk] & UPPER) | (mt[kk + 1] & LOWER);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            y = (mt[N - 1] & UPPER) | (mt[0] & LOWER);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ mag01[(y & 1) as usize];
            *mti = 0;
        }
        y = mt[*mti as usize];
        *mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >> 18;
        y as f64 * 2.3283064365386963e-10
    }

    /// `unif_rand()`.
    pub fn unif_rand(&mut self) -> f64 {
        match self {
            RngState::MersenneTwister { mti, mt } => {
                let x = Self::mt_genrand(mti, mt);
                // fixup
                if x <= 0.0 {
                    return 0.5 * I2_32M1;
                }
                if (1.0 - x) <= 0.0 {
                    return 1.0 - 0.5 * I2_32M1;
                }
                x
            }
            RngState::Lecuyer { s } => {
                const M1: i64 = 4294967087;
                const M2: i64 = 4294944443;
                const NORMC: f64 = 2.328306549295727688e-10;
                const A12: i64 = 1403580;
                const A13N: i64 = 810728;
                const A21: i64 = 527612;
                const A23N: i64 = 1370589;
                let mut p1: i64 = A12 * s[1] as i64 - A13N * s[0] as i64;
                let mut k = (p1 / M1) as i32;
                p1 -= k as i64 * M1;
                if (p1 as f64) < 0.0 {
                    p1 += M1;
                }
                s[0] = s[1];
                s[1] = s[2];
                s[2] = p1 as i32 as u32;
                let mut p2: i64 = A21 * s[5] as i64 - A23N * s[3] as i64;
                k = (p2 / M2) as i32;
                p2 -= k as i64 * M2;
                if (p2 as f64) < 0.0 {
                    p2 += M2;
                }
                s[3] = s[4];
                s[4] = s[5];
                s[5] = p2 as i32 as u32;
                (if p1 > p2 { p1 - p2 } else { p1 - p2 + M1 }) as f64 * NORMC
            }
        }
    }

    /// `norm_rand()` with `N01_kind = INVERSION`.
    pub fn norm_rand(&mut self) -> f64 {
        const BIG: f64 = 134217728.0;
        let mut u1 = self.unif_rand();
        u1 = (BIG * u1) as i32 as f64 + self.unif_rand();
        qnorm5(u1 / BIG, 0.0, 1.0, true, false)
    }

    /// `exp_rand()`.
    pub fn exp_rand(&mut self) -> f64 {
        const Q: [f64; 16] = [
            0.6931471805599453,
            0.9333736875190459,
            0.9888777961838675,
            0.9984959252914960,
            0.9998292811061389,
            0.9999833164100727,
            0.9999985691438767,
            0.9999998906925558,
            0.9999999924734159,
            0.9999999995283275,
            0.9999999999728814,
            0.9999999999985598,
            0.9999999999999289,
            0.9999999999999968,
            0.9999999999999999,
            1.0000000000000000,
        ];
        let mut a = 0.0;
        let mut u = self.unif_rand();
        while u <= 0.0 || u >= 1.0 {
            u = self.unif_rand();
        }
        loop {
            u += u;
            if u > 1.0 {
                break;
            }
            a += Q[0];
        }
        u -= 1.0;
        if u <= Q[0] {
            return a + u;
        }
        let mut i = 0;
        let mut ustar = self.unif_rand();
        let mut umin = ustar;
        loop {
            ustar = self.unif_rand();
            if umin > ustar {
                umin = ustar;
            }
            i += 1;
            if !(u > Q[i]) {
                break;
            }
        }
        a + umin * Q[0]
    }

    /// `rgamma(a, scale)` (Ahrens & Dieter GD for `a >= 1`, GS for `a < 1`).
    pub fn rgamma(&mut self, a: f64, scale: f64) -> f64 {
        const SQRT32: f64 = 5.656854;
        const EXP_M1: f64 = 0.36787944117144232159;
        const Q1: f64 = 0.04166669;
        const Q2: f64 = 0.02083148;
        const Q3: f64 = 0.00801191;
        const Q4: f64 = 0.00144121;
        const Q5: f64 = -7.388e-5;
        const Q6: f64 = 2.4511e-4;
        const Q7: f64 = 2.424e-4;
        const A1: f64 = 0.3333333;
        const A2: f64 = -0.250003;
        const A3: f64 = 0.2000062;
        const A4: f64 = -0.1662921;
        const A5: f64 = 0.1423657;
        const A6: f64 = -0.1367177;
        const A7: f64 = 0.1233795;
        if a.is_nan() || scale.is_nan() {
            return f64::NAN;
        }
        if a <= 0.0 || scale <= 0.0 {
            if scale == 0.0 || a == 0.0 {
                return 0.0;
            }
            return f64::NAN;
        }
        if !a.is_finite() || !scale.is_finite() {
            return f64::INFINITY;
        }
        let (mut e, mut p, mut q, mut t, mut u, mut v, mut w, mut x);
        if a < 1.0 {
            e = 1.0 + EXP_M1 * a;
            loop {
                p = e * self.unif_rand();
                if p >= 1.0 {
                    x = -((e - p) / a).ln();
                    if self.exp_rand() >= (1.0 - a) * x.ln() {
                        break;
                    }
                } else {
                    x = (p.ln() / a).exp();
                    if self.exp_rand() >= x {
                        break;
                    }
                }
            }
            return scale * x;
        }
        // The `aa`/`aaa` caches in R only avoid recomputing these from `a`.
        let s2 = a - 0.5;
        let s = s2.sqrt();
        let d = SQRT32 - s * 12.0;
        t = self.norm_rand();
        x = s + 0.5 * t;
        let ret_val = x * x;
        if t >= 0.0 {
            return scale * ret_val;
        }
        u = self.unif_rand();
        if d * u <= t * t * t {
            return scale * ret_val;
        }
        let r = 1.0 / a;
        let q0 = ((((((Q7 * r + Q6) * r + Q5) * r + Q4) * r + Q3) * r + Q2) * r + Q1) * r;
        let (b, si, c);
        if a <= 3.686 {
            b = 0.463 + s + 0.178 * s2;
            si = 1.235;
            c = 0.195 / s - 0.079 + 0.16 * s;
        } else if a <= 13.022 {
            b = 1.654 + 0.0076 * s2;
            si = 1.68 / s + 0.275;
            c = 0.062 / s + 0.024;
        } else {
            b = 1.77;
            si = 0.75;
            c = 0.1515 / s;
        }
        if x > 0.0 {
            v = t / (s + s);
            if v.abs() <= 0.25 {
                q = q0
                    + 0.5
                        * t
                        * t
                        * ((((((A7 * v + A6) * v + A5) * v + A4) * v + A3) * v + A2) * v + A1)
                        * v;
            } else {
                q = q0 - s * t + 0.25 * t * t + (s2 + s2) * (1.0 + v).ln();
            }
            if (1.0 - u).ln() <= q {
                return scale * ret_val;
            }
        }
        loop {
            e = self.exp_rand();
            u = self.unif_rand();
            u = u + u - 1.0;
            if u < 0.0 {
                t = b - si * e;
            } else {
                t = b + si * e;
            }
            if t >= -0.71874483771719 {
                v = t / (s + s);
                if v.abs() <= 0.25 {
                    q = q0
                        + 0.5
                            * t
                            * t
                            * ((((((A7 * v + A6) * v + A5) * v + A4) * v + A3) * v + A2) * v + A1)
                            * v;
                } else {
                    q = q0 - s * t + 0.25 * t * t + (s2 + s2) * (1.0 + v).ln();
                }
                if q > 0.0 {
                    w = q.exp_m1();
                    if c * u.abs() <= w * (e - 0.5 * t * t).exp() {
                        break;
                    }
                }
            }
        }
        x = s + 0.5 * t;
        scale * x * x
    }

    /// `rchisq(df)`.
    pub fn rchisq(&mut self, df: f64) -> f64 {
        if !df.is_finite() || df < 0.0 {
            return f64::NAN;
        }
        self.rgamma(df / 2.0, 2.0)
    }

    /// `rt(df)`.
    pub fn rt(&mut self, df: f64) -> f64 {
        if df.is_nan() || df <= 0.0 {
            return f64::NAN;
        }
        if !df.is_finite() {
            return self.norm_rand();
        }
        let num = self.norm_rand();
        num / (self.rchisq(df) / df).sqrt()
    }
}

/// `qnorm5(p, mu, sigma, lower_tail, log_p)`, R 4.5.3 `qnorm.c`.
pub fn qnorm5(p: f64, mu: f64, sigma: f64, lower_tail: bool, log_p: bool) -> f64 {
    if p.is_nan() || mu.is_nan() || sigma.is_nan() {
        return p + mu + sigma;
    }
    let (left, right) = (f64::NEG_INFINITY, f64::INFINITY);
    if log_p {
        if p > 0.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lower_tail { right } else { left };
        }
        if p == f64::NEG_INFINITY {
            return if lower_tail { left } else { right };
        }
    } else {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lower_tail { left } else { right };
        }
        if p == 1.0 {
            return if lower_tail { right } else { left };
        }
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return mu;
    }
    // R_DT_qIv(p)
    let p_ = if log_p {
        if lower_tail {
            p.exp()
        } else {
            -p.exp_m1()
        }
    } else if lower_tail {
        p
    } else {
        0.5 - p + 0.5
    };
    let q = p_ - 0.5;
    let mut r;
    let mut val;
    if q.abs() <= 0.425 {
        r = 0.180625 - q * q;
        val = q
            * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
                + 67265.770927008700853)
                * r
                + 45921.953931549871457)
                * r
                + 13731.693765509461125)
                * r
                + 1971.5909503065514427)
                * r
                + 133.14166789178437745)
                * r
                + 3.387132872796366608)
            / (((((((r * 5226.495278852854561 + 28729.085735721942674) * r
                + 39307.89580009271061)
                * r
                + 21213.794301586595867)
                * r
                + 5394.1960214247511077)
                * r
                + 687.1870074920579083)
                * r
                + 42.313330701600911252)
                * r
                + 1.);
    } else {
        let lp = if log_p && ((lower_tail && q <= 0.0) || (!lower_tail && q > 0.0)) {
            p
        } else {
            // R_DT_CIv(p) when q > 0, else p_
            let v = if q > 0.0 {
                if log_p {
                    if lower_tail {
                        -p.exp_m1()
                    } else {
                        p.exp()
                    }
                } else if lower_tail {
                    0.5 - p + 0.5
                } else {
                    p
                }
            } else {
                p_
            };
            v.ln()
        };
        r = (-lp).sqrt();
        if r <= 5.0 {
            r += -1.6;
            val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                + 0.24178072517745061177)
                * r
                + 1.27045825245236838258)
                * r
                + 3.64784832476320460504)
                * r
                + 5.7694972214606914055)
                * r
                + 4.6303378461565452959)
                * r
                + 1.42343711074968357734)
                / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966)
                    * r
                    + 0.14810397642748007459)
                    * r
                    + 0.68976733498510000455)
                    * r
                    + 1.6763848301838038494)
                    * r
                    + 2.05319162663775882187)
                    * r
                    + 1.);
        } else if r <= 27.0 {
            r += -5.0;
            val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                + 0.0012426609473880784386)
                * r
                + 0.026532189526576123093)
                * r
                + 0.29656057182850489123)
                * r
                + 1.7848265399172913358)
                * r
                + 5.4637849111641143699)
                * r
                + 6.6579046435011037772)
                / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5)
                    * r
                    + 7.868691311456132591e-4)
                    * r
                    + 0.0148753612908506148525)
                    * r
                    + 0.13692988092273580531)
                    * r
                    + 0.59983220655588793769)
                    * r
                    + 1.);
        } else if r >= 6.4e8 {
            val = r * std::f64::consts::SQRT_2;
        } else {
            const M_2PI: f64 = 6.283185307179586476925286766559;
            let s2 = -(lp * 2.0);
            let mut x2 = s2 - (M_2PI * s2).ln();
            if r < 36000.0 {
                x2 = s2 - (M_2PI * x2).ln() - 2.0 / (2.0 + x2);
                if r < 840.0 {
                    x2 = s2 - (M_2PI * x2).ln()
                        + 2.0 * (-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2)).ln_1p();
                    if r < 109.0 {
                        x2 = s2 - (M_2PI * x2).ln()
                            + 2.0
                                * (-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2))
                                    .ln_1p();
                        if r < 55.0 {
                            x2 = s2 - (M_2PI * x2).ln()
                                + 2.0
                                    * (-(1.0
                                        - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2))
                                            / (4.0 + x2))
                                        / (2.0 + x2))
                                        .ln_1p();
                        }
                    }
                }
            }
            val = x2.sqrt();
        }
        if q < 0.0 {
            val = -val;
        }
    }
    mu + sigma * val
}
