//! Compare `ancombc2_stats::rmath` with R's own values, bit for bit.
//!
//!     cargo run --release -p ancombc2-stats --example rmath_check -- <cases.bin>
//!
//! The file is written by `scripts/gen_rmath_cases.R`. Exit status is non-zero on
//! any record whose bits differ (NaN is compared as "both NaN").
use ancombc2_stats::rmath::{pbeta, pf, pt};
use std::io::Read;

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: rmath_check <cases.bin>");
    let mut buf = Vec::new();
    std::fs::File::open(&path)
        .unwrap()
        .read_to_end(&mut buf)
        .unwrap();
    let v: Vec<f64> = buf
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let names = ["", "pt", "pf", "pbeta"];
    let mut n = [0usize; 4];
    let mut bad = [0usize; 4];
    let mut shown = 0;
    for r in v.chunks_exact(7) {
        let (f, x, a, b) = (r[0] as usize, r[1], r[2], r[3]);
        let (lt, lp, want) = (r[4] != 0.0, r[5] != 0.0, r[6]);
        let got = match f {
            1 => pt(x, a, lt, lp),
            2 => pf(x, a, b, lt, lp),
            3 => pbeta(x, a, b, lt, lp),
            _ => panic!("bad fn id {f}"),
        };
        n[f] += 1;
        let same = got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan());
        if !same {
            bad[f] += 1;
            if shown < 25 {
                shown += 1;
                eprintln!(
                    "{}(x={:e}, a={:e}, b={:e}, lower={}, log={}): R {:e} ({:#x}) Rust {:e} ({:#x})",
                    names[f], x, a, b, lt, lp, want, want.to_bits(), got, got.to_bits()
                );
            }
        }
    }
    let mut fail = false;
    for f in 1..4 {
        println!("{:6} {:9} records, {:7} differ", names[f], n[f], bad[f]);
        fail |= bad[f] > 0;
    }
    if fail {
        println!("RMATH CHECK: FAIL");
        std::process::exit(1);
    }
    println!("RMATH CHECK: PASS (every value bit-identical to R)");
}
