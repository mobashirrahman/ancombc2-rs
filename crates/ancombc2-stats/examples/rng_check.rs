//! Replays R's RNG draws (scripts/gen_rng_cases.R) through the Rust port and
//! requires identical bits and an identical final `.Random.seed`.
use ancombc2_stats::rmath::rng::RngState;

fn ints(l: &str) -> Vec<i32> {
    l.split_whitespace().map(|t| t.parse().unwrap()).collect()
}

fn main() {
    let path = std::env::args().nth(1).expect("cases file");
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let (mut ok, mut bad) = (0usize, 0usize);
    while let Some(h) = lines.next() {
        let f: Vec<&str> = h.split_whitespace().collect();
        let (kind, par, n): (&str, f64, usize) =
            (f[1], f[2].parse().unwrap(), f[3].parse().unwrap());
        let s0 = ints(lines.next().unwrap());
        let want: Vec<u64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|t| u64::from_str_radix(t, 16).unwrap())
            .collect();
        let s1 = ints(lines.next().unwrap());
        let (mut st, code) = RngState::from_seed(&s0).expect("supported kind");
        let got: Vec<u64> = (0..n)
            .map(|_| {
                match kind {
                    "unif" => st.unif_rand(),
                    "norm" => st.norm_rand(),
                    "exp" => st.exp_rand(),
                    "gamma" => st.rgamma(par, 1.0),
                    "chisq" => st.rchisq(par),
                    "t" => st.rt(par),
                    _ => unreachable!(),
                }
                .to_bits()
            })
            .collect();
        if got == want && st.to_seed(code) == s1 {
            ok += 1;
        } else {
            bad += 1;
            if bad <= 5 {
                let first = got.iter().zip(&want).position(|(a, b)| a != b);
                eprintln!(
                    "MISMATCH {h}: first differing draw {first:?}, seed equal {}",
                    st.to_seed(code) == s1
                );
            }
        }
    }
    println!("RNG: {ok} cases identical, {bad} differ");
    if bad > 0 {
        std::process::exit(1);
    }
}
