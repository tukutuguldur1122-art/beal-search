//! Brute-force search for a counterexample to the Beal conjecture.
//!
//! Beal: if A^x + B^y = C^z with A, B, C positive integers and x, y, z > 2,
//! then A, B and C share a prime factor.
//!
//! A counterexample is a solution with gcd(A, B, C) == 1. Finding one is
//! worth $1,000,000 and is not going to happen here -- the conjecture has
//! survived searches far past anything this reaches. What a run does show
//! is that the machinery works, by turning up the known gcd > 1 solutions
//! (3^3 + 6^3 = 3^5, 7^3 + 7^4 = 14^3, ...).

use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

const SIEVE: usize = 1 << 20; // power of two so the modulus is a bitwise AND
const MASK: u64 = SIEVE as u64 - 1;

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Sorted C^z values <= limit (C >= 2, z >= 3) with aligned (C, z).
///
/// One entry per value, keeping the smallest base. Safe: if v == C1^z1 ==
/// C2^z2 then C1 and C2 are powers of a common root and share prime
/// factors, which is all gcd(A, B, C) depends on.
fn power_table(limit: u64) -> (Vec<u64>, Vec<(u64, u32)>) {
    let mut rows: Vec<(u64, u64, u32)> = Vec::new();
    let mut c: u64 = 2;
    loop {
        match c.checked_pow(3) {
            Some(v) if v <= limit => {
                let (mut v, mut z) = (v, 3u32);
                loop {
                    rows.push((v, c, z));
                    match v.checked_mul(c) {
                        Some(nv) if nv <= limit => {
                            v = nv;
                            z += 1;
                        }
                        _ => break,
                    }
                }
            }
            _ => break,
        }
        c += 1;
    }
    rows.sort_by_key(|r| r.0); // stable, so equal values stay in base order
    rows.dedup_by_key(|r| r.0);
    (rows.iter().map(|r| r.0).collect(), rows.iter().map(|r| (r.1, r.2)).collect())
}

/// Sorted (value, base, exp) for base^exp <= limit, 3 <= exp <= max_exp.
///
/// One entry per value, smallest base -- equivalently largest exponent.
/// 2^9 and 8^3 are the same number, and since gcd(A, B, C) == 1 is
/// invariant under re-rooting, a dropped representation cannot hide a
/// counterexample.
fn terms(max_base: u64, max_exp: u32, limit: u64) -> Vec<(u64, u64, u32)> {
    let mut out: Vec<(u64, u64, u32)> = Vec::new();
    for b in 1..=max_base {
        let mut v = match b.checked_pow(3) {
            Some(v) if v <= limit => v,
            _ => break,
        };
        let mut e = 3u32;
        while e <= max_exp {
            out.push((v, b, e));
            if b == 1 {
                break; // 1^x is the same value for every x
            }
            match v.checked_mul(b) {
                Some(nv) if nv <= limit => {
                    v = nv;
                    e += 1;
                }
                _ => break,
            }
        }
    }
    out.sort_by_key(|r| r.0);
    out.dedup_by_key(|r| r.0);
    out
}

/// One solution: A^x + B^y = C^z, with g = gcd(A, B, C). g == 1 is a counterexample.
struct Hit {
    i: usize,
    j: usize,
    a: u64,
    x: u32,
    b: u64,
    y: u32,
    c: u64,
    z: u32,
    g: u64,
}

/// Every A^x + B^y = C^z with A^x <= B^y and exponents >= 3, in (i, j) order.
///
/// Only A, B, x, y are bounded by max_base and max_exp. C and z fall out of
/// the sum and are bounded by limit alone: capping C at max_base would
/// discard real solutions such as 1647^4 + 19764^3 = 24705^3.
///
/// A modular sieve does the rejecting. Every C^z marks its residue mod
/// SIEVE, so a sum on an unmarked residue cannot be a perfect power and is
/// dropped without a binary search. Sound by construction -- a real hit is
/// in the table, so its residue is marked.
fn search(max_base: u64, max_exp: u32, limit: u64, threads: usize) -> Vec<Hit> {
    let (powers, meta) = power_table(limit);
    let ts = terms(max_base, max_exp, limit);
    let vals: Vec<u64> = ts.iter().map(|t| t.0).collect();

    let mut sieve = vec![0u64; SIEVE / 64];
    for &p in &powers {
        let r = (p & MASK) as usize;
        sieve[r >> 6] |= 1u64 << (r & 63);
    }
    debug_assert!(powers.iter().all(|&p| {
        let r = (p & MASK) as usize;
        sieve[r >> 6] >> (r & 63) & 1 == 1
    }));

    // vals is sorted and B^y >= A^x, so beyond here no pair can fit
    let cutoff = vals.partition_point(|&v| v.saturating_mul(2) <= limit);
    let next = AtomicUsize::new(0);

    let mut out: Vec<Hit> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..threads.max(1))
            .map(|_| {
                let (next, vals, ts, powers, meta, sieve) =
                    (&next, &vals, &ts, &powers, &meta, &sieve);
                s.spawn(move || {
                    let mut local: Vec<Hit> = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= cutoff {
                            break;
                        }
                        let ax = vals[i];
                        let room = limit - ax;
                        let hi = vals.partition_point(|&v| v <= room);
                        let (_, a, x) = ts[i];
                        for j in i..hi {
                            let sum = ax + vals[j];
                            let r = (sum & MASK) as usize;
                            if sieve[r >> 6] >> (r & 63) & 1 == 0 {
                                continue;
                            }
                            if let Ok(k) = powers.binary_search(&sum) {
                                let (_, b, y) = ts[j];
                                let (c, z) = meta[k];
                                local.push(Hit {
                                    i, j, a, x, b, y, c, z,
                                    g: gcd(gcd(a, b), c),
                                });
                            }
                        }
                    }
                    local
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    out.sort_by_key(|h| (h.i, h.j)); // deterministic, thread count irrelevant
    out
}

fn self_check() -> usize {
    let hits = search(10, 9, 1_000_000, 1);
    assert!(!hits.is_empty(), "search found nothing at all -- machinery is broken");

    let mut eqs: Vec<(u64, u64)> = hits.iter().map(|h| (h.a.pow(h.x), h.b.pow(h.y))).collect();
    eqs.sort_unstable();
    let before = eqs.len();
    eqs.dedup();
    assert_eq!(before, eqs.len(), "duplicate representations leaked into the output");

    assert!(hits.iter().all(|h| h.g > 1), "counterexample in the check range?!");

    let find = |a, x, b, y| {
        hits.iter()
            .find(|h| (h.a, h.x, h.b, h.y) == (a, x, b, y))
            .map(|h| h.g)
    };
    assert_eq!(find(3, 3, 6, 3), Some(3), "lost 3^3 + 6^3 = 3^5");
    assert_eq!(find(7, 3, 7, 4), Some(7), "lost 7^3 + 7^4 = 14^3");

    // threading must not change the answer
    let one = search(300, 12, 2_000_000, 1);
    let many = search(300, 12, 2_000_000, 8);
    assert_eq!(one.len(), many.len(), "thread count changed the result count");
    assert!(
        one.iter().zip(&many).all(|(p, q)| (p.i, p.j, p.g) == (q.i, q.j, q.g)),
        "thread count changed the results"
    );
    hits.len()
}

/// Parse a limit: exact for plain integers, 1e13 notation also works.
fn parse_limit(s: &str) -> Result<u64, String> {
    let v = match s.parse::<u64>() {
        Ok(v) => v,
        Err(_) => {
            let f: f64 = s.parse().map_err(|_| format!("not a usable limit: {s:?}"))?;
            if !f.is_finite() || f < 0.0 || f > u64::MAX as f64 {
                return Err(format!("not a usable limit: {s:?}"));
            }
            f as u64
        }
    };
    if v < 8 {
        // 2^3 is the smallest C^z there is, so below 8 the search is empty
        return Err(format!("limit must be at least 8, got {v}"));
    }
    if v > u64::MAX / 2 {
        return Err(format!("limit must be at most {} so sums fit in u64", u64::MAX / 2));
    }
    Ok(v)
}

const USAGE: &str = "\
usage: beal [--max-base N] [--max-exp N] [--limit N] [--threads N] [--self-check]

  --max-base N   largest A and B to try        (default 3000)
  --max-exp N    largest x and y to try        (default 40)
  --limit N      largest A^x + B^y considered  (default 1e11, accepts 1e13)
  --threads N    worker threads                (default: all cores)
  --self-check   run the assertions and exit";

fn main() {
    let (mut max_base, mut max_exp, mut limit) = (3000u64, 40u32, 100_000_000_000u64);
    let mut threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut only_check = false;

    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut k = 0;
    while k < args.len() {
        match args[k].as_str() {
            "--self-check" => only_check = true,
            "-h" | "--help" => {
                println!("{USAGE}");
                return;
            }
            "--max-base" => max_base = value_of(&args, &mut k).parse().unwrap_or_else(die),
            "--max-exp" => max_exp = value_of(&args, &mut k).parse().unwrap_or_else(die),
            "--threads" => threads = value_of(&args, &mut k).parse().unwrap_or_else(die),
            "--limit" => limit = parse_limit(&value_of(&args, &mut k)).unwrap_or_else(die),
            other => {
                eprintln!("beal: unknown argument {other:?}\n\n{USAGE}");
                std::process::exit(2);
            }
        }
        k += 1;
    }

    let n = self_check(); // cheap, so every run re-verifies the machinery first
    if only_check {
        println!("self-check ok: {n} solutions, all gcd > 1, one row per equation");
        return;
    }

    let t0 = Instant::now();
    let hits = search(max_base, max_exp, limit, threads);
    let counterexamples = hits.iter().filter(|h| h.g == 1).count();
    for h in &hits {
        let tag = if h.g == 1 {
            "COUNTEREXAMPLE".to_string()
        } else {
            format!("gcd={}", h.g)
        };
        println!("{}^{} + {}^{} = {}^{}   {}", h.a, h.x, h.b, h.y, h.c, h.z, tag);
    }
    println!("\nbases <= {max_base}, exponents 3..{max_exp}, sums <= {limit}");
    println!(
        "one row per numeric equation; bases are the smallest representation \
         (largest exponent) and gcd is that representation's"
    );
    println!(
        "{} solutions, {} counterexamples, {:.1}s ({} threads)",
        hits.len(),
        counterexamples,
        t0.elapsed().as_secs_f64(),
        threads.max(1)
    );
}

/// The value following a flag, or exit with a usage error.
fn value_of(args: &[String], k: &mut usize) -> String {
    let name = args[*k].clone();
    *k += 1;
    match args.get(*k) {
        Some(v) => v.clone(),
        None => {
            eprintln!("beal: {name} needs a value");
            std::process::exit(2)
        }
    }
}

fn die<T, E: std::fmt::Display>(e: E) -> T {
    eprintln!("beal: {e}");
    std::process::exit(2)
}
