//! Exhaustive search for a 3x3 magic square of nine distinct squares.
//!
//! Open since LaBar (1984), popularised by Gardner (1996); 3x3 is the only
//! order still open, since Rome-Yamagishi settled every n >= 4 in 2024.
//!
//! The reduction that makes it searchable: a 3x3 magic square has magic sum
//! S = 3e where e is the centre, and every pair through the centre sums to
//! 2e. If all nine entries are squares then e = m^2, and each pair is
//! p^2 + q^2 = 2m^2. Setting s = (p+q)/2, t = (p-q)/2 gives s^2 + t^2 = m^2,
//! so every pair IS a Pythagorean triple with hypotenuse m, with
//! p = s+t and q = s-t. A solution therefore needs m to be the hypotenuse
//! of at least four triples -- necessary, not sufficient: m = 65 has four
//! and still yields nothing.
//!
//! With a centre and two entries chosen the rest is forced:
//!     b = 3e - a - c      d = e - a + c
//!     i = 2e - a    h = 2e - b    g = 2e - c    f = 2e - d
//! so the square exists iff b and d both land back on squares. That makes
//! the search exhaustive over m, not a heuristic.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn is_sq(v: i64) -> bool {
    if v < 0 {
        return false;
    }
    let r = (v as u64).isqrt();
    r * r == v as u64
}

/// Legs of every Pythagorean triple with hypotenuse <= n, grouped by
/// hypotenuse, but kept only for hypotenuses with at least `min_triples`.
/// Returned CSR-style: `at(m)` slices `legs`.
struct Triples {
    offset: Vec<u32>,
    legs: Vec<(u32, u32)>,
}

impl Triples {
    fn at(&self, m: u64) -> &[(u32, u32)] {
        let (i, j) = (self.offset[m as usize], self.offset[m as usize + 1]);
        &self.legs[i as usize..j as usize]
    }
}

/// Walk every primitive (u, v) and its multiples, calling `f(hyp, leg, leg)`.
fn for_each_triple(n: u64, mut f: impl FnMut(u64, u64, u64)) {
    let mut u = 2u64;
    while u * u + 1 <= n {
        let mut v = 1 + u % 2; // opposite parity to u
        while v < u {
            if gcd(u, v) == 1 {
                let h0 = u * u + v * v;
                if h0 > n {
                    break;
                }
                let (a0, b0) = (u * u - v * v, 2 * u * v);
                let mut k = 1;
                while k * h0 <= n {
                    f(k * h0, k * a0, k * b0);
                    k += 1;
                }
            }
            v += 2;
        }
        u += 1;
    }
}

fn collect_triples(n: u64, min_triples: u32) -> Triples {
    let mut count = vec![0u32; n as usize + 1];
    for_each_triple(n, |h, _, _| count[h as usize] += 1);

    let mut offset = vec![0u32; n as usize + 2];
    let mut total: u32 = 0;
    for m in 0..=n as usize {
        offset[m] = total;
        if count[m] >= min_triples {
            total += count[m];
        }
    }
    offset[n as usize + 1] = total;

    drop(count); // 4n bytes back before the two big allocations below

    let mut fill: Vec<u32> = offset[..=n as usize].to_vec();
    let mut legs = vec![(0u32, 0u32); total as usize];
    for_each_triple(n, |h, a, b| {
        let h = h as usize;
        if offset[h + 1] > offset[h] {
            // non-empty slice == this hypotenuse qualified
            legs[fill[h] as usize] = (a as u32, b as u32);
            fill[h] += 1;
        }
    });
    Triples { offset, legs }
}

/// Best arrangement for centre root m: (squares out of 9, the grid).
fn best_for(m: u64, legs: &[(u32, u32)]) -> (u32, [i64; 9]) {
    let e = (m * m) as i64;
    let mut elems: Vec<i64> = Vec::with_capacity(legs.len() * 2);
    for &(s, t) in legs {
        let (s, t) = (s as i64, t as i64);
        elems.push((s + t) * (s + t));
        elems.push((s - t).abs() * (s - t).abs());
    }
    elems.sort_unstable();
    elems.dedup();

    let mut best = (0u32, [0i64; 9]);
    for &a in &elems {
        for &c in &elems {
            let b = 3 * e - a - c;
            let d = e - a + c;
            let grid = [a, b, c, d, e, 2 * e - d, 2 * e - c, 2 * e - b, 2 * e - a];
            if grid.iter().any(|&v| v <= 0) {
                continue;
            }
            let mut seen = grid;
            seen.sort_unstable();
            if seen.windows(2).any(|w| w[0] == w[1]) {
                continue;
            }
            let n = grid.iter().filter(|&&v| is_sq(v)).count() as u32;
            if n > best.0 {
                best = (n, grid);
            }
        }
    }
    best
}

/// Every line sums to 3 * centre, entries positive and distinct.
fn is_magic(g: &[i64; 9]) -> bool {
    let s = 3 * g[4];
    let lines = [
        [0, 1, 2], [3, 4, 5], [6, 7, 8],
        [0, 3, 6], [1, 4, 7], [2, 5, 8],
        [0, 4, 8], [2, 4, 6],
    ];
    let mut seen = *g;
    seen.sort_unstable();
    g.iter().all(|&v| v > 0)
        && !seen.windows(2).any(|w| w[0] == w[1])
        && lines.iter().all(|l| l.iter().map(|&k| g[k]).sum::<i64>() == s)
}

fn show(m: u64, n: u32, g: &[i64; 9]) {
    println!("  m = {m}, centre = {}, magic sum = {}  --  {n}/9 squares", g[4], 3 * g[4]);
    for r in 0..3 {
        let row: Vec<String> = (0..3)
            .map(|k| {
                let v = g[3 * r + k];
                if is_sq(v) {
                    format!("{}^2", (v as u64).isqrt())
                } else {
                    format!("{v}")
                }
            })
            .collect();
        println!("      {:>14} {:>14} {:>14}", row[0], row[1], row[2]);
    }
}

fn self_check() {
    let t = collect_triples(1000, 1);
    assert_eq!(t.at(5).len(), 1, "hypotenuse 5 should have one triple");
    assert_eq!(t.at(25).len(), 2, "hypotenuse 25 should have two");
    assert_eq!(t.at(65).len(), 4, "hypotenuse 65 should have four");
    // four triples is necessary but not sufficient: 65 yields no valid square
    assert_eq!(best_for(65, t.at(65)).0, 0, "65 should admit no arrangement");

    let (n, g) = best_for(845, t.at(845));
    assert_eq!(n, 6, "845 should give the 6/9 near miss");
    assert!(is_magic(&g), "845's grid is not magic");
    assert_eq!(g[4], 845 * 845);
    assert!(is_sq(g[0]) && is_sq(g[2]) && is_sq(g[6]) && is_sq(g[8]), "diagonals must be square");
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut n: u64 = 1_000_000;
    let mut threads = std::thread::available_parallelism().map_or(1, |p| p.get());
    let mut k = 0;
    while k < args.len() {
        match args[k].as_str() {
            "--self-check" => {
                self_check();
                println!("self-check ok");
                return;
            }
            "-h" | "--help" => {
                println!("usage: magic [--limit N] [--threads N] [--self-check]");
                return;
            }
            "--limit" | "--threads" => {
                k += 1;
                let v: f64 = args.get(k).and_then(|s| s.parse().ok()).unwrap_or_else(|| {
                    eprintln!("magic: bad value for {}", args[k - 1]);
                    std::process::exit(2)
                });
                if args[k - 1] == "--limit" { n = v as u64 } else { threads = v as usize }
            }
            other => {
                eprintln!("magic: unknown argument {other:?}");
                std::process::exit(2);
            }
        }
        k += 1;
    }

    self_check();
    let t0 = Instant::now();
    let tri = collect_triples(n, 4);
    let quals: Vec<u64> = (5..=n).filter(|&m| !tri.at(m).is_empty()).collect();
    println!(
        "hypotenuses <= {n}: {} centres with >= 4 triples  [{:.1}s]",
        quals.len(),
        t0.elapsed().as_secs_f64()
    );

    let next = AtomicUsize::new(0);
    let best = Mutex::new((0u32, 0u64, [0i64; 9]));
    let solutions = Mutex::new(Vec::<(u64, [i64; 9])>::new());
    std::thread::scope(|s| {
        for _ in 0..threads.max(1) {
            let (next, best, solutions, tri, quals) = (&next, &best, &solutions, &tri, &quals);
            s.spawn(move || {
                let mut local = (0u32, 0u64, [0i64; 9]);
                loop {
                    let idx = next.fetch_add(1, Ordering::Relaxed);
                    if idx >= quals.len() {
                        break;
                    }
                    let m = quals[idx];
                    let (cnt, g) = best_for(m, tri.at(m));
                    if cnt == 9 {
                        assert!(is_magic(&g), "reported a non-magic grid");
                        solutions.lock().unwrap().push((m, g));
                    }
                    if cnt > local.0 || (cnt == local.0 && cnt > 0 && m < local.1) {
                        local = (cnt, m, g);
                    }
                }
                let mut b = best.lock().unwrap();
                if local.0 > b.0 || (local.0 == b.0 && local.0 > 0 && local.1 < b.1) {
                    *b = local;
                }
            });
        }
    });

    let found = solutions.into_inner().unwrap();
    let (cnt, m, g) = best.into_inner().unwrap();
    println!(
        "{} centres examined, {} solutions, best {cnt}/9  [{:.1}s, {} threads]",
        quals.len(),
        found.len(),
        t0.elapsed().as_secs_f64(),
        threads.max(1)
    );
    if cnt > 0 {
        assert!(is_magic(&g), "reported a non-magic grid");
        show(m, cnt, &g);
    }
    for (m, g) in &found {
        println!("\n*** MAGIC SQUARE OF SQUARES ***");
        show(*m, 9, g);
    }
}
