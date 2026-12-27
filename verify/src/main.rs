//! Independent checker for the witness file cert.txt.
//!
//! Claim checked: for every pair of bytes (r4,r5) and all 24-bit a=(r1,r2,r3), b=(r8,r7,r6),
//! the 8x8 pattern with rows r1..r8 has a predecessor on the 10x10 board.
//!
//! For a pattern row index i=1..8 the predecessor rows are p0..p9 (10 cells each).  A witness is a
//! state s=(p4,p5).  Reach(s,r4) = set of a such that rows p0..p3 exist with
//! Life(p3,p4,p5)=r4, Life(p2,p3,p4)=r3, Life(p1,p2,p3)=r2, Life(p0,p1,p2)=r1.
//! The lower half is the same thing upside down: Reach((p5,p4),r5) contains b.
//! For each line "r4 r5 K s:w s:w ..." we check that every pair (a,b) has a listed s with
//! a in Reach(s,r4) and b in Reach(flip s,r5).
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

const ROWS: usize = 1024;
const CH: usize = 128; // chunks of 512 patterns
type B512 = [u64; 8];

/// Next state of the 8 inner cells of the middle row, directly from the rule.
fn life_row(up: usize, mid: usize, down: usize) -> usize {
    let mut out = 0;
    for c in 1..=8 {
        let mut n = 0;
        for d in [c - 1, c, c + 1] {
            n += (up >> d) & 1;
            n += (down >> d) & 1;
            if d != c { n += (mid >> d) & 1; }
        }
        let alive = (mid >> c) & 1 == 1;
        if (alive && (n == 2 || n == 3)) || (!alive && n == 3) { out |= 1 << (c - 1); }
    }
    out
}
/// Table-driven version; checked against life_row in main.
struct Fast { t: Vec<u8> }
impl Fast {
    fn new() -> Fast {
        let mut t = vec![0u8; 1 << 18];
        for a in 0..64 { for b in 0..64 { for c in 0..64 { t[a << 12 | b << 6 | c] = (life_row(a, b, c) & 15) as u8; } } }
        Fast { t }
    }
    #[inline] fn f(&self, a: usize, b: usize, c: usize) -> usize {
        (self.t[(a & 63) << 12 | (b & 63) << 6 | (c & 63)] | self.t[(a >> 4) << 12 | (b >> 4) << 6 | (c >> 4)] << 4) as usize
    }
}
fn mirror8(x: usize) -> usize { (0..8).filter(|i| x >> i & 1 == 1).map(|i| 1 << (7 - i)).sum() }

#[derive(Clone, Copy)] struct Ptr<T>(*mut T);
unsafe impl<T> Send for Ptr<T> {} unsafe impl<T> Sync for Ptr<T> {}
impl<T> Ptr<T> { fn at(&self, i: usize) -> *mut T { unsafe { self.0.add(i) } } }

fn par<F: Fn(usize) + Sync>(n: usize, th: usize, f: F) {
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| { for _ in 0..th { s.spawn(|| loop { let i = next.fetch_add(1, Ordering::Relaxed); if i >= n { break; } f(i); }); } });
}
/// table[chunk][p3][p2] = the 512 bits (r1 + 256*(r2 mod 2)) , r2/2 = chunk
fn build_table(fast: &Fast, th: usize) -> Vec<B512> {
    // first[p1][p2] = set of r1
    let mut first = vec![[0u64; 4]; ROWS * ROWS];
    for p0 in 0..ROWS { for p1 in 0..ROWS { for p2 in 0..ROWS { let r = fast.f(p0, p1, p2); first[p1 * ROWS + p2][r >> 6] |= 1 << (r & 63); } } }
    let mut tab: Vec<B512> = vec![[0; 8]; CH * ROWS * ROWS];
    let tp = Ptr(tab.as_mut_ptr());
    par(ROWS, th, |p3| {
        let mut tmp = vec![[0u64; 4]; 256];
        for p2 in 0..ROWS {
            tmp.iter_mut().for_each(|x| *x = [0; 4]);
            for p1 in 0..ROWS { let r2 = fast.f(p1, p2, p3); let q = &first[p1 * ROWS + p2]; for k in 0..4 { tmp[r2][k] |= q[k]; } }
            for c in 0..CH { let mut o = [0u64; 8]; o[..4].copy_from_slice(&tmp[2 * c]); o[4..].copy_from_slice(&tmp[2 * c + 1]); unsafe { *tp.at((c * ROWS + p3) * ROWS + p2) = o; } }
        }
    });
    tab
}
/// Bit position inside a reach set: ((r2>>1)<<17)|(r3<<9)|((r2&1)<<8)|r1
fn decode(x: usize) -> (usize, usize, usize) { (x & 255, (x >> 17) << 1 | (x >> 8 & 1), x >> 9 & 255) }
const SETLEN: usize = CH * 256; // in B512
/// Reach sets of many (p4,p5,r4) at once.
fn reach(jobs: &[(usize, usize, usize)], out: &mut [Vec<B512>], tab: &[B512], fast: &Fast, th: usize) {
    let ptrs: Vec<Ptr<B512>> = out.iter_mut().map(|v| { v.clear(); v.resize(SETLEN, [0; 8]); Ptr(v.as_mut_ptr()) }).collect();
    let mut byrow: Vec<Vec<(usize, usize)>> = vec![vec![]; ROWS];
    let mut maps: HashMap<(usize, usize), usize> = HashMap::new(); let mut mv: Vec<Vec<u8>> = vec![];
    for (j, &(p4, p5, r4)) in jobs.iter().enumerate() { for p3 in 0..ROWS { if fast.f(p3, p4, p5) == r4 {
        let id = *maps.entry((p3, p4)).or_insert_with(|| { mv.push((0..ROWS).map(|p2| fast.f(p2, p3, p4) as u8).collect()); mv.len() - 1 });
        byrow[p3].push((j, id)); } } }
    par(CH, th, |c| for p3 in 0..ROWS { if byrow[p3].is_empty() { continue; }
        let src = &tab[(c * ROWS + p3) * ROWS..(c * ROWS + p3 + 1) * ROWS];
        for &(j, id) in &byrow[p3] {
            let dst: &mut [B512; 256] = unsafe { &mut *(ptrs[j].at(c * 256) as *mut [B512; 256]) };
            for (s, &r3) in src.iter().zip(mv[id].iter()) { let d = &mut dst[r3 as usize]; for k in 0..8 { d[k] |= s[k]; } }
        } });
}
struct Line { r4: usize, r5: usize, st: Vec<(usize, u32)> }
/// weight sums of all 2^24 patterns as 8 bit planes; returns (planes, minimum)
fn weigh(sets: &[&[B512]], w: &[u32]) -> (Vec<[B512; 8]>, u32) {
    let mut pl = vec![[[0u64; 8]; 8]; SETLEN];
    for (i, s) in sets.iter().enumerate() { if w[i] == 0 { continue; }
        for (p, x) in pl.iter_mut().zip(s.iter()) { for b in 0..8 { if w[i] >> b & 1 == 1 {
            let mut carry = *x; for q in b..8 { for k in 0..8 { let t = p[q][k] & carry[k]; p[q][k] ^= carry[k]; carry[k] = t; } } } } } }
    let mut cand = vec![[!0u64; 8]; SETLEN]; let mut min = 0;
    for b in (0..8).rev() {
        let any = pl.iter().zip(cand.iter()).any(|(p, c)| (0..8).any(|k| c[k] & !p[b][k] != 0));
        if any { for (p, c) in pl.iter().zip(cand.iter_mut()) { for k in 0..8 { c[k] &= !p[b][k]; } } } else { min |= 1 << b; }
    }
    (pl, min)
}
/// patterns of weight <= lim: sorted by weight, with their hit vectors
fn light(sets: &[&[B512]], pl: &[[B512; 8]], lim: u32) -> (Vec<u32>, Vec<u32>, Vec<Vec<u64>>) {
    let mut items: Vec<(u32, u32)> = vec![];
    for (i, p) in pl.iter().enumerate() { for k in 0..8 {
        let (mut lt, mut eq) = (0u64, !0u64);
        for b in (0..8).rev() { if lim >> b & 1 == 1 { lt |= eq & !p[b][k]; eq &= p[b][k]; } else { eq &= !p[b][k]; } }
        let mut m = lt | eq;
        while m != 0 { let t = m.trailing_zeros(); m &= m - 1; let w: u32 = (0..8).map(|b| ((p[b][k] >> t & 1) as u32) << b).sum(); items.push((w, (i * 512 + k * 64) as u32 + t)); }
    } }
    items.sort_unstable();
    let nw = (sets.len() + 63) / 64;
    let mut v = vec![vec![0u64; items.len()]; nw];
    for (j, s) in sets.iter().enumerate() { let col = &mut v[j / 64]; for (o, it) in col.iter_mut().zip(items.iter()) { let x = it.1 as usize; *o |= (s[x >> 9][x >> 6 & 7] >> (x & 63) & 1) << (j % 64); } }
    (items.iter().map(|x| x.0).collect(), items.iter().map(|x| x.1).collect(), v)
}
/// Ok(pairs compared) or Err(first unhit pair)
fn join(sa: &[&[B512]], sb: &[&[B512]], w: &[u32]) -> Result<u64, (u32, u32)> {
    let total: u32 = w.iter().sum(); assert!(total < 256);
    let (pa, ma) = weigh(sa, w); let (pb, mb) = weigh(sb, w);
    // an unhit pair satisfies weight(a)+weight(b) <= total
    if ma + mb > total { return Ok(0); }
    let (wa, ia, va) = light(sa, &pa, total - mb); let (wb, ib, vb) = light(sb, &pb, total - ma);
    let mut cmp = 0u64; let mut end = wb.len();
    for i in 0..wa.len() {
        while end > 0 && wa[i] + wb[end - 1] > total { end -= 1; }
        cmp += end as u64; let f = va[0][i];
        for (c, blk) in vb[0][..end].chunks(256).enumerate() {
            let mut miss = 0u64; for &g in blk { miss += (f & g == 0) as u64; }
            if miss > 0 { for (o, &g) in blk.iter().enumerate() { if f & g == 0 { let j = c * 256 + o; if (1..va.len()).all(|q| va[q][i] & vb[q][j] == 0) { return Err((ia[i], ib[j])); } } } }
        }
    }
    Ok(cmp)
}
fn main() {
    let av: Vec<String> = std::env::args().collect();
    // verify cert.txt out.log threads max_seconds [selftest-drop]
    let th: usize = av[3].parse().unwrap(); let maxs: f64 = av[4].parse().unwrap(); let drop = av.len() > 5;
    let t0 = Instant::now(); let fast = Fast::new();
    let mut x = 12345usize; for _ in 0..2_000_000 { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); let y = x >> 30; let (a, b, c) = (y & 1023, y >> 10 & 1023, y >> 20 & 1023); assert_eq!(fast.f(a, b, c), life_row(a, b, c)); }
    let txt = std::fs::read_to_string(&av[1]).unwrap(); let mut lines: Vec<Line> = vec![]; let mut seen = vec![false; 65536]; let mut have = vec![false; 65536];
    for l in txt.lines() { let p: Vec<&str> = l.split_whitespace().collect(); let h = |s: &str| usize::from_str_radix(s, 16).unwrap();
        let (r4, r5) = (h(p[0]), h(p[1])); let n: usize = p[2].parse().unwrap(); assert_eq!(n, p.len() - 3);
        let mut st: Vec<(usize, u32)> = p[3..].iter().map(|q| { let (a, b) = q.split_once(':').unwrap(); let s = h(a); assert!(s < 1 << 20); (s, b.parse().unwrap()) }).collect();
        if drop { st.truncate(n * 2 / 3); }
        if have[r4 << 8 | r5] { continue; } have[r4 << 8 | r5] = true;
        for (a, b) in [(r4, r5), (r5, r4), (mirror8(r4), mirror8(r5)), (mirror8(r5), mirror8(r4))] { seen[a << 8 | b] = true; }
        lines.push(Line { r4, r5, st }); }
    let cov = seen.iter().filter(|&&x| x).count(); println!("lines {} middle pairs covered (with mirror / upside-down) {} of 65536", lines.len(), cov);
    let mut done = std::collections::HashSet::new();
    if let Ok(t) = std::fs::read_to_string(&av[2]) { for l in t.lines() { let p: Vec<&str> = l.split_whitespace().collect(); if p.len() == 4 && p[2] == "OK" { done.insert((usize::from_str_radix(p[0], 16).unwrap(), usize::from_str_radix(p[1], 16).unwrap())); } } }
    lines.retain(|l| !done.contains(&(l.r4, l.r5))); lines.sort_by_key(|l| (l.r4, l.r5)); println!("already checked {}, to do {}", done.len(), lines.len());
    let tab = build_table(&fast, th); println!("table built {:.1}s", t0.elapsed().as_secs_f64());
    use std::io::Write; let log = std::sync::Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(&av[2]).unwrap());
    let mut pool: Vec<Vec<B512>> = vec![]; let mut i = 0; let bad = AtomicUsize::new(0); let mut nd = 0;
    while i < lines.len() && t0.elapsed().as_secs_f64() < maxs {
        // group lines with the same r4; at most 700 reach sets in memory
        let mut e = i; let mut idx: HashMap<(usize, usize, usize), usize> = HashMap::new(); let mut jobs = vec![];
        while e < lines.len() && lines[e].r4 == lines[i].r4 { let l = &lines[e]; let mut new = vec![];
            for &(s, _) in &l.st { let (p4, p5) = (s & 1023, s >> 10); for k in [(p4, p5, l.r4), (p5, p4, l.r5)] { if !idx.contains_key(&k) && !new.contains(&k) { new.push(k); } } }
            if e > i && jobs.len() + new.len() > 700 { break; } for k in new { idx.insert(k, jobs.len()); jobs.push(k); } e += 1; }
        while pool.len() < jobs.len() { pool.push(vec![]); }
        reach(&jobs, &mut pool[..jobs.len()], &tab, &fast, th);
        par(e - i, th, |q| { let l = &lines[i + q]; let w: Vec<u32> = l.st.iter().map(|x| x.1).collect();
            let sa: Vec<&[B512]> = l.st.iter().map(|x| &pool[idx[&(x.0 & 1023, x.0 >> 10, l.r4)]][..]).collect(); let sb: Vec<&[B512]> = l.st.iter().map(|x| &pool[idx[&(x.0 >> 10, x.0 & 1023, l.r5)]][..]).collect();
            match join(&sa, &sb, &w) { Ok(c) => writeln!(log.lock().unwrap(), "{:02x} {:02x} OK {}", l.r4, l.r5, c).unwrap(),
                Err((a, b)) => { bad.fetch_add(1, Ordering::Relaxed); println!("FAIL {:02x} {:02x} a={:?} b={:?}", l.r4, l.r5, decode(a as usize), decode(b as usize)); } } });
        nd += e - i; i = e;
    }
    println!("checked {} lines this run, failures {}, remaining {}, {:.1}s", nd, bad.load(Ordering::Relaxed), lines.len() - i, t0.elapsed().as_secs_f64());
}
