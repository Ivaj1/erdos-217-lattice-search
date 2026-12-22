// Exhaustive search for n-point crescent configurations in the lattice with norm a^2 + t*a*b + m*b^2.
// Every configuration has a diametral pair; translate it to {0,v} with |v|^2 = M maximal.
// usage: crescent n t m Mmin Mmax
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;
type P = (i64, i64);
#[derive(Clone, Copy)]
struct Lat { t: i64, m: i64 }
impl Lat {
    #[inline] fn q(&self, x: P) -> i64 { x.0 * x.0 + self.t * x.0 * x.1 + self.m * x.1 * x.1 }
    fn auts(&self) -> Vec<[i64; 4]> {
        // integral matrices preserving the form (entries are small because columns are short vectors)
        let mut r = vec![];
        for a in -3..=3 { for b in -3..=3 { for c in -3..=3 { for d in -3..=3 {
            if (a * d - b * c as i64).abs() != 1 { continue; }
            let f = |x: P| (a * x.0 + b * x.1, c * x.0 + d * x.1);
            if self.q(f((1, 0))) == 1 && self.q(f((0, 1))) == self.m && self.q(f((1, 1))) == 1 + self.t + self.m { r.push([a, b, c, d]); }
        }}}}
        r
    }
}
#[inline] fn cross(a: P, b: P, c: P) -> i64 { (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0) }
#[inline] fn sub(a: P, b: P) -> P { (a.0 - b.0, a.1 - b.1) }
#[inline] fn concyclic(l: Lat, a: P, b: P, c: P, d: P) -> bool {
    let (x, y, z) = (sub(b, a), sub(c, a), sub(d, a));
    let (p, q, r) = (l.q(x), l.q(y), l.q(z));
    p * (y.0 * z.1 - y.1 * z.0) - q * (x.0 * z.1 - x.1 * z.0) + r * (x.0 * y.1 - x.1 * y.0) == 0
}
struct S { l: Lat, n: usize, pts: Vec<P>, cnt: Vec<u8>, ge: [u8; 24], nodes: u64, found: Vec<Vec<P>> }
impl S {
    #[inline] fn inc(&mut self, d: usize) -> bool { // returns whether the staircase still fits
        self.cnt[d] += 1; let c = self.cnt[d] as usize; self.ge[c] += 1;
        c < self.n && (self.ge[c] as usize) <= self.n - c
    }
    #[inline] fn dec(&mut self, d: usize) { let c = self.cnt[d] as usize; self.ge[c] -= 1; self.cnt[d] -= 1; }
    fn add(&mut self, x: P) -> bool { // adds all distances from x to pts; undoes on failure
        for i in 0..self.pts.len() {
            let d = self.l.q(sub(x, self.pts[i])) as usize;
            if d >= self.cnt.len() { for j in 0..i { let e = self.l.q(sub(x, self.pts[j])) as usize; self.dec(e); } return false; }
            if !self.inc(d) { for j in 0..=i { let e = self.l.q(sub(x, self.pts[j])) as usize; self.dec(e); } return false; }
        }
        true
    }
    fn rem(&mut self, x: P) { for i in 0..self.pts.len() { let d = self.l.q(sub(x, self.pts[i])) as usize; self.dec(d); } }
    // general position of x with the last point and every earlier pair / single
    fn gp(&self, x: P) -> bool {
        let k = self.pts.len(); let y = self.pts[k - 1];
        for i in 0..k - 1 { if cross(self.pts[i], y, x) == 0 { return false; } }
        for i in 0..k - 1 { for j in 0..i { if concyclic(self.l, self.pts[i], self.pts[j], y, x) { return false; } } }
        true
    }
    fn rec(&mut self, cand: &[P]) {
        self.nodes += 1;
        if self.pts.len() == self.n { self.found.push(self.pts.clone()); return; }
        let need = self.n - self.pts.len();
        if cand.len() < need { return; }
        for i in 0..=cand.len() - need {
            let x = cand[i];
            if !self.add(x) { continue; }
            self.pts.push(x);
            if need == 1 { self.rec(&[]); }
            else {
                let mut next = Vec::with_capacity(cand.len() - i);
                for &y in &cand[i + 1..] { if self.add(y) { self.rem(y); if self.gp(y) { next.push(y); } } }
                self.rec(&next);
            }
            self.pts.pop(); self.rem(x);
        }
    }
}
fn main() {
    let a: Vec<i64> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    let (n, l, m0, m1) = (a[0] as usize, Lat { t: a[1], m: a[2] }, a[3], a[4]);
    let auts = l.auts();
    let r = ((m1 as f64) * 4.0).sqrt() as i64 + 3;
    let mut vs: Vec<(i64, P)> = vec![];
    for x in -r..=r { for y in -r..=r {
        let q = l.q((x, y)); if q < m0 || q > m1 { continue; }
        let mx = auts.iter().map(|g| (g[0] * x + g[1] * y, g[2] * x + g[3] * y)).max().unwrap();
        if mx == (x, y) { vs.push((q, mx)); }
    }}
    vs.sort();
    // jobs: (v, index of the third point)
    let mut jobs: Vec<(P, i64, usize)> = vec![]; let mut cands: Vec<Vec<P>> = vec![]; let mut id = vec![];
    for (k, &(q, v)) in vs.iter().enumerate() {
        let mut c = vec![];
        for x in -r..=r { for y in -r..=r { let p = (x, y); if l.q(p) <= q && l.q(sub(p, v)) <= q && cross((0, 0), v, p) != 0 { c.push(p); } } }
        for i in 0..c.len() { jobs.push((v, q, i)); id.push(k); }
        cands.push(c);
    }
    let next = AtomicUsize::new(0); let nodes = AtomicU64::new(0); let out = Mutex::new(Vec::<(i64, Vec<P>)>::new());
    std::thread::scope(|s| { for _ in 0..std::thread::available_parallelism().unwrap().get() { s.spawn(|| loop {
        let j = next.fetch_add(1, Ordering::Relaxed); if j >= jobs.len() { break; }
        let (v, q, i) = jobs[j]; let c = &cands[id[j]];
        let mut st = S { l, n, pts: vec![(0, 0)], cnt: vec![0; q as usize + 1], ge: [0; 24], nodes: 0, found: vec![] };
        assert!(st.add(v)); st.pts.push(v);
        let x = c[i]; if !st.add(x) { continue; } st.pts.push(x);
        let mut nx = vec![]; for &y in &c[i + 1..] { if st.add(y) { st.rem(y); if st.gp(y) && cross(v, (0, 0), y) != 0 { nx.push(y); } } }
        st.rec(&nx);
        nodes.fetch_add(st.nodes, Ordering::Relaxed);
        if !st.found.is_empty() { let mut o = out.lock().unwrap(); for f in st.found { o.push((q, f)); } }
    }); } });
    let mut o = out.into_inner().unwrap(); o.sort();
    // congruence classes under the automorphisms of the form and translations
    let mut cls = std::collections::BTreeSet::<Vec<P>>::new();
    for (_, f) in &o { let c = auts.iter().map(|g| {
        let mut t: Vec<P> = f.iter().map(|x| (g[0] * x.0 + g[1] * x.1, g[2] * x.0 + g[3] * x.1)).collect(); t.sort();
        let z = t[0]; t.iter().map(|x| sub(*x, z)).collect::<Vec<P>>() }).min().unwrap(); cls.insert(c); }
    println!("n={} classes={} form=(1,{},{}) M={}..{} vectors={} nodes={} found={}", n, cls.len(), l.t, l.m, m0, m1, vs.len(), nodes.load(Ordering::Relaxed), o.len());
    for (q, f) in o.iter().take(12) { println!("  M={} {:?}", q, f); }
}
