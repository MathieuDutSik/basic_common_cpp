// The reference values of the C++ port FoldHasher (src_basic/FoldHash.h)
// and of the rust_hash of the standard types (src_basic/RustHash.h): the
// hashes of foldhash::fast::FixedState::with_seed(seed) for values of every
// integer width, of byte strings of every length up to 300 (the short and
// the long paths), and of the containers whose C++ analogues RustHash.h
// writes as Rust does. One line per value:
//   <seed> <kind> <the value> <hash>
// read by Test_RustHash (src_basic). The values come from a fixed linear
// congruential sequence, so that the file is reproducible:
//   cargo run --offline --release > ../foldhash_reference.txt
// With the argument bench, the timings of the inputs of Bench_RustHash
// (src_number) instead:
//   cargo run --offline --release -- bench
use foldhash::fast::FixedState;
use std::collections::{BTreeMap, BTreeSet};
use std::hash::{BuildHasher, Hash, Hasher};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 ^ (self.0 >> 29)
    }
}

fn hash_of<T: Hash + ?Sized>(seed: u64, x: &T) -> u64 {
    let mut h = FixedState::with_seed(seed).build_hasher();
    x.hash(&mut h);
    h.finish()
}

fn hex(b: &[u8]) -> String {
    if b.is_empty() {
        return "-".to_string();
    }
    b.iter().map(|x| format!("{:02x}", x)).collect()
}

fn join<T: ToString>(v: &[T]) -> String {
    let mut s = v.len().to_string();
    for x in v {
        s.push(' ');
        s.push_str(&x.to_string());
    }
    s
}

fn time<F: FnMut()>(what: &str, n_op: usize, mut f: F) {
    let t = std::time::Instant::now();
    f();
    let ns = t.elapsed().as_nanos() as f64 / n_op as f64;
    println!("{}: {} ns/hash", what, ns);
}

fn bench() {
    let mut rng = Lcg(20261230);
    let mut sink: u64 = 0;
    for len in [8usize, 16, 32, 64, 256, 1024, 4096] {
        let n_op = (1usize << 26) / (len + 32);
        let mut buf: Vec<u8> = (0..len).map(|_| rng.next() as u8).collect();
        time(&format!("foldhash bytes {}", len), n_op, || {
            for i in 0..n_op {
                buf[0] = i as u8;
                let mut h = FixedState::with_seed(0).build_hasher();
                h.write(std::hint::black_box(&buf));
                sink = sink.wrapping_add(h.finish());
            }
        });
    }
    let n_u64 = 1usize << 26;
    time("foldhash u64", n_u64, || {
        for i in 0..n_u64 as u64 {
            sink = sink.wrapping_add(hash_of(0, &std::hint::black_box(i)));
        }
    });
    println!("sink={}", sink);
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("bench") {
        bench();
        return;
    }
    let seeds: [u64; 3] = [0, 42, 0xdeadbeef];
    for &seed in &seeds {
        let mut rng = Lcg(seed ^ 0x1234567);
        macro_rules! int_case {
            ($t:ty, $name:expr) => {
                let mut vals: Vec<$t> = vec![0 as $t, 1 as $t, <$t>::MAX, <$t>::MIN];
                for _ in 0..8 {
                    vals.push(rng.next() as $t);
                }
                for v in vals {
                    println!("{} {} {} {}", seed, $name, v, hash_of(seed, &v));
                }
            };
        }
        int_case!(u8, "u8");
        int_case!(u16, "u16");
        int_case!(u32, "u32");
        int_case!(u64, "u64");
        int_case!(i8, "i8");
        int_case!(i16, "i16");
        int_case!(i32, "i32");
        int_case!(i64, "i64");
        int_case!(usize, "usize");
        int_case!(isize, "isize");
        let mut v128: Vec<u128> = vec![0, 1, u128::MAX];
        for _ in 0..8 {
            v128.push(((rng.next() as u128) << 64) | rng.next() as u128);
        }
        for v in &v128 {
            println!("{} u128 {} {}", seed, v, hash_of(seed, v));
            let w = *v as i128;
            println!("{} i128 {} {}", seed, w, hash_of(seed, &w));
        }
        for b in [false, true] {
            println!("{} bool {} {}", seed, b as u8, hash_of(seed, &b));
        }
        // the bytes written by Hasher::write, and the strings
        for len in 0..=300usize {
            let bytes: Vec<u8> = (0..len).map(|_| rng.next() as u8).collect();
            let mut h = FixedState::with_seed(seed).build_hasher();
            h.write(&bytes);
            println!("{} bytes {} {}", seed, hex(&bytes), h.finish());
            let s: String = (0..len).map(|_| (b'a' + (rng.next() % 26) as u8) as char).collect();
            println!("{} str {} {}", seed, hex(s.as_bytes()), hash_of(seed, s.as_str()));
        }
        for len in [0usize, 1, 2, 3, 5, 8, 17, 40, 100] {
            let v8: Vec<u8> = (0..len).map(|_| rng.next() as u8).collect();
            println!("{} vec_u8 {} {}", seed, join(&v8), hash_of(seed, &v8));
            let v32: Vec<u32> = (0..len).map(|_| rng.next() as u32).collect();
            println!("{} vec_u32 {} {}", seed, join(&v32), hash_of(seed, &v32));
            let v64: Vec<i64> = (0..len).map(|_| rng.next() as i64).collect();
            println!("{} vec_i64 {} {}", seed, join(&v64), hash_of(seed, &v64));
            let vb: Vec<bool> = (0..len).map(|_| rng.next() % 2 == 1).collect();
            let vb_u8: Vec<u8> = vb.iter().map(|&b| b as u8).collect();
            println!("{} vec_bool {} {}", seed, join(&vb_u8), hash_of(seed, &vb));
            let vs: Vec<String> = (0..len.min(6))
                .map(|i| (0..i).map(|_| (b'a' + (rng.next() % 26) as u8) as char).collect())
                .collect();
            let vs_hex: Vec<String> = vs.iter().map(|s| hex(s.as_bytes())).collect();
            println!("{} vec_str {} {}", seed, join(&vs_hex), hash_of(seed, &vs));
            let vv: Vec<Vec<u32>> = (0..len.min(5))
                .map(|i| (0..i).map(|_| rng.next() as u32).collect())
                .collect();
            let mut line = vv.len().to_string();
            for w in &vv {
                line.push(' ');
                line.push_str(&join(w));
            }
            println!("{} vec_vec_u32 {} {}", seed, line, hash_of(seed, &vv));
        }
        for _ in 0..6 {
            let a = rng.next() as u16;
            let b = rng.next() as u16;
            let c = rng.next() as u16;
            let arr = [a, b, c];
            println!("{} array_u16_3 {} {} {} {}", seed, a, b, c, hash_of(seed, &arr));
            // the widths interleaved, so that the sponge overflows
            let t = (
                rng.next() as u8,
                rng.next() as u16,
                rng.next() as u32,
                rng.next() as u64,
                rng.next() as u8,
                ((rng.next() as u128) << 64) | rng.next() as u128,
                rng.next() as i32,
                rng.next() as u64,
            );
            println!(
                "{} tuple_mix {} {} {} {} {} {} {} {} {}",
                seed, t.0, t.1, t.2, t.3, t.4, t.5, t.6, t.7,
                hash_of(seed, &t)
            );
            let s: String = (0..(rng.next() % 20)).map(|_| (b'a' + (rng.next() % 26) as u8) as char).collect();
            let p = (rng.next() as u32, s.clone(), rng.next() as i64);
            println!("{} tuple_u32_str_i64 {} {} {} {}", seed, p.0, hex(s.as_bytes()), p.2, hash_of(seed, &p));
            let o1: Option<u64> = None;
            let o2: Option<u64> = Some(rng.next());
            println!("{} option_u64 none {}", seed, hash_of(seed, &o1));
            println!("{} option_u64 {} {}", seed, o2.unwrap(), hash_of(seed, &o2));
            let n = (rng.next() % 7) as usize;
            let m: BTreeMap<u32, i64> = (0..n).map(|_| (rng.next() as u32, rng.next() as i64)).collect();
            let mut line = m.len().to_string();
            for (k, v) in &m {
                line.push_str(&format!(" {} {}", k, v));
            }
            println!("{} map_u32_i64 {} {}", seed, line, hash_of(seed, &m));
            let st: BTreeSet<u64> = (0..n).map(|_| rng.next()).collect();
            let sv: Vec<u64> = st.iter().cloned().collect();
            println!("{} set_u64 {} {}", seed, join(&sv), hash_of(seed, &st));
        }
    }
}
