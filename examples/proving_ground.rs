//! Proving ground for `lau-categorical-homotopy`.
//!
//! Run with: `cargo run --release --example proving_ground`.
//!
//! The battery is deterministic. Every checksum is computed with integer
//! arithmetic only, so the numbers are identical on every device and in every
//! build profile. The timing line is a single run on the machine that
//! produced it and is labelled as such.

use std::time::Instant;

use lau_categorical_homotopy::{AgentProtocol, SyntheticType, TopologicalSpace, Transition};

const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// Feed one `u64` into an FNV-1a 64-bit hash.
fn feed(hash: &mut u64, value: u64) {
    *hash ^= value;
    *hash = hash.wrapping_mul(FNV_PRIME);
}

/// FNV-1a 64-bit over a byte slice.
fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut hash = FNV_OFFSET;
    for &b in bytes {
        feed(&mut hash, b as u64);
    }
    hash
}

/// Battery over the three space families the crate ships.
fn space_battery() -> (u64, u64) {
    let mut hash = FNV_OFFSET;
    let mut cases = 0u64;

    for n in 3..=64u64 {
        let s = TopologicalSpace::circle(n as usize);
        feed(&mut hash, s.points.len() as u64);
        feed(
            &mut hash,
            s.adjacency.iter().map(|a| a.len() as u64).sum::<u64>(),
        );
        feed(&mut hash, s.connected_components().len() as u64);
        feed(&mut hash, s.contractible() as u64);
        feed(&mut hash, s.euler_characteristic() as u64);
        cases += 1;
    }
    let circle_hash = hash;

    for n in 2..=64u64 {
        let s = TopologicalSpace::interval(n as usize);
        feed(&mut hash, s.points.len() as u64);
        feed(
            &mut hash,
            s.adjacency.iter().map(|a| a.len() as u64).sum::<u64>(),
        );
        feed(&mut hash, s.connected_components().len() as u64);
        feed(&mut hash, s.contractible() as u64);
        feed(&mut hash, s.euler_characteristic() as u64);
        cases += 1;
    }
    let interval_hash = hash;

    for k in 0..=32u64 {
        let s = TopologicalSpace::discrete((0..k).map(|i| i as f64).collect());
        feed(&mut hash, s.points.len() as u64);
        feed(&mut hash, s.connected_components().len() as u64);
        feed(&mut hash, s.contractible() as u64);
        feed(&mut hash, s.euler_characteristic() as u64);
        cases += 1;
    }
    let discrete_hash = hash;

    println!("circle   n=3..=64 : 62 cases, checksum {circle_hash:016x}");
    println!("interval n=2..=64 : 63 cases, checksum {interval_hash:016x}");
    println!("discrete k=0..=32 : 33 cases, checksum {discrete_hash:016x}");
    println!("space battery     : {cases} cases, cumulative checksum {discrete_hash:016x}");

    (discrete_hash, cases)
}

/// Battery over linear and branching protocols.
fn protocol_battery() -> (u64, u64) {
    let mut hash = FNV_OFFSET;
    let mut cases = 0u64;

    for n in 1..=32u64 {
        let mut p = AgentProtocol::new("linear", SyntheticType::set());
        let mut prev = p.add_state("s0");
        for i in 1..n {
            let next = p.add_state(&format!("s{i}"));
            p.add_transition(Transition::new(prev, next, "step"));
            prev = next;
        }
        feed(&mut hash, p.is_correct() as u64);
        feed(&mut hash, p.deadlock_free() as u64);
        feed(&mut hash, p.states.len() as u64);
        cases += 1;
    }
    for n in 1..=32u64 {
        let mut p = AgentProtocol::new("broken", SyntheticType::set());
        for i in 0..n {
            p.add_state(&format!("s{i}"));
        }
        // A transition that names a state which does not exist.
        p.add_transition(Transition::new(0, n as usize + 5, "bogus"));
        feed(&mut hash, p.is_correct() as u64);
        feed(&mut hash, p.deadlock_free() as u64);
        cases += 1;
    }

    println!("protocol battery  : {cases} cases, checksum {hash:016x}");
    (hash, cases)
}

/// A single-run rate measurement on a path graph.
fn timing() {
    let big = TopologicalSpace::interval(4096);
    let reps = 1000u32;
    let start = Instant::now();
    let mut acc = 0u64;
    for _ in 0..reps {
        acc += big.contractible() as u64;
        acc += big.connected_components().len() as u64;
    }
    let elapsed = start.elapsed();
    let per_call = elapsed.as_secs_f64() * 1e6 / f64::from(reps);
    println!(
        "single-run timing : {reps} x (contractible + components) on 4096 vertices          = {:.1} us per iteration (acc = {acc})",
        per_call
    );
}

fn main() {
    println!("lau-categorical-homotopy proving ground");
    println!(
        "=======================================
"
    );
    let (space_hash, space_cases) = space_battery();
    let (proto_hash, proto_cases) = protocol_battery();
    timing();
    println!();
    println!(
        "combined checksum : {:016x}",
        fnv1a64(&[space_hash.to_le_bytes(), proto_hash.to_le_bytes()].concat())
    );
    println!("total cases       : {}", space_cases + proto_cases);
}
