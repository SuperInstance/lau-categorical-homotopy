//! Contract example for `lau-categorical-homotopy`.
//!
//! The same statements appear in `CONTRACT.md`. `cargo test` compiles this
//! file, so the contract cannot drift from the code.

use lau_categorical_homotopy::{AgentProtocol, SyntheticType, Transition};

fn main() {
    let mut p = AgentProtocol::new("handshake", SyntheticType::contractible());
    let open = p.add_state("open");
    let closed = p.add_state("closed");
    p.add_transition(Transition::new(open, closed, "close"));
    assert!(p.is_correct() && p.deadlock_free());
    println!("{}: {} states", p.name, p.states.len());
}
