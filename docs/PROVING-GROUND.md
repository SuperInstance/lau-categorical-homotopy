# Proving ground — lau-categorical-homotopy 0.1.1

Measured numbers for the current release. Everything here is produced by one program:

```bash
cargo run --release --example proving_ground
```

**Device and build.** Linux 6.18.58.1-microsoft-standard-WSL2, x86_64, AMD Ryzen AI 9 HX 370, 24 logical CPUs; rustc 1.93.1; release profile; measured 2026-12-27.

## Deterministic results (cross-device)

Every checksum below is FNV-1a 64-bit over **integer** results only, so the values are identical on every device and in every build profile. These are the cross-device evidence; the timing below is not.

```text
circle   n=3..=64 : 62 cases, checksum dd13dcc57c72c21a
interval n=2..=64 : 63 cases, checksum 7b70450cb41a75e4
discrete k=0..=32 : 33 cases, checksum 6bcfafa7f9ad8129
space battery     : 158 cases, cumulative checksum 6bcfafa7f9ad8129
protocol battery  : 64 cases, checksum 2a1fc843541b257c
combined checksum : 0c42681549b395c3
total cases       : 222
```

What the battery covers:

* **62 circle spaces** (`n = 3..=64`): vertex count, edge count, component count, contractibility, Euler characteristic.
* **63 interval spaces** (`n = 2..=64`): the same five numbers.
* **33 discrete spaces** (`k = 0..=32`): vertex count, component count, contractibility, Euler characteristic.
* **64 protocols**: 32 linear protocols (`n = 1..=32` states, each `is_correct` and `deadlock_free`) and 32 protocols carrying a transition to a state that does not exist (each `is_correct`, and the missing target ignored).

## Single-run timing

```text
single-run timing : 1000 x (contractible + components) on 4096 vertices = 37.3 us per iteration (acc = 2000)
```

This is **one run** on the device named above, with one input size (4096 vertices), in the release profile. It is a rate for this machine and this input; it is not a cross-device claim and it is not a benchmark suite. The number of operations is fixed and deterministic (2000 calls: 1000 `contractible` and 1000 `connected_components` over a 4096-vertex path graph).

## Exhaustive checks that live in the test suite

The checksums above are a battery, not a proof. The exhaustive verifications are in `tests/textbook_invariants.rs`:

| Check | Domain | Test |
|---|---|---|
| graph laws (`chi = V - E`, components partition the vertices, contractible iff connected and acyclic) | all 1088 simple graphs on 4 and 5 vertices | `exhaustive_small_graph_properties` |
| `apply` is linear; a basis vector maps to a column | all 81 matrices of size 2x2 over {-1, 0, 1} x all 81 vector pairs | `exhaustive_small_matrix_rules` |
| identity type level `max(0, L - 1)`; truncation level `min(level, L)` | levels 0..=16 | `synthetic_identity_type_rule`, `synthetic_truncation_rule` |
| circle, interval and discrete families | n = 3..=256, n = 2..=256, k = 0..=64 | `circle_family_sweep`, `interval_family_sweep`, `discrete_family_sweep` |

## What is not measured

* No memory profile, no allocation count, no throughput on a real workload: this crate is a teaching-scale data model, and the only workload published is the battery above.
* No cross-device (x86_64 vs aarch64) run was performed in this environment; the cross-device claim rests on the checksums being computed from integer arithmetic only, which is a property of the program rather than a measurement of two machines.
* No proof of any theorem in the README beyond the tests named above.
