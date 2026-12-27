# Contract — lau-categorical-homotopy 0.1.1

Everything a caller needs to decide whether to use this crate, on one screen.

## 1. Example

Copy-paste. These statements are the body of `examples/contract_example.rs`, verbatim, so `cargo test` proves they compile.

```rust
use lau_categorical_homotopy::{AgentProtocol, SyntheticType, Transition};

let mut p = AgentProtocol::new("handshake", SyntheticType::contractible());
let open = p.add_state("open");
let closed = p.add_state("closed");
p.add_transition(Transition::new(open, closed, "close"));
assert!(p.is_correct() && p.deadlock_free());
```

## 2. Public signatures

```text
pub const EPSILON: f64 = 1e-9;

pub struct TopologicalSpace { pub points: Vec<f64>, pub adjacency: Vec<Vec<usize>> }
impl TopologicalSpace {
    pub fn new(points: Vec<f64>, adjacency: Vec<Vec<usize>>) -> Self
    pub fn discrete(points: Vec<f64>) -> Self
    pub fn circle(n: usize) -> Self
    pub fn interval(n: usize) -> Self
    pub fn connected_components(&self) -> Vec<Vec<usize>>
    pub fn contractible(&self) -> bool
    pub fn euler_characteristic(&self) -> i32
    pub fn dimension(&self) -> usize
    pub fn nearest(&self, x: f64) -> usize
    pub fn try_nearest(&self, x: f64) -> Option<usize>
}

pub struct Path { pub points: Vec<f64> }
impl Path {
    pub fn new(points: Vec<f64>) -> Self
    pub fn constant(x: f64, n: usize) -> Self
    pub fn start(&self) -> f64
    pub fn end(&self) -> f64
    pub fn evaluate(&self, t: f64) -> f64
    pub fn concat(&self, other: &Path) -> Option<Path>
    pub fn reverse(&self) -> Path
    pub fn reparametrize(&self, n: usize) -> Path
    pub fn length(&self) -> f64
}

pub struct Homotopy { pub from_path: Path, pub to_path: Path, pub steps: usize }
impl Homotopy {
    pub fn new(from: Path, to: Path, steps: usize) -> Self
    pub fn intermediate(&self, t: f64) -> Path
    pub fn is_valid(&self) -> bool
    pub fn endpoint_preserving(&self) -> bool
    pub fn relative(&self, subspace: &[f64]) -> bool
}

pub struct FundamentalGroupoid { pub space: TopologicalSpace, pub base_points: Vec<usize> }
impl FundamentalGroupoid {
    pub fn new(space: TopologicalSpace, base_points: Vec<usize>) -> Self
    pub fn homotopy_class(&self, path: &Path) -> usize
    pub fn compose(&self, class_a: usize, class_b: usize) -> Option<usize>
    pub fn inverse(&self, class: usize) -> usize
    pub fn is_invertible(&self, _class: usize) -> bool
    pub fn fundamental_group(&self, base_point: usize) -> Vec<usize>
    pub fn is_simply_connected(&self) -> bool
}

pub struct HigherHomotopy { pub h1: Homotopy, pub h2: Homotopy }
impl HigherHomotopy {
    pub fn new(h1: Homotopy, h2: Homotopy) -> Self
    pub fn is_valid(&self) -> bool
    pub fn intermediate(&self, s: f64, t: f64) -> f64
}

pub struct HomotopyGroup {
    pub dimension: usize,
    pub space: TopologicalSpace,
    pub base_point: usize,
    pub elements: Vec<Vec<f64>>,
}
impl HomotopyGroup {
    pub fn new(dimension: usize, space: TopologicalSpace, base_point: usize) -> Self
    pub fn group_operation(&self, a: &[f64], b: &[f64]) -> Vec<f64>
    pub fn try_group_operation(&self, a: &[f64], b: &[f64]) -> Option<Vec<f64>>
    pub fn identity(&self) -> Vec<f64>
    pub fn inverse(&self, element: &[f64]) -> Vec<f64>
    pub fn order(&self) -> usize
}

pub struct AbelianGroup { pub rank: usize, pub torsion: Vec<usize> }
impl AbelianGroup {
    pub fn new(rank: usize, torsion: Vec<usize>) -> Self
    pub fn trivial() -> Self
    pub fn z() -> Self
    pub fn zn(n: usize) -> Self
    pub fn order(&self) -> Option<usize>
    pub fn is_trivial(&self) -> bool
    pub fn direct_sum(&self, other: &AbelianGroup) -> AbelianGroup
}

pub struct SparseMatrix {
    pub rows: usize,
    pub cols: usize,
    pub entries: Vec<(usize, usize, i64)>,
}
impl SparseMatrix {
    pub fn zero(rows: usize, cols: usize) -> Self
    pub fn identity(n: usize) -> Self
    pub fn apply(&self, v: &[i64]) -> Vec<i64>
    pub fn image(&self) -> Vec<Vec<i64>>
    pub fn kernel(&self) -> Vec<Vec<i64>>
}

pub struct ExactSequence { pub groups: Vec<AbelianGroup>, pub maps: Vec<SparseMatrix> }
impl ExactSequence {
    pub fn new(groups: Vec<AbelianGroup>, maps: Vec<SparseMatrix>) -> Self
    pub fn is_exact(&self) -> bool
    pub fn compute_homology(&self) -> Vec<usize>
}

pub struct Fibration {
    pub total_space: TopologicalSpace,
    pub base_space: TopologicalSpace,
    pub fiber: TopologicalSpace,
}
impl Fibration {
    pub fn new(total: TopologicalSpace, base: TopologicalSpace, fiber: TopologicalSpace, projection_map: Vec<usize>) -> Self
    pub fn projection(&self, point: usize) -> usize
    pub fn fiber_over(&self, base_point: usize) -> Vec<usize>
    pub fn exact_sequence(&self) -> ExactSequence
    pub fn is_fiber_bundle(&self) -> bool
    pub fn serre_fibration(&self) -> bool
}

pub enum TypeKind {
    Contractible,
    Proposition,
    Set,
    Groupoid,
    HigherGroupoid(usize),
}

pub struct SyntheticType { pub kind: TypeKind }
impl SyntheticType {
    pub fn new(kind: TypeKind) -> Self
    pub fn contractible() -> Self
    pub fn proposition() -> Self
    pub fn set() -> Self
    pub fn groupoid() -> Self
    pub fn higher(n: usize) -> Self
    pub fn h_level(&self) -> usize
    pub fn identity_type(&self) -> SyntheticType
    pub fn is_prop(&self) -> bool
    pub fn is_set(&self) -> bool
    pub fn is_groupoid(&self) -> bool
    pub fn truncation(&self, level: usize) -> SyntheticType
}

pub struct Transition {
    pub from_state: usize,
    pub to_state: usize,
    pub label: String,
    pub condition: Option<String>,
}
impl Transition {
    pub fn new(from: usize, to: usize, label: &str) -> Self
    pub fn with_condition(from: usize, to: usize, label: &str, cond: &str) -> Self
}

pub struct AgentProtocol {
    pub name: String,
    pub path_type: SyntheticType,
    pub states: Vec<String>,
    pub transitions: Vec<Transition>,
    pub verification_paths: Vec<Path>,
}
impl AgentProtocol {
    pub fn new(name: &str, path_type: SyntheticType) -> Self
    pub fn add_state(&mut self, name: &str) -> usize
    pub fn add_transition(&mut self, t: Transition)
    pub fn is_correct(&self) -> bool
    pub fn deadlock_free(&self) -> bool
}
```

## 3. Refusals and errors

**There is no error enum in this crate.** No public function returns `Result`, and none panics on caller-supplied data. The refusals are expressed as `Option`, and the operations that cannot fail return `bool`, `usize` or a vector.

| Operation | Refusal / failure behaviour | Trigger |
|---|---|---|
| `Path::concat` | `None` | the two ends differ by `EPSILON` or more (the comparison is strict) |
| `TopologicalSpace::try_nearest` | `None` | `x` is `NaN`, the space has no vertices, or every coordinate is `NaN` |
| `TopologicalSpace::nearest` | returns `0` | the same cases as `try_nearest` |
| `FundamentalGroupoid::compose` | `None` | a class id is not in the class table, or the two classes are not composable |
| `FundamentalGroupoid::inverse` | returns the input | the class id is not in the class table |
| `HomotopyGroup::try_group_operation` | `None` | the two representatives have different lengths |
| `HomotopyGroup::group_operation` | returns `a` unchanged | the two representatives have different lengths |
| `AbelianGroup::order` | `None` | the free rank is positive, a cyclic summand has order `0`, or the product overflows `usize` |

Silently tolerated input, rather than refused:

* adjacency rows that are missing or name vertices that do not exist (ignored by the graph queries);
* matrix entries whose row index is at least `rows` or whose column index is at least `cols` (ignored by `apply`, `image`, `kernel`);
* transitions that name a state index outside `0..states.len()` (ignored by `is_correct`);
* integer overflow in `SparseMatrix::apply` (the result saturates at the `i64` bounds, so a debug build and a release build agree).

## 4. Invariants guaranteed

Only what the tests in `tests/textbook_invariants.rs` pin. Each line names its test.

* `circle(n)` has `n` vertices, `n` edges, one component, `chi = 0`, and is not contractible — `circle_family_sweep` (n = 3..=256).
* `interval(n)` has `n` vertices, `n - 1` edges, one component, `chi = 1`, and is contractible — `interval_family_sweep` (n = 2..=256).
* `discrete(k)` has `k` components, `chi = k`, and is contractible exactly when `k == 1` — `discrete_family_sweep` (k = 0..=64).
* `chi = V - E` for a symmetric adjacency list; a space is contractible exactly when it is connected and acyclic — `exhaustive_small_graph_properties` (all 1088 simple graphs on 4 and 5 vertices).
* Malformed adjacency is ignored, and a self-loop is a cycle — `malformed_adjacency_is_ignored`.
* `nearest` never panics — `nearest_never_panics`.
* `concat` succeeds exactly when the ends agree within `EPSILON`, and drops the duplicated junction point — `path_concatenation_rules`.
* `evaluate` interpolates linearly and clamps; `length` is the sum of the absolute differences; `reparametrize` keeps the endpoints — `path_evaluation_rules`, `path_length_rule`, `path_reparametrization_rule`.
* `intermediate(0)` is the resampled `from_path` and `intermediate(1)` the resampled `to_path` — `homotopy_intermediate_endpoints`.
* `is_valid` is exactly "the two paths agree at both ends" — `homotopy_validity_rule`.
* `relative(S)` holds exactly when the homotopy is valid and no sample of `from_path` in `S` moves — `homotopy_relative_detects_a_moved_point`.
* The class table holds one class per ordered pair of base points; `fundamental_group` returns one id for a base point of the table — `groupoid_class_table_rule`.
* `is_simply_connected()` equals `space.contractible()` — `groupoid_simple_connectedness_rule`.
* Composition is associative on the class table and `inverse` is an involution — `groupoid_composition_is_associative`, `groupoid_inverse_is_an_involution`.
* `pi_0` has one element per component and every `pi_n` with `n >= 1` has one element — `homotopy_group_order_rule`.
* The identity type has h-level `max(0, L - 1)` and the `level`-truncation has h-level `min(level, L)` — `synthetic_identity_type_rule`, `synthetic_truncation_rule` (levels 0..=16).
* The order of `Z^r + torsion` is the product of the summand orders, and `None` when the group is infinite — `abelian_group_order_rule`, `abelian_group_direct_sum_rule`.
* `apply` is linear and `apply` of a basis vector is a column — `exhaustive_small_matrix_rules` (all 81 matrices of size 2x2 over {-1, 0, 1}, all 81 vector pairs).
* A chain is exact exactly when the consecutive compositions vanish — `exact_sequence_exactness_rule`.
* A map is a fibre bundle exactly when the fibres have equal size; the generated sequence has four groups and three zero maps and is always exact — `fibration_bundle_rule`, `fibration_sequence_rule`.
* `is_correct()` equals "every state is reachable from the first state" — `protocol_reachability_rule`.
* A transition to a state that does not exist is ignored — `protocol_ignores_transitions_to_missing_states`.
* A contractible path type answers `deadlock_free()` without looking at the graph — `protocol_deadlock_rules`.

**Not guaranteed:** that `pi_1(S^1)` is the integers (it is not computed), that the winding offset separates paths with different crossing counts (it does not), that `compute_homology` returns homology dimensions, and that `is_correct` checks uniqueness of paths (it checks reachability).

## 5. When NOT to use

* **Homology, cohomology, Mayer-Vietoris, CW complexes:** use [`lau-algebraic-topology`](https://crates.io/crates/lau-algebraic-topology) (0.1.1). This crate does not compute the homology of a space; its `compute_homology` counts basis vectors of a chain you supply.
* **Functors, natural transformations, limits, Yoneda, category laws:** use [`lau-category-theory`](https://crates.io/crates/lau-category-theory) (0.2.2). This crate has one groupoid and no morphisms beyond its path classes.
* **Simplicial complexes of dimension two or more:** use [`simplicial_topology`](https://crates.io/crates/simplicial_topology) (0.1.2). A space here is strictly one-dimensional.
* **Persistent homology and topological data analysis:** use [`tda-rs`](https://crates.io/crates/tda-rs) (0.2.1).
* **A machine-checked proof:** use no crate in this family. This crate has no kernel, no terms and no dependent types; the h-levels it stores are labels.
