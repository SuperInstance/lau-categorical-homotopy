# lau-categorical-homotopy

Finite 1-complexes, polyline paths and linear homotopies, with the algebraic scaffolding that usually sits beside them: a teaching-scale model of homotopy type theory in which every invariant is computed rather than asserted.

[![crates.io](https://img.shields.io/crates/v/lau-categorical-homotopy.svg)](https://crates.io/crates/lau-categorical-homotopy)
[![docs.rs](https://docs.rs/lau-categorical-homotopy/badge.svg)](https://docs.rs/lau-categorical-homotopy)
[![license](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/SuperInstance/lau-categorical-homotopy/blob/master/LICENSE)

## Why it exists

**The question it asks.** *Given a finite graph of states, which of its paths are the same path, and what does the answer say about the protocol?* A protocol in which two different runs take "the same" route is a protocol whose behaviour cannot be argued about. This crate computes path classes for a finite graph, says exactly which of its claims about paths are true, and refuses the claims it cannot support.

It exists because the usual way to talk about homotopy in code is to assert it in prose. The 0.1.0 README of this crate claimed that the fundamental group of the circle is the integers; the code never computed an infinite group, and it cannot. Version 0.1.1 replaces that claim with the one the code supports, and pins it with tests.

### What it is not

* **Not a proof assistant.** There is no kernel, no dependent types, no identity types as data, no elaboration and no proof terms. The h-levels stored in `SyntheticType` are labels, not propositions.
* **Not a general category-theory library.** There is one groupoid — the path classes of one graph — with one composition table. No functors, no natural transformations, no limits, no Yoneda.
* **Not algebraic topology.** The crate does not compute the homology, cohomology or homotopy groups of a space. `ExactSequence::compute_homology` counts basis vectors and non-zero columns of a chain that *you* supply; it is not a homology group, and the README says so.
* **Not a general graph library.** The graph algorithms here are the three that the homotopy model needs: components, cycle detection, and nearest vertex.
* **Not a numeric topology library.** Coordinates are `f64` samples of a polyline; there is no mesh, no boundary element method, no persistence.

When one of the neighbouring crates does the job better, this README says which one, under [Not this? Look next](#not-this-look-next).

### Prior art, checked on 2026-12-27

The crates.io search API was queried on 2026-12-27 for `homotopy` (20 results returned), `categorical homotopy` (2), `algebraic topology` (15), `category theory` (15), `homotopy type theory` (7) and `simplicial complex` (15). The following crate names were then fetched individually from the registry API, with the version shown as published on that date:

| Crate | Version | Why it is close |
|---|---|---|
| `lau-categorical-homotopy` | 0.1.0 | this crate |
| `simplicial_topology` | 0.1.2 | "Represent, manipulate, combine and perform computations on simplicial complexes" |
| `lau-algebraic-topology` | 0.1.1 | simplicial/singular homology, cohomology, Mayer-Vietoris, Poincare duality, homotopy groups, CW complexes |
| `lau-category-theory` | 0.2.2 | finite categories as lookup tables with law checks |
| `lau-dg-algebra` | 0.2.1 | finite-dimensional graded algebras as matrices, cohomology by rank |
| `lau-derived-topos` | 0.1.0 | elementary topos theory, chain-complex homology |
| `cohomology-ring` | 0.1.0 | cup product, Bockstein, Steenrod squares |
| `lau-categorical-mechanics` | 0.1.0 | categorical foundations for mechanics |
| `tda-rs` | 0.2.1 | persistent homology, Mapper algorithm |
| `charred-path` | 0.1.1 | a Bevy plugin tracking homotopy data of moving objects |
| `piston3d-construct` | 0.2.0 | higher-order functional programming with homotopy maps for 3D geometry |
| `hooo` | 0.14.0 | propositional logic with exponentials |

No crate found in those searches is a Rust library that computes paths, homotopies and path classes over finite 1-complexes and then uses the result to check agent protocols. The mathematical prior art is the literature listed under [References](#references); the code is a teaching model of it, not an implementation of it.

The registry also reports that **no crate on crates.io depends on this one** (the reverse-dependency list for `lau-categorical-homotopy` was empty on 2026-12-27), and that this crate had 26 downloads and one published version at that date.

## The mathematics

### Notation and conventions

| Symbol | Meaning |
|---|---|
| `n`, `k`, `B` | number of vertices, number of path samples, number of base points |
| `V`, `E` | vertex count and edge count of a 1-complex |
| `epsilon` | `EPSILON = 1e-9`, the absolute tolerance for coordinate equality |
| `t`, `s` | deformation parameter and 2-homotopy parameter, both in `[0, 1]` |
| `chi` | Euler characteristic of a 1-complex |
| `pi_0`, `pi_1`, `pi_n` | components, fundamental group, higher homotopy groups |
| `Z^r` | the free abelian group of rank `r` |

Rules that hold everywhere in the crate:

* **Coordinates are `f64`.** Equality of coordinates means `|a - b| < epsilon`, strictly.
* **Vertices are numbered `0..n-1`.** The adjacency list is symmetric for every space the crate builds; a hand-built space may be asymmetric, and then the Euler characteristic is the halved adjacency sum, not `V - E`.
* **Paths are sample lists.** A path with `k` samples is the piecewise-linear map that walks the segments between consecutive samples; sample `i` sits at parameter `i / (k - 1)`.
* **Deformations are straight lines.** `Homotopy::intermediate(t)` is the pointwise blend of the two endpoint paths after both are resampled to `steps` points.
* **Clamps, not errors.** `circle(n)` clamps `n` to at least 3, `interval(n)` to at least 2, `constant(x, n)` to at least 2, `Homotopy::new(.., steps)` to at least 2, and `Path::evaluate(t)` clamps `t` into `[0, 1]`.
* **Empty input.** The empty space has no components and is not contractible; the empty path starts and ends at `0.0` and evaluates to `0.0`; `discrete(k)` is contractible exactly when `k == 1`.
* **No panic on caller input.** No public function of this crate panics on a value the caller supplied. Where an operation can fail it returns `Option`; where it can be wrong the docstring says so.

### Definitions

**D1 (1-complex).** A space `X` is a finite set of vertices `0..n-1` with coordinates `p_i` in `R` and a symmetric adjacency relation. Edges are the pairs `{i, j}` with `j` in `adjacency[i]`.

**D2 (path).** A path `gamma` is a finite list of coordinates `(x_0, ..., x_{k-1})`, the piecewise-linear map with `gamma(i / (k - 1)) = x_i`. Its length is `L(gamma) = sum |x_{i+1} - x_i|`.

**D3 (homotopy).** A homotopy between `gamma` and `gamma'` is the family `H(t) = (1 - t) * gamma_hat(t) + t * gamma_hat'(t)`, where the hats are the two paths resampled to `steps` points. It is *valid* when `gamma` and `gamma'` agree at both ends within `epsilon`; it is *relative to a subspace `S`* when it is valid and no sample of `gamma` that lies in `S` is moved.

**D4 (path class).** A path class is an integer id. The class table of a `FundamentalGroupoid` holds one id per ordered pair of base points. `homotopy_class(path)` returns the id of the pair of vertices nearest to the two ends of the path, offset in a non-contractible space by the winding heuristic described under [Heuristics](#heuristics).

**D5 (h-level).** A type has an h-level: 0 contractible, 1 proposition, 2 set, 3 groupoid, and any `n >= 4` for a higher groupoid. The predicates `is_prop`, `is_set` and `is_groupoid` are cumulative: they ask "h-level at most 1, 2, 3".

### Theorems and invariants

Each statement below is verified by a test in `tests/textbook_invariants.rs`. The label says how.

**T1 (circle family).** For every `n >= 3`, `circle(n)` has `n` vertices, `n` edges, one connected component, `chi = 0`, dimension 1, and is not contractible.
*Verified:* by construction, and by a sweep over `n = 3..=256`.

**T2 (interval family).** For every `n >= 2`, `interval(n)` has `n` vertices, `n - 1` edges, one connected component, `chi = 1`, dimension 1, and is contractible.
*Verified:* by construction, and by a sweep over `n = 2..=256`.

**T3 (discrete family).** `discrete(k)` has `k` components, `chi = k`, dimension 0, and is contractible exactly when `k == 1`.
*Verified:* by a sweep over `k = 0..=64`.

**T4 (graph laws).** For a symmetric adjacency list, `chi = V - E`. The connected components partition the vertex set. A space is contractible exactly when it is connected and its cycle rank `E - V + C` is zero.
*Verified:* **exhaustively**, over all `64 + 1024 = 1088` simple graphs on 4 and 5 vertices.

**T5 (hostile adjacency).** A space whose adjacency list is shorter than its point list, or whose entries name vertices that do not exist, is handled without a panic: the missing rows and the out-of-range indices are ignored. A self-loop is a cycle, so a single vertex with a self-loop is not contractible.
*Verified:* by regression tests, one per shape.

**T6 (nearest vertex).** `nearest(x)` never panics. It returns the index of the closest vertex, ties broken by the lowest index; vertices at a non-finite distance from `x` are skipped, so `x = NaN` or `x = infinity` yields `0` from `nearest` and `None` from `try_nearest`.
*Verified:* by regression tests at `NaN`, `infinity`, an empty space, and a space holding a `NaN` coordinate.

**T7 (path laws).** `concat` succeeds exactly when the two ends agree within `epsilon` (the comparison is strict: a gap of exactly `epsilon` is refused), and the result drops the duplicated junction point, so it has `k + m - 1` samples when the second path has at least two. `evaluate` interpolates linearly and clamps its parameter. `length` is the sum of the absolute sample differences. `reparametrize(n)` keeps the endpoints.
*Verified:* by regression tests, including the exact-`epsilon` boundary.

**T8 (homotopy laws).** `intermediate(0)` is the resampled `from_path` and `intermediate(1)` the resampled `to_path`, exactly (the blend coefficients are 1 and 0). `is_valid` is exactly "the two paths agree at both ends". `relative(S)` holds exactly when the homotopy is valid and every sample of `from_path` that lies in `S` is still there in `to_path`.
*Verified:* by regression tests. The 0.1.0 implementation of `relative` ignored `S` entirely and answered `true` for every valid homotopy; the moved-interior-point case is now pinned by a regression test.

**T9 (groupoid laws).** The class table holds exactly one class per ordered pair of base points, so `fundamental_group(base)` returns one id for a base point of the table and none otherwise. `compose(a, b)` returns the class of the composed pair when the two classes are composable and both are in the table, and `None` otherwise. Composition is associative on the table, and `inverse` is an involution. `is_simply_connected()` is exactly `space.contractible()`.
*Verified:* the associativity and involution statements by an exhaustive check over every ordered triple and every ordered pair of a 4-element base set; the simple-connectedness statement by the 1088-graph enumeration of T4.

**T10 (h-level laws).** The identity type of a type of h-level `L` has h-level `max(0, L - 1)`. The `level`-truncation of a type of h-level `L` has h-level `min(level, L)`. The three predicates are cumulative.
*Verified:* **exhaustively** over the levels `0..=16`.

**T11 (abelian-group laws).** The order of `Z^r + Z/t_1 + ... + Z/t_s` is the product `t_1 * ... * t_s` when `r = 0` and every `t_i` is positive, and `None` otherwise: `None` when `r > 0`, when some `t_i = 0` (because `Z/0 = Z` is infinite), or when the product overflows `usize`. The direct sum adds the ranks, concatenates the summands, and multiplies the orders.
*Verified:* by a sweep over `rank = 0..=3` and six torsion profiles, and over all 25 pairs of a five-group test set. The `Z/0` case is a regression test: the 0.1.0 code reported the order of `Z/0` as `0`.

**T12 (matrix laws).** `apply(v)` is linear in `v`, and `apply` of the `c`-th basis vector is the `c`-th column of the matrix. `image()` lists the non-zero columns, and `kernel()` lists the standard basis vectors that lie in the kernel.
*Verified:* **exhaustively** over all `81` matrices of size 2x2 with entries in `{-1, 0, 1}`, against all `81` pairs of vectors with entries in `{-1, 0, 1}`.

**T13 (exactness).** A chain is exact exactly when the consecutive compositions vanish; the test is made on the standard basis of the domain of the later map, which suffices because the composition is linear.
*Verified:* by regression tests for an exact chain, a non-exact chain (`id . id != 0`), and a chain whose group count does not match its map count.

**T14 (fibrations).** A map is a fibre bundle exactly when every base vertex has a fibre of the same size. The sequence built by `Fibration::exact_sequence` has four groups and three zero maps, and is therefore always exact.
*Verified:* by regression tests for a bundle, a non-bundle, and the generated sequence.

**T15 (protocols).** `is_correct()` is exactly "every state is reachable from the first state"; a transition naming a state that does not exist is ignored. `deadlock_free()` answers `true` without inspecting the graph when the path type is contractible; otherwise it asks that every state except the last has an outgoing transition.
*Verified:* the reachability statement against an independent depth-first computation over all 1088 graphs of T4; the rest by regression tests.

### Heuristics

One rule in this crate is a heuristic, and is labelled as one everywhere it appears.

**The winding offset.** When the space is not contractible, `homotopy_class` adds `|w| * max(1, B)` to the id of the nearest endpoint pair, where `w` is the signed number of crossings of the coordinate `0.5` by the polyline. For a polyline between two fixed ends, the net count of crossings is `0` when the two ends lie on the same side of `0.5` and `+1` or `-1` when they lie on different sides: the count is therefore an indicator of "this path crosses `0.5`", not a winding number, and the absolute value discards the direction. Two paths with the same ends but a different number of crossings receive the *same* class; that is visible in the worked example below. This is a heuristic, not a homotopy invariant, and it is not closed under `compose`.

### What this crate does not prove

* **The fundamental group of the circle is not the integers.** The class table holds one automorphism class per base point, so `fundamental_group(base)` returns one id for the circle as well. The 0.1.0 README claimed `pi_1(S^1) = Z`; the claim was false and has been deleted rather than softened.
* **No homology is computed.** `compute_homology` counts basis vectors in a kernel and non-zero columns of a matrix, both of which can differ from the nullity and the rank.
* **No 2-dimensional topology.** Spaces are 1-complexes; a 2-simplex cannot be expressed.
* **No `pi_n` for `n >= 2`.** Every group of dimension at least 1 has one element here.
* **No uniqueness of paths is checked.** `is_correct` asks about reachability only. The docstring of 0.1.0 said it asked for "a unique connected path from state 0 to the last state"; the code never did that, and the docstring now matches the code.

## Worked examples

Every ```rust`` block in this README is compiled and run by `cargo test --doc`.

### A circle and an interval

```rust
use lau_categorical_homotopy::TopologicalSpace;

// The circle: 8 vertices at 0, 1/8, 2/8, ..., 7/8, each joined to its two
// neighbours. V = 8, E = 8, so chi = V - E = 0.
let circle = TopologicalSpace::circle(8);
assert_eq!(circle.points.len(), 8);
assert_eq!(circle.connected_components().len(), 1);
assert_eq!(circle.euler_characteristic(), 0);
assert_eq!(circle.dimension(), 1);
assert!(!circle.contractible()); // there is a loop in it

// The interval: 5 vertices at 0, 1/4, 1/2, 3/4, 1. V = 5, E = 4, chi = 1.
let interval = TopologicalSpace::interval(5);
assert_eq!(interval.points.len(), 5);
assert_eq!(interval.euler_characteristic(), 1);
assert!(interval.contractible());

// A discrete space of 3 vertices has 3 components and is not contractible.
let discrete = TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]);
assert_eq!(discrete.connected_components().len(), 3);
assert_eq!(discrete.euler_characteristic(), 3);
assert!(!discrete.contractible());
```

### Paths, concatenation, and a deformation

```rust
use lau_categorical_homotopy::{Homotopy, Path};

let p = Path::new(vec![0.0, 0.5, 1.0]);
assert_eq!(p.start(), 0.0);
assert_eq!(p.end(), 1.0);
assert!((p.length() - 1.0).abs() < 1e-12); // |0.5 - 0| + |1.0 - 0.5| = 1
assert!((p.evaluate(0.25) - 0.25).abs() < 1e-12); // halfway along the first segment

// Concatenation drops the duplicated junction point: 3 + 3 - 1 = 5 samples.
let q = Path::new(vec![1.0, 1.5, 2.0]);
let pq = p.concat(&q).expect("the end of p is the start of q");
assert_eq!(pq.points, vec![0.0, 0.5, 1.0, 1.5, 2.0]);

// A gap of 0.5 is far wider than the tolerance of 1e-9.
assert!(p.concat(&Path::new(vec![1.5, 2.0])).is_none());

// The deformation keeps both ends fixed and moves the middle.
let r = Path::new(vec![0.0, 0.8, 1.0]);
let h = Homotopy::new(p.clone(), r.clone(), 5);
assert!(h.is_valid());
assert!(h.relative(&[0.0, 1.0])); // the endpoints do not move
assert!(!h.relative(&[0.5])); // the middle sample does move
```

### Path classes on a graph

```rust
use lau_categorical_homotopy::{FundamentalGroupoid, Path, TopologicalSpace};

// On a tree every path with the same ends is homotopic.
let line = TopologicalSpace::interval(10); // vertices at 0, 1/9, ..., 1
let fg = FundamentalGroupoid::new(line.clone(), vec![0, 9]);
let p1 = Path::new(vec![line.points[0], line.points[5], line.points[9]]);
let p2 = Path::new(vec![line.points[0], line.points[4], line.points[9]]);
assert_eq!(fg.homotopy_class(&p1), fg.homotopy_class(&p2));
assert!(fg.is_simply_connected());

// The circle is not simply connected. Its fundamental group is represented by
// one class, not by the integers.
let circle = FundamentalGroupoid::new(TopologicalSpace::circle(12), vec![0]);
assert!(!circle.is_simply_connected());
assert_eq!(circle.fundamental_group(0).len(), 1);
```

### The winding heuristic, shown

```rust
use lau_categorical_homotopy::{FundamentalGroupoid, Path, TopologicalSpace};

let fg = FundamentalGroupoid::new(TopologicalSpace::circle(8), vec![0]);

// "once" crosses 0.5 once; "thrice" crosses it three times. Both have the
// same ends, so the net crossing count is 1 for both, and the heuristic gives
// them the same class.
let once = Path::new(vec![0.0, 0.8]);
let thrice = Path::new(vec![0.0, 0.9, 0.1, 0.8]);
assert_eq!(fg.homotopy_class(&once), fg.homotopy_class(&thrice));
```

### An exact chain of groups

```rust
use lau_categorical_homotopy::{AbelianGroup, ExactSequence, SparseMatrix};

// Z/2 + Z/3 has 6 elements; Z/0 = Z is infinite.
assert_eq!(AbelianGroup::zn(2).direct_sum(&AbelianGroup::zn(3)).order(), Some(6));
assert_eq!(AbelianGroup::zn(0).order(), None);

// The chain 0 -> Z --x2--> Z -> 0 is exact: the image of the second map is
// 2Z, which is contained in the kernel of the third (the whole group).
let times_two = SparseMatrix { rows: 1, cols: 1, entries: vec![(0, 0, 2)] };
let seq = ExactSequence::new(
    vec![
        AbelianGroup::trivial(),
        AbelianGroup::z(),
        AbelianGroup::z(),
        AbelianGroup::trivial(),
    ],
    vec![SparseMatrix::zero(1, 1), times_two, SparseMatrix::zero(1, 1)],
);
assert!(seq.is_exact());
```

### h-levels and a protocol

```rust
use lau_categorical_homotopy::{AgentProtocol, SyntheticType, Transition};

// The identity type of a set is a proposition: one level lower.
assert_eq!(SyntheticType::set().identity_type().h_level(), 1);
assert_eq!(SyntheticType::higher(5).truncation(2).h_level(), 2);

// A protocol is checked for reachability, and for deadlocks unless its path
// type is contractible.
let mut p = AgentProtocol::new("two-phase-commit", SyntheticType::set());
let idle = p.add_state("idle");
let prepared = p.add_state("prepared");
let committed = p.add_state("committed");
p.add_transition(Transition::new(idle, prepared, "prepare"));
p.add_transition(Transition::new(prepared, committed, "commit"));
assert!(p.is_correct());
assert!(p.deadlock_free());
```

### Proving ground

The measuring program is `examples/proving_ground.rs`; its output is recorded in `docs/PROVING-GROUND.md`.

```text
space battery     : 158 cases, cumulative checksum 6bcfafa7f9ad8129
protocol battery  : 64 cases, checksum 2a1fc843541b257c
combined checksum : 0c42681549b395c3
total cases       : 222
```

The checksums are FNV-1a 64-bit over integer results only, so they are identical on every device and in every build profile; they are the cross-device evidence. The timing line in `docs/PROVING-GROUND.md` is a **single run** on the machine named in that file and is not a cross-device claim.

## API guide

### Install

```toml
[dependencies]
lau-categorical-homotopy = "0.1"
```

The crate has no runtime dependency beyond `serde` (for `Serialize`/`Deserialize` on every public type). The import name is the crate name with dashes replaced by underscores: `use lau_categorical_homotopy::*;`.

### Failure modes at a glance

| Operation | Failure mode |
|---|---|
| `Path::concat` | `Option<Path>`; `None` when the ends differ by `epsilon` or more |
| `Path::evaluate`, `Path::start`, `Path::end` | never fail; the empty path answers `0.0` |
| `Homotopy::is_valid`, `endpoint_preserving`, `relative` | `bool`; no failure, no panic |
| `FundamentalGroupoid::compose` | `Option<usize>`; `None` for an unknown class or a non-composable pair |
| `FundamentalGroupoid::inverse`, `homotopy_class` | never fail; an unknown class id is returned unchanged |
| `TopologicalSpace::nearest` | never fails; returns `0` when there is no comparable vertex |
| `TopologicalSpace::try_nearest` | `Option<usize>`; `None` for `NaN`, an empty space, or all-`NaN` coordinates |
| `HomotopyGroup::try_group_operation` | `Option<Vec<f64>>`; `None` when the two representatives have different lengths |
| `HomotopyGroup::group_operation` | returns `a` unchanged on a length mismatch |
| `AbelianGroup::order` | `Option<usize>`; `None` for an infinite group or on product overflow |
| `SparseMatrix::apply` | never fails; entries outside the matrix are ignored, overflow saturates |
| `ExactSequence::is_exact`, `compute_homology` | `bool` / `Vec<usize>`; never fail |
| `AgentProtocol::is_correct`, `deadlock_free` | `bool`; never fail |

No public function of this crate panics on caller-supplied data, and none returns `NaN` as an error signal: the arithmetic paths that could overflow saturate instead (see [Honest limitations](#honest-limitations)).

### Spaces and paths

```text
pub const EPSILON: f64 = 1e-9;

pub struct TopologicalSpace {
    pub points: Vec<f64>,
    pub adjacency: Vec<Vec<usize>>,
}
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

pub struct Path {
    pub points: Vec<f64>,
}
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
```

* `TopologicalSpace::new` and `discrete` are `O(V + E)` to build; `circle(n)` and `interval(n)` are `O(n)`.
* `connected_components`, `contractible`: `O(V + E)` time, `O(V)` extra space.
* `euler_characteristic`, `dimension`: `O(V)`.
* `nearest`, `try_nearest`: `O(V)`.
* `Path::concat`: `O(k + m)`, allocates a new path. `reverse`, `reparametrize`, `length`: `O(k)`.

### Homotopies and groupoids

```text
pub struct Homotopy {
    pub from_path: Path,
    pub to_path: Path,
    pub steps: usize,
}
impl Homotopy {
    pub fn new(from: Path, to: Path, steps: usize) -> Self
    pub fn intermediate(&self, t: f64) -> Path
    pub fn is_valid(&self) -> bool
    pub fn endpoint_preserving(&self) -> bool
    pub fn relative(&self, subspace: &[f64]) -> bool
}

pub struct FundamentalGroupoid {
    pub space: TopologicalSpace,
    pub base_points: Vec<usize>,
}
impl FundamentalGroupoid {
    pub fn new(space: TopologicalSpace, base_points: Vec<usize>) -> Self
    pub fn homotopy_class(&self, path: &Path) -> usize
    pub fn compose(&self, class_a: usize, class_b: usize) -> Option<usize>
    pub fn inverse(&self, class: usize) -> usize
    pub fn is_invertible(&self, _class: usize) -> bool
    pub fn fundamental_group(&self, base_point: usize) -> Vec<usize>
    pub fn is_simply_connected(&self) -> bool
}

pub struct HigherHomotopy {
    pub h1: Homotopy,
    pub h2: Homotopy,
}
impl HigherHomotopy {
    pub fn new(h1: Homotopy, h2: Homotopy) -> Self
    pub fn is_valid(&self) -> bool
    pub fn intermediate(&self, s: f64, t: f64) -> f64
}
```

* `Homotopy::intermediate`: `O(steps)` time and space; it reparametrises both paths on every call.
* `FundamentalGroupoid::new`: `O(B^2)` time and space for `B` base points.
* `FundamentalGroupoid::homotopy_class`: `O(V + k)`.
* `FundamentalGroupoid::compose`, `inverse`: `O(B^2)`, because the id-to-pair lookup scans the class table.
* `FundamentalGroupoid::fundamental_group`: `O(B^2)`.
* `HigherHomotopy::intermediate` returns a single coordinate, not a path.

### Algebra

```text
pub struct AbelianGroup {
    pub rank: usize,
    pub torsion: Vec<usize>,
}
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

pub struct ExactSequence {
    pub groups: Vec<AbelianGroup>,
    pub maps: Vec<SparseMatrix>,
}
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
```

* `AbelianGroup::order`: `O(s)` for `s` cyclic summands.
* `SparseMatrix::apply`: `O(rows + entries)`. `image` and `kernel`: `O(cols * (cols + entries))`.
* `ExactSequence::is_exact`: `O(sum over maps of cols * (cols + entries))`. `compute_homology` is the same order.
* `Fibration::fiber_over`: `O(V)`. `is_fiber_bundle`: `O(V * B)`.
* `Fibration` keeps `projection_map` private; read it through `projection` and `fiber_over`.

### Types and protocols

```text
pub enum TypeKind {
    Contractible,
    Proposition,
    Set,
    Groupoid,
    HigherGroupoid(usize),
}

pub struct SyntheticType {
    pub kind: TypeKind,
}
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

* `SyntheticType` operations are `O(1)`.
* `AgentProtocol::is_correct`: `O(states + transitions)`. `deadlock_free`: `O(states * transitions)`.
* `AgentProtocol::verification_paths` is carried but never read by any operation of the crate.

## Honest limitations

Facts about the 0.1.1 release:

* **The fundamental group of a circle is not computed.** `fundamental_group` returns one class id per base point. Everything a reader would want from `pi_1(S^1) = Z` is absent.
* **The winding offset is a heuristic**, and it makes paths with different crossing counts share a class (see [Heuristics](#heuristics)).
* **`compute_homology` does not compute homology.** Its kernel count sees only standard basis vectors and its image count sees only non-zero columns; both can be wrong for a matrix with dependent columns or a kernel without basis vectors. The first entry also substitutes the rank of `groups[0]` for the kernel count of the first map.
* **`Fibration::exact_sequence` is a placeholder.** Its boundary maps are zero, so it records the shape of the fibre and nothing about the total space or the base space.
* **`HigherHomotopy::intermediate` is a sampling device**, not a continuous two-parameter family: it picks one index with `t` and then blends the two homotopies at that index.
* **`HomotopyGroup` holds representatives, not groups.** The operation is the componentwise sum of vectors; for `pi_0` the representative of a component is its smallest vertex index, and adding two such indices is not a group operation.
* **Every public type is `serde`-serialisable, and the serialisation is not canonical.** `FundamentalGroupoid` skips its class table on serialisation (it is rebuilt on construction), and the JSON of a `Fibration` includes the private `projection_map`. A round trip through JSON therefore rebuilds state rather than preserving it.
* **Complexity ceilings.** Everything is `O(V + E)` or `O(B^2)` per call, with no indexing structure and no caching: `compose` and `inverse` rescan the whole class table, and `Homotopy::intermediate` reparametrises both paths on every call. Spaces with more than a few thousand vertices are not the use case.
* **Precision.** Coordinates are `f64`. Two coordinates within `1e-9` are equal by convention, which is a modelling choice and not a numerical tolerance derived from the data. Matrix arithmetic is integer and saturates at the `i64` bounds rather than overflowing, so a debug build and a release build give the same answer.
* **`no_std` is not supported.** The crate uses `std::collections::HashMap` and `std::error` types.
* **The declared MSRV is 1.71**, the highest MSRV required by the dependency versions resolved on 2026-12-27 (`serde` 1.0.230, `serde_json` 1.0.157, both declaring `rust-version = "1.71"`). The crate was compiled and gated with rustc 1.93.1; no older toolchain was available in that environment, so the floor itself was not exercised.
* **There is no concurrency, no `async`, and no I/O.** The crate is a data model.

## Interconnections

This crate sits in the `lau-` mathematical-structures family of the SuperInstance fleet. The map entries are in the `synergy-brainstorming` repository: `INTERCONNECTIONS.md` lists the `lau-` family, `PARTS.jsonl` carries the catalogue row for `lau-categorical-homotopy` (role "Homotopy type theory meets agent", input "agent state", output "decision", status canonical, and a routing note that begins "Not a proof assistant or HoTT library"), and `COMBINATIONS.md` records the combination recipes. The near-miss edges of the next section are the routing entries; as of 2026-12-27 they are absent from `INTERCONNECTIONS.md`, whose near-miss table does not mention this crate.

Every public type is `serde`-serialisable, so the handoff format at every boundary is JSON: a space is `{"points": [...], "adjacency": [[...]]}`, a path is `{"points": [...]}`, a protocol is `{"name": ..., "path_type": ..., "states": [...], "transitions": [...], "verification_paths": [...]}`.

## References

The theory this crate models rests on:

* John C. Baez and James P. Dolan, "Categorification", *American Journal of Mathematics* 120 (1998), 614-630 — paths and their homotopy classes as the morphisms of a groupoid.
* Allen Hatcher, *Algebraic Topology*, Cambridge University Press, 2002 — the fundamental groupoid, homotopy groups, fibrations and the long exact sequence.
* Peter May, "Simplicial Objects in Algebraic Topology", Springer, 1967 — the simplicial model of a space used for finite approximations.
* Frank Harary, *Graph Theory*, Addison-Wesley, 1969 — cycle rank, Euler characteristic of a graph, and the relation `chi = 1 - r` for connected graphs.
* The HoTT book, *Homotopy Type Theory: Univalent Foundations*, Lumsdain, Voevodsky, Ho, and others, 2013 — h-levels, truncations and identity types.
* Emily Riehl, *Category Theory in Context*, Dover, 2016 — the groupoid viewpoint and the composition table used for categorical structure.

## Not this? Look next

Four plausible wrong reasons to arrive here, and where each one belongs.

**If you need the homology, cohomology or homotopy groups of a space, use [`lau-algebraic-topology`](https://crates.io/crates/lau-algebraic-topology) (0.1.1) — it computes simplicial and singular homology, cohomology, Mayer-Vietoris and Poincare duality, and builds CW complexes; this crate computes none of them, and its `compute_homology` counts basis vectors of a chain you supply rather than computing a homology group.** Distinguishing test: the input. `lau-algebraic-topology` takes a simplicial complex and returns homology groups; this crate takes a 1-complex with an adjacency list and returns path class ids.

**If you need real category theory — functors, natural transformations, limits, the Yoneda lemma — use [`lau-category-theory`](https://crates.io/crates/lau-category-theory) (0.2.2); this crate implements one groupoid's composition table over the base points of one graph, with no functors and no morphisms between objects other than its path classes.** Distinguishing test: the guarantee. `lau-category-theory` checks the category laws (composition, identities, associativity) as invariants; this crate checks reachability and deadlock-freedom, and its `compose` returns `None` for any pair that is not in the class table.

**If you need simplicial complexes of dimension two or more, use [`simplicial_topology`](https://crates.io/crates/simplicial_topology) (0.1.2) — it represents, manipulates and computes with simplicial complexes; this crate's spaces are strictly one-dimensional, so a triangle cannot be expressed at all.** Distinguishing test: the input type. A `TopologicalSpace` here has `Vec<f64>` and `Vec<Vec<usize>>` and no simplex data.

**If you need a machine-checked development, or the propositional or dependent-type calculus, this crate is the wrong tool entirely: it has no kernel and no terms.** The nearest crate found by name on 2026-12-27 is [`hooo`](https://crates.io/crates/hooo) (0.14.0, "Propositional logic with exponentials"), which is a logic library without homotopy; the mathematical reference is the HoTT book. Distinguishing test: the input. `hooo` takes formulas, this crate takes graphs and polylines.

For persistent homology and topological data analysis, use [`tda-rs`](https://crates.io/crates/tda-rs) (0.2.1); for cup products and Steenrod squares, use [`cohomology-ring`](https://crates.io/crates/cohomology-ring) (0.1.0).

## Goes with

**Upstream producers of the inputs.** A space arrives either from a hand-written adjacency list or from a graph library. [`lau-graph-theory`](https://crates.io/crates/lau-graph-theory) (0.1.1) is the fleet's graph crate: its `Graph` type (imported as `lau_graph_ty::Graph`) has the fields `n: usize`, `adj: Vec<Vec<(usize, f64)>>` and `directed: bool`. It carries edge weights but no coordinates, so the conversion supplies the coordinates and drops the weights:

```text
let space = TopologicalSpace::new(
    (0..graph.n).map(|i| i as f64).collect(),                        // Vec<f64>
    graph.adj.iter().map(|row| row.iter().map(|(v, _w)| *v).collect()).collect(), // Vec<Vec<usize>>
);
```

The unit is a vertex index; no unit conversion is needed.

**Downstream consumers of the outputs.** The decision this crate produces is a class id (`usize`) or a verdict (`bool`), and both cross a process boundary as JSON. A consumer that wants to know "are these two runs the same path?" compares two `usize` class ids obtained from `FundamentalGroupoid::homotopy_class`. As of 2026-12-27 the crates.io reverse-dependency list for this crate was empty, so no published crate consumes it yet.

**Recipe A → this → B.** *Decide whether two executions of a protocol took the same route.*

1. **A — the protocol graph.** Build `TopologicalSpace::new(Vec<f64>, Vec<Vec<usize>>)` from the protocol's states and transitions: one vertex per state, an edge `{i, j}` for every transition from `i` to `j`.
2. **This — the path classes.** `FundamentalGroupoid::new(space, base_points)` with `base_points` the vertex indices of interest, then `homotopy_class(&Path)` for each execution's polyline; the shared type is `Path`, whose samples are `f64` coordinates.
3. **B — the verdict.** Two executions are the same path iff their class ids are equal (`usize` equality). Feed that verdict into whichever pipeline consumes it; the verdict itself is a `bool`.

**Recipe A → this → B, across crates.** *Turn the path classes of a graph into a finite category.*

1. **A — the space and its base points**, as above (`TopologicalSpace`, `Vec<usize>`).
2. **This — the class table.** `FundamentalGroupoid::new(space, base_points)` and `homotopy_class` give one class id per ordered pair of base points; `compose(a, b)` gives the composition table entries.
3. **B — the category.** [`lau-derived-topos`](https://crates.io/crates/lau-derived-topos) (0.1.0) takes that table as `lau_derived_topos::category::Category::new(Vec<String>, Vec<MorphismData>)`, with one `MorphismData` record per class (`name`, `domain`, `codomain` as `String`) and the compositions written into the category's composition table. The types are not shared between the crates and the conversion is explicit: a class id becomes a morphism index, and the base point index becomes an object name.

## Help improve / expand

Four scoped invitations, each finishable in one sitting.

1. **Give the class table a real notion of path.** File: `src/lib.rs`, `FundamentalGroupoid::homotopy_class` and `build_classes`. Invariant to pin: two paths with the same ends and the same number of windings receive the same class, and two paths with different numbers of windings receive different classes. Done when a new test in `tests/textbook_invariants.rs` asserts both halves and `cargo test --test textbook_invariants` passes; the current code fails the second half, which is the point of the exercise.

2. **Make the matrix counts honest.** File: `src/lib.rs`, `SparseMatrix::image` and `SparseMatrix::kernel`. Invariant to pin: for every matrix, the number of vectors reported by `image` is the rank over the rationals and the number reported by `kernel` is the nullity. Done when `cargo test --test textbook_invariants` passes with a test that compares both counts against a Gaussian elimination written inside the test file; the current code fails it for a matrix with dependent columns.

3. **Compute the fundamental group of a circle instead of labelling it.** File: `src/lib.rs`, `HomotopyGroup::compute_elements` for `dimension == 1`. Invariant to pin: for `circle(n)`, the number of elements of `pi_1` equals the number of distinct winding classes of loops based at a vertex, and for `interval(n)` it equals 1. Done when the new test in `tests/textbook_invariants.rs` passes and `cargo test --all-targets` is green.

4. **Record the behaviour changes of 0.1.1.** File: `CHANGELOG.md` (does not exist yet). Invariant to pin: the file lists the four behaviour changes of this release — `relative` now checks the subspace, `Z/0` is now infinite, `image` now accumulates the entries of a column, and a self-loop now makes a space non-contractible — each with the name of the test that pins it. Done when the file exists and every entry names a test in `tests/textbook_invariants.rs`.
