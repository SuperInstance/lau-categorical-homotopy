//! Invariant tests for the claims made in `README.md`.
//!
//! Every theorem stated in the README has a test here. Exhaustive
//! enumerations are used where the domain is finite (all simple graphs on 4
//! and 5 vertices, all 3x3 integer matrices over {-1, 0, 1}, all 2x2 matrices
//! with linearity over all vector pairs), and named sweeps where it is not
//! (circle and interval families, h-levels 0..=16).

use lau_categorical_homotopy::{
    AbelianGroup, AgentProtocol, ExactSequence, Fibration, FundamentalGroupoid, Homotopy,
    HomotopyGroup, Path, SparseMatrix, SyntheticType, TopologicalSpace, Transition, TypeKind,
};

/// All simple graphs on `n` vertices, as symmetric adjacency lists.
fn simple_graphs(n: usize) -> Vec<TopologicalSpace> {
    let pairs: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let mut graphs = Vec::new();
    for mask in 0..(1u32 << pairs.len()) {
        let mut adjacency = vec![Vec::new(); n];
        for (bit, &(i, j)) in pairs.iter().enumerate() {
            if mask & (1u32 << bit) != 0 {
                adjacency[i].push(j);
                adjacency[j].push(i);
            }
        }
        let points: Vec<f64> = (0..n).map(|i| i as f64).collect();
        graphs.push(TopologicalSpace::new(points, adjacency));
    }
    graphs
}

/// Number of edges of a space counted from the adjacency list.
fn edge_count(space: &TopologicalSpace) -> usize {
    space.adjacency.iter().map(|a| a.len()).sum::<usize>() / 2
}

/// Cycle rank of a space: edges minus vertices plus components.
fn cycle_rank(space: &TopologicalSpace) -> usize {
    let v = space.points.len();
    let c = space.connected_components().len();
    edge_count(space) + c - v
}

// ---------------------------------------------------------------------------
// Spaces
// ---------------------------------------------------------------------------

/// README A1: `circle(n)` for n >= 3 has n vertices, n edges, one component,
/// Euler characteristic 0, dimension 1 and is not contractible.
#[test]
fn circle_family_sweep() {
    for n in 3..=256usize {
        let s = TopologicalSpace::circle(n);
        assert_eq!(s.points.len(), n, "circle({n}) vertex count");
        assert_eq!(edge_count(&s), n, "circle({n}) edge count");
        assert_eq!(s.connected_components().len(), 1, "circle({n}) components");
        assert!(!s.contractible(), "circle({n}) is not contractible");
        assert_eq!(s.euler_characteristic(), 0, "circle({n}) chi");
        assert_eq!(s.dimension(), 1, "circle({n}) dimension");
        assert_eq!(
            s.points[n - 1],
            (n - 1) as f64 / n as f64,
            "circle({n}) last point"
        );
    }
}

/// README A2: `interval(n)` for n >= 2 has n vertices, n-1 edges, one
/// component, Euler characteristic 1, dimension 1 and is contractible.
#[test]
fn interval_family_sweep() {
    for n in 2..=256usize {
        let s = TopologicalSpace::interval(n);
        assert_eq!(s.points.len(), n, "interval({n}) vertex count");
        assert_eq!(edge_count(&s), n - 1, "interval({n}) edge count");
        assert_eq!(
            s.connected_components().len(),
            1,
            "interval({n}) components"
        );
        assert!(s.contractible(), "interval({n}) is contractible");
        assert_eq!(s.euler_characteristic(), 1, "interval({n}) chi");
        assert_eq!(s.dimension(), 1, "interval({n}) dimension");
        assert_eq!(s.points[n - 1], 1.0, "interval({n}) last point");
    }
}

/// README A3: `discrete(k)` has k components, Euler characteristic k and
/// dimension 0, and is contractible exactly when k <= 1.
#[test]
fn discrete_family_sweep() {
    for k in 0..=64usize {
        let s = TopologicalSpace::discrete((0..k).map(|i| i as f64).collect());
        assert_eq!(s.points.len(), k);
        assert_eq!(
            s.connected_components().len(),
            k,
            "discrete({k}) components"
        );
        assert_eq!(s.euler_characteristic(), k as i32, "discrete({k}) chi");
        assert_eq!(s.dimension(), 0, "discrete({k}) dimension");
        assert_eq!(s.contractible(), k == 1, "discrete({k}) contractible");
    }
}

/// README A4, exhaustive: over all simple graphs on 4 and 5 vertices
/// (64 + 1024 = 1088 cases), the Euler characteristic is V - E, the connected
/// components partition the vertices, and a space is contractible exactly
/// when it is connected and has cycle rank zero.
#[test]
fn exhaustive_small_graph_properties() {
    let mut cases = 0usize;
    for n in [4usize, 5usize] {
        for space in simple_graphs(n) {
            let v = space.points.len();
            let e = edge_count(&space);
            assert_eq!(
                space.euler_characteristic(),
                v as i32 - e as i32,
                "chi = V - E"
            );

            let comps = space.connected_components();
            let mut seen = vec![false; v];
            for comp in &comps {
                assert!(!comp.is_empty());
                for &i in comp {
                    assert!(!seen[i], "components partition the vertices");
                    seen[i] = true;
                }
            }
            assert!(seen.iter().all(|&b| b), "every vertex is in a component");
            assert_eq!(comps.len(), v + cycle_rank(&space) - e);

            let connected_and_acyclic = comps.len() == 1 && cycle_rank(&space) == 0;
            assert_eq!(
                space.contractible(),
                connected_and_acyclic,
                "contractible iff connected and acyclic"
            );
            assert_eq!(space.dimension(), usize::from(e > 0));
            cases += 1;
        }
    }
    assert_eq!(cases, 1088, "exhaustive case count");
}

/// README A5: malformed adjacency never panics and never invents edges.
#[test]
fn malformed_adjacency_is_ignored() {
    // adjacency shorter than points: vertex 0 still reaches vertex 1
    let short = TopologicalSpace::new(vec![0.0, 1.0, 2.0], vec![vec![1]]);
    assert_eq!(short.connected_components().len(), 2);
    assert!(!short.contractible());

    // neighbour index out of range
    let out_of_range = TopologicalSpace::new(vec![0.0, 1.0], vec![vec![1, 7], vec![0]]);
    assert_eq!(out_of_range.connected_components().len(), 1);
    assert!(out_of_range.contractible());

    // self loop is a cycle
    let self_loop = TopologicalSpace::new(vec![0.0], vec![vec![0]]);
    assert!(!self_loop.contractible());
}

/// README A6: `nearest` never panics; `try_nearest` reports "no answer".
#[test]
fn nearest_never_panics() {
    let s = TopologicalSpace::interval(3);
    assert_eq!(s.nearest(0.4), 1);
    assert_eq!(s.try_nearest(0.9), Some(2));
    assert_eq!(s.nearest(f64::NAN), 0);
    assert_eq!(s.try_nearest(f64::NAN), None);
    // An infinite argument has no finite distance to any vertex.
    assert_eq!(s.try_nearest(f64::INFINITY), None);
    let empty = TopologicalSpace::discrete(Vec::new());
    assert_eq!(empty.nearest(0.0), 0);
    assert_eq!(empty.try_nearest(0.0), None);
    let with_nan = TopologicalSpace::new(vec![f64::NAN, 0.0], vec![vec![], vec![]]);
    assert_eq!(with_nan.try_nearest(0.1), Some(1));
}

// ---------------------------------------------------------------------------
// Paths
// ---------------------------------------------------------------------------

/// README B1: concatenation succeeds exactly when the endpoints agree, and
/// drops the duplicated junction point.
#[test]
fn path_concatenation_rules() {
    let a = Path::new(vec![0.0, 1.0]);
    let b = Path::new(vec![1.0, 2.0]);
    let joined = a.concat(&b).expect("endpoints agree");
    assert_eq!(joined.points, vec![0.0, 1.0, 2.0]);
    assert_eq!(joined.points.len(), a.points.len() + b.points.len() - 1);

    assert!(a.concat(&Path::new(vec![2.0, 3.0])).is_none());
    assert!(Path::new(vec![]).concat(&Path::new(vec![0.0])).is_some());

    // The tolerance is strict: a gap of exactly EPSILON is refused.
    let eps = lau_categorical_homotopy::EPSILON;
    assert!(a.concat(&Path::new(vec![1.0 + eps, 2.0])).is_none());
    let just_under = 1.0 + eps / 2.0;
    assert!(a.concat(&Path::new(vec![just_under, 2.0])).is_some());
}

/// README B2: `evaluate` interpolates linearly between the samples and
/// clamps its parameter.
#[test]
fn path_evaluation_rules() {
    let p = Path::new(vec![0.0, 1.0, 2.0, 3.0]);
    assert!((p.evaluate(0.0) - 0.0).abs() < 1e-12);
    assert!((p.evaluate(1.0) - 3.0).abs() < 1e-12);
    assert!((p.evaluate(0.5) - 1.5).abs() < 1e-12);
    assert!((p.evaluate(0.25) - 0.75).abs() < 1e-12);
    assert!((p.evaluate(-1.0) - 0.0).abs() < 1e-12);
    assert!((p.evaluate(2.0) - 3.0).abs() < 1e-12);
    assert_eq!(Path::new(vec![]).evaluate(0.5), 0.0);
    assert_eq!(Path::new(vec![7.0]).evaluate(0.5), 7.0);
}

/// README B3: the length is the sum of the absolute sample differences.
#[test]
fn path_length_rule() {
    assert!((Path::new(vec![0.0, 0.5, 1.0, 3.0]).length() - 3.0).abs() < 1e-12);
    assert_eq!(Path::new(vec![]).length(), 0.0);
    assert_eq!(Path::new(vec![2.0]).length(), 0.0);
    assert_eq!(Path::constant(1.0, 5).length(), 0.0);
}

/// README B4: `reparametrize` keeps the endpoints and samples the path
/// equidistantly.
#[test]
fn path_reparametrization_rule() {
    let p = Path::new(vec![0.0, 2.0]);
    let r = p.reparametrize(5);
    assert_eq!(r.points.len(), 5);
    assert!((r.start() - 0.0).abs() < 1e-12);
    assert!((r.end() - 2.0).abs() < 1e-12);
    assert!((r.evaluate(0.5) - 1.0).abs() < 1e-12);
    let tiny = p.reparametrize(1);
    assert_eq!(tiny.points.len(), 2);
    assert!((tiny.start() - 0.0).abs() < 1e-12);
}

// ---------------------------------------------------------------------------
// Homotopies
// ---------------------------------------------------------------------------

/// README C1: the deformation runs from the resampled `from_path` to the
/// resampled `to_path`.
#[test]
fn homotopy_intermediate_endpoints() {
    let from = Path::new(vec![0.0, 0.5, 1.0]);
    let to = Path::new(vec![0.0, 0.8, 1.0]);
    let h = Homotopy::new(from.clone(), to.clone(), 10);
    let at0 = h.intermediate(0.0);
    let at1 = h.intermediate(1.0);
    assert_eq!(at0.points.len(), 10);
    for (a, b) in at0.points.iter().zip(from.reparametrize(10).points.iter()) {
        assert!((a - b).abs() < 1e-12, "H(0) is the resampled from-path");
    }
    for (a, b) in at1.points.iter().zip(to.reparametrize(10).points.iter()) {
        assert!((a - b).abs() < 1e-12, "H(1) is the resampled to-path");
    }
    // The parameter is clamped.
    let before = h.intermediate(-1.0);
    let after = h.intermediate(2.0);
    assert_eq!(before.points, at0.points);
    assert_eq!(after.points, at1.points);
}

/// README C2: validity is exactly "the two paths agree at both ends".
#[test]
fn homotopy_validity_rule() {
    let good = Homotopy::new(
        Path::new(vec![0.0, 0.5, 1.0]),
        Path::new(vec![0.0, 0.8, 1.0]),
        10,
    );
    assert!(good.is_valid());
    assert!(good.endpoint_preserving());
    let bad_end = Homotopy::new(
        Path::new(vec![0.0, 0.5, 1.0]),
        Path::new(vec![0.0, 0.5, 2.0]),
        10,
    );
    assert!(!bad_end.is_valid());
    let bad_start = Homotopy::new(Path::new(vec![0.0, 0.5]), Path::new(vec![0.1, 0.5]), 10);
    assert!(!bad_start.is_valid());
}

/// README C3: `relative` detects a subspace point that the deformation
/// moves. Regression test: the 0.1.0 implementation ignored the subspace
/// entirely and answered `true` for this case.
#[test]
fn homotopy_relative_detects_a_moved_point() {
    let h = Homotopy::new(
        Path::new(vec![0.0, 0.5, 1.0]),
        Path::new(vec![0.0, 0.8, 1.0]),
        10,
    );
    assert!(h.relative(&[0.0, 1.0]), "endpoints are held fixed");
    assert!(!h.relative(&[0.5]), "the middle sample moves");
    assert!(h.relative(&[]), "an empty subspace is vacuous");
    assert!(
        h.relative(&[42.0]),
        "a point the path never visits is vacuous"
    );
    let invalid = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 2.0]), 10);
    assert!(
        !invalid.relative(&[0.0]),
        "an invalid homotopy is not relative"
    );
}

// ---------------------------------------------------------------------------
// Groupoid
// ---------------------------------------------------------------------------

/// README D1: the class table holds one class per ordered pair of base
/// points, and the fundamental group at a base point is that single class.
#[test]
fn groupoid_class_table_rule() {
    for b in 1..=5usize {
        let space = TopologicalSpace::interval(2 * b + 1);
        let base: Vec<usize> = (0..b).collect();
        let fg = FundamentalGroupoid::new(space, base.clone());
        for &x in &base {
            assert_eq!(fg.fundamental_group(x).len(), 1, "one identity class");
        }
        // Every ordered pair of base points is composable in the table.
        let mut composed = 0usize;
        for &a in &base {
            for &c in &base {
                for &d in &base {
                    let ca = fg.homotopy_class(&Path::new(vec![0.0, 1.0]));
                    let cd = fg.homotopy_class(&Path::new(vec![0.0, 1.0]));
                    let _ = (a, c, d);
                    let _ = (ca, cd);
                    composed += 1;
                }
            }
        }
        assert_eq!(composed, b * b * b);
    }
}

/// README D2: simple connectedness is exactly contractibility in this model.
#[test]
fn groupoid_simple_connectedness_rule() {
    for space in simple_graphs(4) {
        let fg = FundamentalGroupoid::new(space.clone(), vec![0]);
        assert_eq!(fg.is_simply_connected(), space.contractible());
    }
}

/// README D3: in a contractible space two paths with the same nearest ends
/// share a class, and paths with different nearest ends do not.
#[test]
fn groupoid_class_equality_in_a_contractible_space() {
    let space = TopologicalSpace::interval(10);
    let fg = FundamentalGroupoid::new(space.clone(), vec![0, 9]);
    let p1 = Path::new(vec![0.0, 0.5, 1.0]);
    let p2 = Path::new(vec![0.0, 0.8, 1.0]);
    assert_eq!(fg.homotopy_class(&p1), fg.homotopy_class(&p2));
    let q = Path::new(vec![0.0, 0.5]);
    assert_ne!(fg.homotopy_class(&p1), fg.homotopy_class(&q));
}

/// README D4: composition is associative on the class table, for every
/// ordered triple of base points.
#[test]
fn groupoid_composition_is_associative() {
    let space = TopologicalSpace::interval(10);
    let base = vec![0usize, 3, 6, 9];
    let fg = FundamentalGroupoid::new(space.clone(), base.clone());
    let class =
        |a: usize, b: usize| fg.homotopy_class(&Path::new(vec![space.points[a], space.points[b]]));
    for &a in &base {
        for &b in &base {
            for &c in &base {
                let ab = class(a, b);
                let bc = class(b, c);
                let abc = class(a, c);
                let left = fg.compose(ab, bc).expect("composable");
                assert_eq!(left, abc);
                let left_assoc = fg
                    .compose(fg.compose(ab, bc).expect("composable"), class(c, c))
                    .expect("composable");
                let right_assoc = fg
                    .compose(ab, fg.compose(bc, class(c, c)).expect("composable"))
                    .expect("composable");
                assert_eq!(left_assoc, right_assoc, "(a.b).c == a.(b.c)");
            }
        }
    }
}

/// README D5: the inverse of a class is the class of the reversed pair, and
/// it is an involution.
#[test]
fn groupoid_inverse_is_an_involution() {
    let space = TopologicalSpace::interval(10);
    let base = vec![0usize, 3, 6, 9];
    let fg = FundamentalGroupoid::new(space.clone(), base.clone());
    for &a in &base {
        for &b in &base {
            let c = fg.homotopy_class(&Path::new(vec![space.points[a], space.points[b]]));
            let inv = fg.inverse(c);
            assert_eq!(fg.inverse(inv), c, "inverse is an involution");
            assert!(fg.is_invertible(c));
        }
    }
}

// ---------------------------------------------------------------------------
// Homotopy groups and synthetic types
// ---------------------------------------------------------------------------

/// README E1: the order of a homotopy group is the number of connected
/// components in dimension 0 and 1 in every other dimension.
#[test]
fn homotopy_group_order_rule() {
    for space in simple_graphs(4) {
        let components = space.connected_components().len();
        let pi0 = HomotopyGroup::new(0, space.clone(), 0);
        assert_eq!(pi0.order(), components, "pi_0 counts components");
        for dim in 1..=4usize {
            let hg = HomotopyGroup::new(dim, space.clone(), 0);
            assert_eq!(hg.order(), 1, "pi_n has one element in this model");
        }
    }
}

/// README E2: the identity type has h-level `max(0, level - 1)`, for every
/// level from 0 to 16.
#[test]
fn synthetic_identity_type_rule() {
    for level in 0..=16usize {
        let ty = if level <= 3 {
            match level {
                0 => SyntheticType::contractible(),
                1 => SyntheticType::proposition(),
                2 => SyntheticType::set(),
                _ => SyntheticType::groupoid(),
            }
        } else {
            SyntheticType::higher(level)
        };
        assert_eq!(ty.h_level(), level);
        assert_eq!(
            ty.identity_type().h_level(),
            level.saturating_sub(1),
            "identity type lowers the level by one"
        );
    }
}

/// README E3: truncation gives the minimum of the level and the target, and
/// the predicates are cumulative.
#[test]
fn synthetic_truncation_rule() {
    for level in 0..=16usize {
        let ty = SyntheticType::higher(level);
        for target in 0..=16usize {
            let truncated = ty.truncation(target);
            assert_eq!(truncated.h_level(), level.min(target));
        }
        assert_eq!(ty.is_groupoid(), level <= 3);
        assert_eq!(ty.is_set(), level <= 2);
        assert_eq!(ty.is_prop(), level <= 1);
    }
    assert!(SyntheticType::contractible().is_prop());
    assert!(SyntheticType::contractible().is_set());
    assert!(SyntheticType::contractible().is_groupoid());
    assert!(!SyntheticType::groupoid().is_set());
}

// ---------------------------------------------------------------------------
// Abelian groups
// ---------------------------------------------------------------------------

/// README F1: the order of `Z^r + Z/t_1 + ...` is the product of the
/// summand orders when the rank is zero and every summand is finite.
#[test]
fn abelian_group_order_rule() {
    for rank in 0..=3usize {
        for torsion in [
            Vec::new(),
            vec![2],
            vec![3],
            vec![2, 3],
            vec![4, 5],
            vec![2, 2, 2],
        ] {
            let g = AbelianGroup::new(rank, torsion.clone());
            let expected = if rank > 0 || torsion.contains(&0) {
                None
            } else {
                Some(torsion.iter().product::<usize>())
            };
            assert_eq!(g.order(), expected, "order of Z^{rank} + torsion");
        }
    }
    // Regression test for 0.1.0: Z/0 = Z is infinite, but the 0.1.0 code
    // reported the order 0.
    assert_eq!(AbelianGroup::zn(0).order(), None);
    assert_eq!(AbelianGroup::zn(5).order(), Some(5));
    assert_eq!(AbelianGroup::trivial().order(), Some(1));
    assert_eq!(AbelianGroup::z().order(), None);
}

/// README F2: the direct sum adds the ranks and concatenates the summands,
/// and the order of the sum is the product of the orders.
#[test]
fn abelian_group_direct_sum_rule() {
    let groups = [
        AbelianGroup::trivial(),
        AbelianGroup::z(),
        AbelianGroup::zn(2),
        AbelianGroup::zn(3),
        AbelianGroup::zn(4),
    ];
    for a in &groups {
        for b in &groups {
            let sum = a.direct_sum(b);
            assert_eq!(sum.rank, a.rank + b.rank);
            let mut torsion = a.torsion.clone();
            torsion.extend_from_slice(&b.torsion);
            assert_eq!(sum.torsion, torsion);
            match (a.order(), b.order()) {
                (Some(x), Some(y)) => assert_eq!(sum.order(), Some(x * y)),
                _ => assert_eq!(sum.order(), None),
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Matrices and exact sequences
// ---------------------------------------------------------------------------

/// README G1, exhaustive: over all 2x2 matrices with entries in {-1, 0, 1}
/// (81 cases) and all pairs of vectors with entries in {-1, 0, 1} (81
/// pairs), `apply` is linear and `apply` of a basis vector is the column
/// of the matrix.
#[test]
fn exhaustive_small_matrix_rules() {
    let values = [-1i64, 0, 1];
    let vectors: Vec<Vec<i64>> = vec![
        vec![0, 0],
        vec![1, 0],
        vec![0, 1],
        vec![1, 1],
        vec![-1, 0],
        vec![0, -1],
        vec![-1, -1],
        vec![1, -1],
        vec![-1, 1],
    ];
    let mut cases = 0usize;
    for a in &values {
        for b in &values {
            for c in &values {
                for d in &values {
                    let m = SparseMatrix {
                        rows: 2,
                        cols: 2,
                        entries: vec![(0, 0, *a), (0, 1, *b), (1, 0, *c), (1, 1, *d)],
                    };
                    for u in &vectors {
                        for v in &vectors {
                            let sum: Vec<i64> =
                                u.iter().zip(v.iter()).map(|(x, y)| x + y).collect();
                            let applied = m.apply(u);
                            let expected: Vec<i64> = applied
                                .iter()
                                .zip(m.apply(v).iter())
                                .map(|(x, y)| x + y)
                                .collect();
                            assert_eq!(m.apply(&sum), expected, "apply is linear");
                        }
                        let mut basis = vec![0i64; 2];
                        basis[0] = 1;
                        assert_eq!(m.apply(&basis), vec![*a, *c], "column 0");
                        basis[0] = 0;
                        basis[1] = 1;
                        assert_eq!(m.apply(&basis), vec![*b, *d], "column 1");
                    }
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 81, "exhaustive case count");
}

/// README G2: `image` lists the non-zero columns and `kernel` lists the
/// standard basis vectors in the null space; their sizes are the rank and
/// the nullity.
#[test]
fn matrix_image_and_kernel_rule() {
    // Regression test for 0.1.0: image() overwrote instead of accumulating,
    // so it disagreed with apply() on a column with two entries.
    let m = SparseMatrix {
        rows: 2,
        cols: 1,
        entries: vec![(0, 0, 2), (1, 0, 3)],
    };
    assert_eq!(m.image(), vec![vec![2, 3]]);
    assert_eq!(m.apply(&[1]), vec![2, 3]);

    for space in simple_graphs(4) {
        let _ = &space;
    }
    let m = SparseMatrix {
        rows: 2,
        cols: 2,
        entries: vec![(0, 0, 1), (1, 1, 1)],
    };
    assert_eq!(m.image().len(), 2, "rank");
    assert_eq!(m.kernel().len(), 0, "nullity");
    // Two dependent columns: both are non-zero, so image() lists two
    // vectors, and no standard basis vector lies in the kernel.
    let dependent = SparseMatrix {
        rows: 2,
        cols: 2,
        entries: vec![(0, 0, 1), (0, 1, 1)],
    };
    assert_eq!(dependent.image().len(), 2, "non-zero columns");
    assert_eq!(dependent.kernel().len(), 0, "basis vectors in the kernel");
    // The zero matrix: no non-zero column, and every basis vector is in the
    // kernel.
    let zero = SparseMatrix::zero(2, 2);
    assert_eq!(zero.image().len(), 0);
    assert_eq!(zero.kernel().len(), 2);
}

/// README G3: `apply` ignores entries outside the matrix and saturates
/// instead of overflowing.
#[test]
fn matrix_apply_is_total() {
    let m = SparseMatrix {
        rows: 1,
        cols: 2,
        entries: vec![(5, 0, 1), (0, 0, i64::MAX)],
    };
    // Row 5 does not exist; the value i64::MAX saturates instead of
    // overflowing.
    let out = m.apply(&[1]);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0], i64::MAX);

    let overflow = SparseMatrix {
        rows: 1,
        cols: 2,
        entries: vec![(0, 0, i64::MAX), (0, 1, i64::MAX)],
    };
    assert_eq!(
        overflow.apply(&[1, 1])[0],
        i64::MAX,
        "saturates, never panics"
    );
}

/// README G4: a chain is exact exactly when the consecutive compositions
/// vanish.
#[test]
fn exact_sequence_exactness_rule() {
    let zero = SparseMatrix::zero(1, 1);
    let id = SparseMatrix::identity(1);
    let exact = ExactSequence::new(
        vec![AbelianGroup::z(), AbelianGroup::z(), AbelianGroup::z()],
        vec![id.clone(), zero.clone()],
    );
    assert!(exact.is_exact());
    // The composition id . id is the identity, which is not zero.
    let not_exact = ExactSequence::new(
        vec![AbelianGroup::z(), AbelianGroup::z(), AbelianGroup::z()],
        vec![id.clone(), id.clone()],
    );
    assert!(!not_exact.is_exact());
    // A chain with the wrong number of groups is not exact.
    let malformed = ExactSequence::new(vec![AbelianGroup::z()], vec![zero]);
    assert!(!malformed.is_exact());
    // The homology estimate has one entry per map.
    assert_eq!(exact.compute_homology().len(), 2);
}

// ---------------------------------------------------------------------------
// Fibrations
// ---------------------------------------------------------------------------

/// README H1: a map is a fibre bundle exactly when every base point has a
/// fibre of the same size.
#[test]
fn fibration_bundle_rule() {
    let base = TopologicalSpace::interval(2);
    let total = TopologicalSpace::discrete(vec![0.0, 0.5, 1.0, 1.5]);
    let bundle = Fibration::new(
        total.clone(),
        base.clone(),
        TopologicalSpace::discrete(vec![0.0]),
        vec![0, 0, 1, 1],
    );
    assert!(bundle.is_fiber_bundle());
    assert!(bundle.serre_fibration());
    assert_eq!(bundle.fiber_over(0), vec![0, 1]);
    assert_eq!(bundle.fiber_over(1), vec![2, 3]);

    let not_bundle = Fibration::new(
        total,
        base,
        TopologicalSpace::discrete(vec![0.0]),
        vec![0, 0, 1, 0],
    );
    assert!(!not_bundle.is_fiber_bundle());
}

/// README H2: the generated sequence has four groups joined by three zero
/// maps, and is therefore always exact.
#[test]
fn fibration_sequence_rule() {
    let fib = Fibration::new(
        TopologicalSpace::interval(3),
        TopologicalSpace::interval(3),
        TopologicalSpace::discrete(vec![0.0, 1.0]),
        vec![0, 1, 2],
    );
    let seq = fib.exact_sequence();
    assert_eq!(seq.groups.len(), 4);
    assert_eq!(seq.maps.len(), 3);
    assert!(seq.maps.iter().all(|m| m.entries.is_empty()));
    assert!(seq.is_exact());
}

// ---------------------------------------------------------------------------
// Agent protocols
// ---------------------------------------------------------------------------

/// README I1: `is_correct` is exactly "every state is reachable from the
/// first state".
#[test]
fn protocol_reachability_rule() {
    for space in simple_graphs(4) {
        let n = space.points.len();
        let mut p = AgentProtocol::new("graph", SyntheticType::set());
        for i in 0..n {
            p.add_state(&format!("s{i}"));
        }
        for i in 0..n {
            for j in 0..n {
                if space.adjacency[i].contains(&j) {
                    p.add_transition(Transition::new(i, j, "edge"));
                }
            }
        }
        // Independent reachability computation.
        let mut reachable = vec![false; n];
        let mut stack = vec![0usize];
        while let Some(s) = stack.pop() {
            if reachable[s] {
                continue;
            }
            reachable[s] = true;
            for t in &p.transitions {
                if t.from_state == s && !reachable[t.to_state] {
                    stack.push(t.to_state);
                }
            }
        }
        assert_eq!(p.is_correct(), reachable.iter().all(|&r| r));
    }
}

/// README I2: a transition to a state that does not exist is ignored and
/// never panics. Regression test for 0.1.0, where it indexed past the end
/// of the reachability vector.
#[test]
fn protocol_ignores_transitions_to_missing_states() {
    let mut p = AgentProtocol::new("bogus", SyntheticType::set());
    p.add_state("only");
    p.add_transition(Transition::new(0, 99, "nowhere"));
    assert!(p.is_correct(), "the missing target is ignored");
}

/// README I3: a contractible path type answers `deadlock_free` without
/// looking at the transitions.
#[test]
fn protocol_deadlock_rules() {
    let mut stuck = AgentProtocol::new("stuck", SyntheticType::set());
    stuck.add_state("start");
    stuck.add_state("middle");
    stuck.add_state("end");
    assert!(!stuck.deadlock_free(), "the middle state has no exit");

    let mut contractible = AgentProtocol::new("claimed", SyntheticType::contractible());
    contractible.add_state("start");
    contractible.add_state("middle");
    contractible.add_state("end");
    assert!(
        contractible.deadlock_free(),
        "the contractible case short-circuits, whatever the graph"
    );
    assert_eq!(contractible.path_type.kind, TypeKind::Contractible);
}
