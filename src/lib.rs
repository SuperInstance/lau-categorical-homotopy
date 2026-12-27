#![deny(unsafe_code)]
#![warn(missing_docs)]
//! # lau-categorical-homotopy
//!
//! A teaching-scale model of homotopy type theory for agent communication
//! protocols: finite 1-complexes, polyline paths, linear homotopies, path
//! classes, and the algebraic scaffolding (finitely generated abelian groups,
//! sparse integer matrices, exact sequences) that sits beside them.
//!
//! The crate documentation is the README, reproduced below. It carries the
//! definitions, the theorems this code actually proves, the worked examples
//! with hand-checkable numbers, and the limitations of the current release.
#![doc = include_str!("../README.md")]

use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Absolute tolerance used when the crate compares two coordinates for
/// equality.
///
/// Two coordinates `a` and `b` are treated as equal when `|a - b| < EPSILON`.
/// The comparison is strict: a difference of exactly `EPSILON` is not equality.
pub const EPSILON: f64 = 1e-9;

// ---------------------------------------------------------------------------
// 1. TopologicalSpace
// ---------------------------------------------------------------------------

/// A finite 1-dimensional simplicial complex: vertices with coordinates plus
/// an adjacency list.
///
/// # Conventions
///
/// * `points[i]` is the coordinate of vertex `i`.
/// * `adjacency[i]` lists the indices of the vertices adjacent to `i`.
/// * An undirected edge is expected to be listed twice, once from each end.
///   [`euler_characteristic`](Self::euler_characteristic) relies on that
///   convention.
/// * Malformed adjacency (a row shorter than `points`, or a neighbour index
///   outside `0..points.len()`) is ignored by the graph queries. No graph
///   query in this crate panics on malformed input.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::TopologicalSpace;
///
/// let circle = TopologicalSpace::circle(6);
/// assert_eq!(circle.points.len(), 6);
/// assert_eq!(circle.euler_characteristic(), 0);
/// assert_eq!(circle.connected_components().len(), 1);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopologicalSpace {
    /// Coordinates of the vertices, indexed by vertex number.
    pub points: Vec<f64>,
    /// Adjacency list: `adjacency[i]` lists the vertex indices adjacent to
    /// vertex `i`.
    pub adjacency: Vec<Vec<usize>>,
}

impl TopologicalSpace {
    /// Build a space from explicit vertex coordinates and an adjacency list.
    ///
    /// No validation is performed; see the type-level documentation for how
    /// malformed adjacency is treated.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// // Two vertices joined by one edge.
    /// let s = TopologicalSpace::new(vec![0.0, 1.0], vec![vec![1], vec![0]]);
    /// assert!(s.contractible());
    /// assert_eq!(s.euler_characteristic(), 1);
    /// ```
    pub fn new(points: Vec<f64>, adjacency: Vec<Vec<usize>>) -> Self {
        Self { points, adjacency }
    }

    /// Build a discrete space: `n` vertices and no edges.
    ///
    /// A discrete space with `n` vertices has exactly `n` connected
    /// components and is contractible only when `n == 1`: the empty space
    /// has no component at all.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]);
    /// assert_eq!(s.connected_components().len(), 3);
    /// assert!(!s.contractible());
    /// ```
    pub fn discrete(points: Vec<f64>) -> Self {
        let n = points.len();
        Self {
            points,
            adjacency: vec![vec![]; n],
        }
    }

    /// Build a 1-D circle sampled with `n` equally-spaced points in `[0, 1)`.
    ///
    /// `n` is clamped to at least 3, so `circle(0)`, `circle(1)` and
    /// `circle(2)` all return the same 3-vertex circle.
    ///
    /// Vertex `i` has coordinate `i / n` and is adjacent to `(i + n - 1) % n`
    /// and `(i + 1) % n`. The result has `n` vertices and `n` edges, one
    /// connected component, Euler characteristic 0, and is not contractible.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::circle(8);
    /// assert_eq!(s.points.len(), 8);
    /// assert_eq!(s.euler_characteristic(), 0);
    /// assert!(!s.contractible());
    /// ```
    pub fn circle(n: usize) -> Self {
        let n = n.max(3);
        let points: Vec<f64> = (0..n).map(|i| i as f64 / n as f64).collect();
        let adjacency: Vec<Vec<usize>> = (0..n)
            .map(|i| {
                vec![
                    (i + n - 1) % n, // predecessor
                    (i + 1) % n,     // successor
                ]
            })
            .collect();
        Self { points, adjacency }
    }

    /// Build a line segment `[0, 1]` sampled with `n` points.
    ///
    /// `n` is clamped to at least 2. Vertex `i` has coordinate
    /// `i / (n - 1)` and is adjacent to `i - 1` and `i + 1` when they
    /// exist. The result has `n` vertices, `n - 1` edges, one connected
    /// component, Euler characteristic 1, and is contractible.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::interval(5);
    /// assert_eq!(s.points.len(), 5);
    /// assert_eq!(s.euler_characteristic(), 1);
    /// assert!(s.contractible());
    /// ```
    pub fn interval(n: usize) -> Self {
        let n = n.max(2);
        let points: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
        let adjacency: Vec<Vec<usize>> = (0..n)
            .map(|i| {
                let mut adj = Vec::new();
                if i > 0 {
                    adj.push(i - 1);
                }
                if i + 1 < n {
                    adj.push(i + 1);
                }
                adj
            })
            .collect();
        Self { points, adjacency }
    }

    /// Connected components, found by an iterative depth-first search.
    ///
    /// The result lists the vertex indices of each component in ascending
    /// order; the components themselves are ordered by their smallest vertex
    /// index. A vertex with no adjacency row is an isolated component.
    ///
    /// Neighbour indices outside `0..points.len()` are ignored. A space with
    /// no vertices has no components.
    ///
    /// Cost: `O(V + E)` time and `O(V)` extra space.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]);
    /// assert_eq!(s.connected_components(), vec![vec![0], vec![1], vec![2]]);
    /// ```
    pub fn connected_components(&self) -> Vec<Vec<usize>> {
        let n = self.points.len();
        let mut visited = vec![false; n];
        let mut components = Vec::new();
        for start in 0..n {
            if visited[start] {
                continue;
            }
            let mut comp = Vec::new();
            let mut stack = vec![start];
            while let Some(v) = stack.pop() {
                if visited[v] {
                    continue;
                }
                visited[v] = true;
                comp.push(v);
                if let Some(neighbours) = self.adjacency.get(v) {
                    for &u in neighbours {
                        if u < n && !visited[u] {
                            stack.push(u);
                        }
                    }
                }
            }
            comp.sort_unstable();
            components.push(comp);
        }
        components
    }

    /// Whether the space is contractible in this model's sense.
    ///
    /// A space is contractible here iff it has exactly one connected component
    /// *and* its adjacency graph has no cycle, i.e. the component is a tree.
    /// The empty space and any space with two or more components are not
    /// contractible.
    ///
    /// The cycle test is a depth-first search that reports a cycle when it
    /// reaches an already-visited vertex that is not the vertex it came from.
    /// A self-loop is a cycle, so a single vertex with a self-loop is not
    /// contractible. A duplicated adjacency entry (two parallel edges) is
    /// *not* reported as a cycle.
    ///
    /// Cost: `O(V + E)` time and `O(V)` extra space.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// assert!(TopologicalSpace::interval(4).contractible());
    /// assert!(!TopologicalSpace::circle(4).contractible());
    /// ```
    pub fn contractible(&self) -> bool {
        if self.connected_components().len() != 1 {
            return false;
        }
        // Check acyclicity via DFS cycle detection.
        let n = self.points.len();
        let mut visited = vec![false; n];
        let mut stack: Vec<(usize, Option<usize>)> = vec![(0, None)];
        while let Some((v, parent)) = stack.pop() {
            if visited[v] {
                continue;
            }
            visited[v] = true;
            if let Some(neighbours) = self.adjacency.get(v) {
                for &u in neighbours {
                    if u >= n {
                        continue; // ignore malformed entries
                    }
                    if Some(u) == parent {
                        continue;
                    }
                    if visited[u] {
                        return false; // cycle
                    }
                    stack.push((u, Some(v)));
                }
            }
        }
        true
    }

    /// Euler characteristic `chi = V - E` of the 1-complex.
    ///
    /// The implementation computes `V - (sum of adjacency row lengths) / 2`
    /// with integer division. When the adjacency list is symmetric — every
    /// undirected edge listed from both ends — the halved sum is the edge
    /// count `E` and the result is the usual Euler characteristic. An
    /// asymmetric adjacency list gives a different (documented) number, and a
    /// total adjacency sum that is odd is rounded down.
    ///
    /// Cost: `O(V)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// assert_eq!(TopologicalSpace::interval(5).euler_characteristic(), 1);
    /// assert_eq!(TopologicalSpace::circle(5).euler_characteristic(), 0);
    /// assert_eq!(TopologicalSpace::discrete(vec![0.0, 1.0]).euler_characteristic(), 2);
    /// ```
    pub fn euler_characteristic(&self) -> i32 {
        let v = self.points.len() as i32;
        let half_e: i32 = self
            .adjacency
            .iter()
            .map(|adj| adj.len() as i32)
            .sum::<i32>()
            / 2;
        v - half_e
    }

    /// Topological dimension of the complex.
    ///
    /// The complex is 1-dimensional as soon as one vertex has a neighbour,
    /// and 0-dimensional when no vertex has one (including the empty space).
    ///
    /// Cost: `O(V)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// assert_eq!(TopologicalSpace::interval(3).dimension(), 1);
    /// assert_eq!(TopologicalSpace::discrete(vec![0.0, 1.0]).dimension(), 0);
    /// ```
    pub fn dimension(&self) -> usize {
        if self.adjacency.iter().any(|a| !a.is_empty()) {
            1
        } else {
            0
        }
    }

    /// Index of the vertex whose coordinate is closest to `x`.
    ///
    /// Ties are broken by the lowest vertex index. Vertices whose distance to
    /// `x` is not a finite number (a `NaN` coordinate) are skipped.
    ///
    /// This function never panics. When there is no comparable vertex — the
    /// space is empty, `x` is `NaN`, or every coordinate is `NaN` — it
    /// returns `0`. Use [`try_nearest`](Self::try_nearest) to tell "no
    /// answer" apart from "vertex 0".
    ///
    /// Cost: `O(V)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::interval(3); // 0.0, 0.5, 1.0
    /// assert_eq!(s.nearest(0.4), 1);
    /// assert_eq!(s.nearest(f64::NAN), 0);
    /// ```
    pub fn nearest(&self, x: f64) -> usize {
        self.try_nearest(x).unwrap_or_default()
    }

    /// Fallible form of [`nearest`](Self::nearest).
    ///
    /// Returns `None` when `x` is not a number, when the space has no
    /// vertices, or when every vertex coordinate is `NaN`.
    ///
    /// Cost: `O(V)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::TopologicalSpace;
    ///
    /// let s = TopologicalSpace::interval(3);
    /// assert_eq!(s.try_nearest(0.9), Some(2));
    /// assert_eq!(s.try_nearest(f64::NAN), None);
    /// assert_eq!(TopologicalSpace::discrete(vec![]).try_nearest(0.0), None);
    /// ```
    pub fn try_nearest(&self, x: f64) -> Option<usize> {
        if x.is_nan() || self.points.is_empty() {
            return None;
        }
        let mut best: Option<(usize, f64)> = None;
        for (i, &p) in self.points.iter().enumerate() {
            let d = (p - x).abs();
            if !d.is_finite() {
                continue;
            }
            match best {
                Some((_, best_d)) if d < best_d => best = Some((i, d)),
                Some(_) => {}
                None => best = Some((i, d)),
            }
        }
        best.map(|(i, _)| i)
    }
}

// ---------------------------------------------------------------------------
// 2. Path
// ---------------------------------------------------------------------------

/// A path in a space, represented as a polyline of sampled coordinates.
///
/// A path with `k` samples is the piecewise-linear map that walks the
/// segments between consecutive samples. The first sample is the start
/// (`t = 0`), the last is the end (`t = 1`).
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::Path;
///
/// let p = Path::new(vec![0.0, 0.5, 1.0]);
/// assert_eq!(p.start(), 0.0);
/// assert_eq!(p.end(), 1.0);
/// assert!((p.evaluate(0.5) - 0.5).abs() < 1e-9);
/// assert!((p.length() - 1.0).abs() < 1e-9);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Path {
    /// Sampled coordinates of the polyline, in traversal order.
    pub points: Vec<f64>,
}

impl Path {
    /// Build a path from its sampled coordinates.
    ///
    /// An empty `points` vector is allowed; see [`evaluate`](Self::evaluate)
    /// and [`start`](Self::start) for what the empty path does.
    pub fn new(points: Vec<f64>) -> Self {
        Self { points }
    }

    /// A constant path at `x`, sampled `n` times.
    ///
    /// `n` is clamped to at least 2, so `constant(x, 0)` and
    /// `constant(x, 1)` both give two samples.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::Path;
    ///
    /// let c = Path::constant(3.0, 4);
    /// assert_eq!(c.points.len(), 4);
    /// assert_eq!(c.length(), 0.0);
    /// ```
    pub fn constant(x: f64, n: usize) -> Self {
        Self {
            points: vec![x; n.max(2)],
        }
    }

    /// Coordinate of the first sample, or `0.0` for an empty path.
    pub fn start(&self) -> f64 {
        self.points.first().copied().unwrap_or(0.0)
    }

    /// Coordinate of the last sample, or `0.0` for an empty path.
    pub fn end(&self) -> f64 {
        self.points.last().copied().unwrap_or(0.0)
    }

    /// Evaluate the path at parameter `t` by linear interpolation.
    ///
    /// `t` is clamped to `[0, 1]`. A path with no samples evaluates to
    /// `0.0`; a path with one sample evaluates to that sample everywhere.
    /// Otherwise the samples are interpolated evenly: sample `i` is reached
    /// at `t = i / (k - 1)` for `k` samples.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::Path;
    ///
    /// let p = Path::new(vec![0.0, 1.0, 2.0]);
    /// assert!((p.evaluate(0.25) - 0.5).abs() < 1e-9);
    /// assert!((p.evaluate(2.0) - 2.0).abs() < 1e-9); // clamped
    /// ```
    pub fn evaluate(&self, t: f64) -> f64 {
        let n = self.points.len();
        if n == 0 {
            return 0.0;
        }
        if n == 1 {
            return self.points[0];
        }
        let t = t.clamp(0.0, 1.0);
        let scaled = t * (n - 1) as f64;
        let i = scaled.floor() as usize;
        let frac = scaled - i as f64;
        if i + 1 >= n {
            return self.points[n - 1];
        }
        self.points[i] * (1.0 - frac) + self.points[i + 1] * frac
    }

    /// Concatenate two paths: traverse `self` and then `other`.
    ///
    /// Returns `None` unless the end of `self` and the start of `other`
    /// agree, that is unless `|self.end() - other.start()| < EPSILON`. On
    /// success the first sample of `other` is dropped, because it repeats the
    /// junction point.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::Path;
    ///
    /// let a = Path::new(vec![0.0, 1.0]);
    /// let b = Path::new(vec![1.0, 2.0]);
    /// assert_eq!(a.concat(&b).unwrap().points, vec![0.0, 1.0, 2.0]);
    /// assert!(a.concat(&Path::new(vec![2.0, 3.0])).is_none());
    /// ```
    pub fn concat(&self, other: &Path) -> Option<Path> {
        if (self.end() - other.start()).abs() >= EPSILON {
            return None;
        }
        let mut pts = self.points.clone();
        // skip first point of other (same as last of self)
        if other.points.len() > 1 {
            pts.extend_from_slice(&other.points[1..]);
        }
        Some(Path::new(pts))
    }

    /// Reverse the path: the sample order is reversed, coordinates unchanged.
    ///
    /// Cost: `O(k)` time and space for `k` samples.
    pub fn reverse(&self) -> Path {
        Path::new(self.points.iter().rev().copied().collect())
    }

    /// Resample the path at `n` equidistant parameter values.
    ///
    /// The result is the list of `evaluate(i / (n - 1))` for
    /// `i = 0..n`, so it has the same endpoints as the original path. When
    /// `n <= 1` the result is the constant path at the start of the path,
    /// with two samples.
    ///
    /// Cost: `O(n)` time and space.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::Path;
    ///
    /// let r = Path::new(vec![0.0, 2.0]).reparametrize(5);
    /// assert_eq!(r.points.len(), 5);
    /// assert!((r.evaluate(0.5) - 1.0).abs() < 1e-9);
    /// ```
    pub fn reparametrize(&self, n: usize) -> Path {
        if n <= 1 {
            return Path::constant(self.start(), 2);
        }
        let pts: Vec<f64> = (0..n)
            .map(|i| self.evaluate(i as f64 / (n - 1) as f64))
            .collect();
        Path::new(pts)
    }

    /// Total arc length: the sum of the absolute differences between
    /// consecutive samples.
    ///
    /// Cost: `O(k)` time for `k` samples. An empty or single-sample path has
    /// length `0.0`.
    pub fn length(&self) -> f64 {
        self.points.windows(2).map(|w| (w[1] - w[0]).abs()).sum()
    }
}

// ---------------------------------------------------------------------------
// 3. Homotopy
// ---------------------------------------------------------------------------

/// A deformation between two paths with the same endpoints.
///
/// The deformation is the straight-line interpolation between the two paths:
/// `intermediate(t)` is the path whose `i`-th sample is
/// `(1 - t) * from[i] + t * to[i]`, after both paths are resampled to
/// `steps` points.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{Homotopy, Path};
///
/// let h = Homotopy::new(Path::new(vec![0.0, 0.5, 1.0]), Path::new(vec![0.0, 0.8, 1.0]), 10);
/// assert!(h.is_valid());
/// assert!((h.intermediate(0.0).start() - 0.0).abs() < 1e-9);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Homotopy {
    /// The path at deformation parameter `t = 0`.
    pub from_path: Path,
    /// The path at deformation parameter `t = 1`.
    pub to_path: Path,
    /// Number of samples used by the interpolation. At least 2.
    pub steps: usize,
}

impl Homotopy {
    /// Build a deformation from `from` to `to`, sampled at `steps` points.
    ///
    /// `steps` is clamped to at least 2.
    pub fn new(from: Path, to: Path, steps: usize) -> Self {
        Self {
            from_path: from,
            to_path: to,
            steps: steps.max(2),
        }
    }

    /// The path at deformation parameter `t`.
    ///
    /// Both endpoint paths are resampled to `steps` points and blended
    /// pointwise: sample `i` is `(1 - t) * from[i] + t * to[i]`. `t` is
    /// clamped to `[0, 1]`, so `intermediate(0)` is the resampled
    /// `from_path` and `intermediate(1)` the resampled `to_path`.
    ///
    /// Cost: `O(steps)` time and space.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{Homotopy, Path};
    ///
    /// let h = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 0.0]), 3);
    /// let mid = h.intermediate(0.5);
    /// assert_eq!(mid.points.len(), 3);
    /// // The first path resampled to 3 points is [0.0, 0.5, 1.0], the second
    /// // is [0.0, 0.0, 0.0]; the midpoint blends them.
    /// assert!((mid.points[1] - 0.25).abs() < 1e-9);
    /// ```
    pub fn intermediate(&self, t: f64) -> Path {
        let n = self.steps;
        let from = self.from_path.reparametrize(n);
        let to = self.to_path.reparametrize(n);
        let t = t.clamp(0.0, 1.0);
        let pts: Vec<f64> = (0..n)
            .map(|i| from.points[i] * (1.0 - t) + to.points[i] * t)
            .collect();
        Path::new(pts)
    }

    /// Whether the two endpoint paths agree at both ends.
    ///
    /// A deformation is valid when the start coordinates of `from_path` and
    /// `to_path` agree, and their end coordinates agree, each within
    /// `EPSILON`.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{Homotopy, Path};
    ///
    /// let good = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 1.0]), 4);
    /// assert!(good.is_valid());
    /// let bad = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 3.0]), 4);
    /// assert!(!bad.is_valid());
    /// ```
    pub fn is_valid(&self) -> bool {
        let start_ok = (self.from_path.start() - self.to_path.start()).abs() < EPSILON;
        let end_ok = (self.from_path.end() - self.to_path.end()).abs() < EPSILON;
        start_ok && end_ok
    }

    /// Whether the deformation keeps its endpoints fixed.
    ///
    /// This is the same test as [`is_valid`](Self::is_valid): the endpoints of
    /// `from_path` and `to_path` are equal, so the whole family keeps them
    /// fixed.
    pub fn endpoint_preserving(&self) -> bool {
        self.is_valid()
    }

    /// Whether the deformation is relative to a subspace.
    ///
    /// The deformation is relative to `subspace` when it is
    /// [`is_valid`](Self::is_valid) and no point of the subspace that lies
    /// on `from_path` is moved by the deformation. The check is made on the
    /// samples of the two paths: when the paths have the same number of
    /// samples, sample `i` of `from_path` must equal sample `i` of
    /// `to_path`; when they differ in length, the sample of `from_path`
    /// must occur somewhere in `to_path`.
    ///
    /// Points of the subspace that the path never visits are vacuously held
    /// fixed. The comparison is made within `EPSILON`.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{Homotopy, Path};
    ///
    /// let h = Homotopy::new(Path::new(vec![0.0, 0.5, 1.0]), Path::new(vec![0.0, 0.8, 1.0]), 10);
    /// assert!(h.relative(&[0.0, 1.0])); // endpoints are held fixed
    /// assert!(!h.relative(&[0.5])); // the middle sample moves
    /// ```
    pub fn relative(&self, subspace: &[f64]) -> bool {
        if !self.is_valid() {
            return false;
        }
        if subspace.is_empty() {
            return true;
        }
        let same_length = self.from_path.points.len() == self.to_path.points.len();
        for (i, &x) in self.from_path.points.iter().enumerate() {
            let in_subspace = subspace.iter().any(|&s| (s - x).abs() < EPSILON);
            if !in_subspace {
                continue;
            }
            let held = if same_length {
                (self.to_path.points[i] - x).abs() < EPSILON
            } else {
                self.to_path.points.iter().any(|&y| (y - x).abs() < EPSILON)
            };
            if !held {
                return false;
            }
        }
        true
    }
}

// ---------------------------------------------------------------------------
// 4. FundamentalGroupoid
// ---------------------------------------------------------------------------

/// Path classes of a space, together with the operations of a groupoid.
///
/// The class table has one entry per ordered pair of base points. A path is
/// assigned the class of the ordered pair of vertices nearest to its two
/// ends; in a space that is not contractible the class id is additionally
/// offset by the absolute winding number of the path, so that paths that wind
/// around the reference point receive different ids.
///
/// # Limitations
///
/// This is a finite bookkeeping device, not the fundamental groupoid of the
/// space in the category-theoretic sense:
///
/// * the class table only contains pairs of *base points*; a path whose ends
///   are nearest to other vertices is given the class id `0`;
/// * the winding offset uses the absolute value of the winding number, so a
///   path winding once in each direction shares a class;
/// * the class ids of the offset scheme are not closed under
///   [`compose`](Self::compose), which only composes ids of the class
///   table itself.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{FundamentalGroupoid, TopologicalSpace};
///
/// let fg = FundamentalGroupoid::new(TopologicalSpace::interval(5), vec![0, 4]);
/// assert!(fg.is_simply_connected());
/// assert_eq!(fg.fundamental_group(0).len(), 1);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FundamentalGroupoid {
    /// The space whose paths are classified.
    pub space: TopologicalSpace,
    /// The vertex indices used as objects of the groupoid.
    pub base_points: Vec<usize>,
    /// Pre-computed homotopy classes: maps (start_idx, end_idx) → class_id.
    #[serde(skip)]
    classes: HashMap<(usize, usize), usize>,
    #[serde(skip)]
    next_class: usize,
}

impl FundamentalGroupoid {
    /// Build the class table for `space` over `base_points`.
    ///
    /// One class is created for each ordered pair of base points, including
    /// the pairs `(a, a)` that stand for the constant path at `a`. Cost:
    /// `O(B^2)` time and space for `B` base points.
    pub fn new(space: TopologicalSpace, base_points: Vec<usize>) -> Self {
        let mut fg = Self {
            space,
            base_points,
            classes: HashMap::new(),
            next_class: 0,
        };
        fg.build_classes();
        fg
    }

    fn build_classes(&mut self) {
        // For each pair of base points, create a homotopy class.
        // If the space is contractible (tree), all paths between the same pair of
        // points are homotopic, so exactly one class per ordered pair.
        // If the space has cycles, we assign one class per pair for simplicity
        // (full implementation would track winding numbers).
        for &a in &self.base_points {
            for &b in &self.base_points {
                let key = (a, b);
                if !self.classes.contains_key(&key) {
                    let id = self.next_class;
                    self.next_class += 1;
                    self.classes.insert(key, id);
                }
            }
        }
        // Also handle (a, a) — the identity/constant path.
        for &a in &self.base_points {
            let key = (a, a);
            if !self.classes.contains_key(&key) {
                let id = self.next_class;
                self.next_class += 1;
                self.classes.insert(key, id);
            }
        }
    }

    /// The class id assigned to `path`.
    ///
    /// The path is assigned the class of the ordered pair of vertices nearest
    /// to its start and end. In a contractible space that is the only rule:
    /// every path between the same two vertices shares a class. In a space
    /// that is not contractible the id is offset by
    /// `|winding| * max(1, number of base points)`, where the winding number
    /// is the signed number of crossings of the coordinate `0.5` by the
    /// polyline. Because the absolute value is used, a path that winds once
    /// in each direction is given the same id as a path that winds once.
    ///
    /// When the nearest vertices are not base points the returned id is `0`,
    /// which may collide with the id of the constant-path class.
    ///
    /// Cost: `O(V + k)` time for `V` vertices and `k` path samples.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{FundamentalGroupoid, Path, TopologicalSpace};
    ///
    /// let fg = FundamentalGroupoid::new(TopologicalSpace::interval(10), vec![0, 9]);
    /// let a = Path::new(vec![0.0, 0.5, 1.0]);
    /// let b = Path::new(vec![0.0, 0.8, 1.0]);
    /// assert_eq!(fg.homotopy_class(&a), fg.homotopy_class(&b));
    /// ```
    pub fn homotopy_class(&self, path: &Path) -> usize {
        let s = self.space.nearest(path.start());
        let e = self.space.nearest(path.end());
        let key = (s, e);
        // For contractible spaces, all paths from s to e are homotopic.
        if self.space.contractible() {
            return *self.classes.get(&key).unwrap_or(&0);
        }
        // For non-contractible, we use winding heuristic.
        // Class is determined by (start, end, winding_number).
        // For simplicity we use just (start, end) and add winding offset.
        let base = *self.classes.get(&key).unwrap_or(&0);
        let winding = Self::winding_number(path);
        base + winding.unsigned_abs() as usize * self.base_points.len().max(1)
    }

    /// Simple winding number: signed crossings around 0.5.
    fn winding_number(path: &Path) -> i32 {
        let center = 0.5;
        let mut crossings = 0i32;
        for w in path.points.windows(2) {
            if (w[0] - center) * (w[1] - center) < 0.0 {
                if w[1] > w[0] {
                    crossings += 1;
                } else {
                    crossings -= 1;
                }
            }
        }
        crossings
    }

    /// Groupoid composition: compose the classes `class_a` and `class_b`.
    ///
    /// Returns `None` when either id is not in the class table, or when the
    /// two classes are not composable — that is, when the end of the first
    /// class is not the start of the second. On success the result is the
    /// class of the composed ordered pair.
    ///
    /// Cost: `O(B^2)` time for `B` base points, because the id-to-pair
    /// lookup scans the class table.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{FundamentalGroupoid, Path, TopologicalSpace};
    ///
    /// let space = TopologicalSpace::interval(5);
    /// let fg = FundamentalGroupoid::new(space.clone(), vec![0, 2, 4]);
    /// let c02 = fg.homotopy_class(&Path::new(vec![space.points[0], space.points[2]]));
    /// let c24 = fg.homotopy_class(&Path::new(vec![space.points[2], space.points[4]]));
    /// assert!(fg.compose(c02, c24).is_some());
    /// ```
    pub fn compose(&self, class_a: usize, class_b: usize) -> Option<usize> {
        // We look up which pairs correspond to these classes.
        let pair_a = self.class_to_pair(class_a)?;
        let pair_b = self.class_to_pair(class_b)?;
        // Composable: end of a == start of b.
        if pair_a.1 != pair_b.0 {
            return None;
        }
        let composed_key = (pair_a.0, pair_b.1);
        Some(*self.classes.get(&composed_key).unwrap_or(&class_a))
    }

    fn class_to_pair(&self, class: usize) -> Option<(usize, usize)> {
        for (&key, &id) in &self.classes {
            if id == class {
                return Some(key);
            }
        }
        None
    }

    /// The class of the reversed path.
    ///
    /// For a class in the class table the result is the class of the reversed
    /// ordered pair. For an id that is not in the class table the input is
    /// returned unchanged.
    pub fn inverse(&self, class: usize) -> usize {
        if let Some(pair) = self.class_to_pair(class) {
            let inv_key = (pair.1, pair.0);
            *self.classes.get(&inv_key).unwrap_or(&class)
        } else {
            class
        }
    }

    /// Whether a class is invertible.
    ///
    /// Every morphism of a groupoid is invertible, so this always returns
    /// `true`, including for ids that are not in the class table.
    pub fn is_invertible(&self, _class: usize) -> bool {
        true
    }

    /// The fundamental group at `base_point`: the automorphism classes.
    ///
    /// The result lists the ids of the classes whose ordered pair is
    /// `(base_point, base_point)`. The class table holds exactly one such
    /// pair per base point — the constant path — so the result has one
    /// element for every base point, whatever the space. The infinite
    /// fundamental group of a circle is *not* represented here.
    ///
    /// Cost: `O(B^2)` time for `B` base points.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{FundamentalGroupoid, TopologicalSpace};
    ///
    /// let fg = FundamentalGroupoid::new(TopologicalSpace::circle(8), vec![0]);
    /// assert_eq!(fg.fundamental_group(0).len(), 1);
    /// ```
    pub fn fundamental_group(&self, base_point: usize) -> Vec<usize> {
        let mut result = Vec::new();
        for (&key, &id) in &self.classes {
            if key.0 == base_point && key.1 == base_point {
                result.push(id);
            }
        }
        result
    }

    /// Whether the space is simply connected.
    ///
    /// In this model simple connectedness is decided by
    /// [`TopologicalSpace::contractible`](crate::TopologicalSpace::contractible):
    /// a space is simply connected here iff it is connected and acyclic. A
    /// circle is therefore not simply connected, and an interval is.
    pub fn is_simply_connected(&self) -> bool {
        self.space.contractible()
    }
}

// ---------------------------------------------------------------------------
// 5. HigherHomotopy
// ---------------------------------------------------------------------------

/// A 2-homotopy: a homotopy between two homotopies.
///
/// # Limitations
///
/// The two-parameter family [`intermediate`](Self::intermediate) is a
/// sampling device, not a genuine continuous map `(s, t) -> X`: it selects
/// one index of the sampled paths using `t` and then blends the two
/// homotopies at that index using `s`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HigherHomotopy {
    /// The first homotopy.
    pub h1: Homotopy,
    /// The second homotopy.
    pub h2: Homotopy,
}

impl HigherHomotopy {
    /// Build a 2-homotopy from two homotopies.
    pub fn new(h1: Homotopy, h2: Homotopy) -> Self {
        Self { h1, h2 }
    }

    /// Whether the two homotopies are compatible.
    ///
    /// Both homotopies must be valid, and the two paths they deform must have
    /// the same start and end coordinates, each within `EPSILON`.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{HigherHomotopy, Homotopy, Path};
    ///
    /// let a = Path::new(vec![0.0, 0.5, 1.0]);
    /// let b = Path::new(vec![0.0, 0.8, 1.0]);
    /// let hh = HigherHomotopy::new(
    ///     Homotopy::new(a.clone(), b.clone(), 10),
    ///     Homotopy::new(a, b, 10),
    /// );
    /// assert!(hh.is_valid());
    /// ```
    pub fn is_valid(&self) -> bool {
        self.h1.is_valid()
            && self.h2.is_valid()
            && (self.h1.from_path.start() - self.h2.from_path.start()).abs() < 1e-9
            && (self.h1.from_path.end() - self.h2.from_path.end()).abs() < 1e-9
            && (self.h1.to_path.start() - self.h2.to_path.start()).abs() < 1e-9
            && (self.h1.to_path.end() - self.h2.to_path.end()).abs() < 1e-9
    }

    /// One coordinate of the 2-parameter family at `(s, t)`.
    ///
    /// The two homotopies are evaluated at `t`, giving two paths; the
    /// coordinate at index `round(t * (n - 1))` — where `n` is the number
    /// of samples of those paths — is then blended between the first
    /// homotopy (`s = 0`) and the second (`s = 1`).
    ///
    /// The result is a single coordinate, not a path.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{HigherHomotopy, Homotopy, Path};
    ///
    /// let a = Path::new(vec![0.0, 0.5, 1.0]);
    /// let b = Path::new(vec![0.0, 0.8, 1.0]);
    /// let hh = HigherHomotopy::new(
    ///     Homotopy::new(a.clone(), b.clone(), 10),
    ///     Homotopy::new(a, b, 10),
    /// );
    /// assert!((hh.intermediate(0.0, 0.0) - 0.0).abs() < 1e-9);
    /// ```
    pub fn intermediate(&self, s: f64, t: f64) -> f64 {
        let p1 = self.h1.intermediate(t);
        let p2 = self.h2.intermediate(t);
        let n = p1.points.len().max(p2.points.len());
        let p1 = p1.reparametrize(n);
        let p2 = p2.reparametrize(n);
        let idx = ((t * (n as f64 - 1.0)).round() as usize).min(n - 1);
        p1.points[idx] * (1.0 - s) + p2.points[idx] * s
    }
}

// ---------------------------------------------------------------------------
// 6. HomotopyGroup — πₙ(X, x₀)
// ---------------------------------------------------------------------------

/// The `n`-th homotopy group of a space, as a list of representatives.
///
/// The representatives are coordinate vectors, and their meaning depends on
/// the dimension:
///
/// * dimension 0: one element per connected component, the component's
///   smallest vertex index stored as a one-element vector;
/// * dimension 1: one element per automorphism class of the fundamental
///   groupoid at the base point — which, in this model, is exactly one
///   element, the constant path;
/// * dimension 2 or more: one element, the zero vector of the dimension.
///
/// # Limitations
///
/// These are not the homotopy groups of the space. `pi_1` of a circle has
/// one element here, not the integers, and the group operation is the
/// componentwise sum of the representative vectors, which is a formal
/// placeholder rather than concatenation of loops.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{HomotopyGroup, TopologicalSpace};
///
/// let pi0 = HomotopyGroup::new(0, TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]), 0);
/// assert_eq!(pi0.order(), 3);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HomotopyGroup {
    /// The dimension `n` of the group.
    pub dimension: usize,
    /// The space the group is computed from.
    pub space: TopologicalSpace,
    /// The base point index.
    pub base_point: usize,
    /// Representatives of the elements, as coordinate vectors.
    pub elements: Vec<Vec<f64>>,
}

impl HomotopyGroup {
    /// Compute the `dimension`-th homotopy group of `space) at
    /// `base_point`.
    ///
    /// See the type documentation for what the representatives mean in each
    /// dimension.
    pub fn new(dimension: usize, space: TopologicalSpace, base_point: usize) -> Self {
        let mut hg = Self {
            dimension,
            space,
            base_point,
            elements: Vec::new(),
        };
        hg.compute_elements();
        hg
    }

    fn compute_elements(&mut self) {
        if self.dimension == 0 {
            // π₀: one element per connected component.
            let components = self.space.connected_components();
            self.elements = components
                .iter()
                .map(|c| vec![c.first().copied().unwrap_or(0) as f64])
                .collect();
        } else if self.dimension == 1 {
            // π₁: identity + generators.
            let fg = FundamentalGroupoid::new(self.space.clone(), vec![self.base_point]);
            let aut = fg.fundamental_group(self.base_point);
            self.elements = aut
                .iter()
                .enumerate()
                .map(|(i, _)| vec![i as f64])
                .collect();
        } else {
            // Higher: for our discrete spaces, trivial (just identity).
            self.elements = vec![vec![0.0; self.dimension]];
        }
    }

    /// The group operation: the componentwise sum of two representatives.
    ///
    /// When the two representatives have different lengths the first one is
    /// returned unchanged. Use [`try_group_operation`](Self::try_group_operation)
    /// to detect that case.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{HomotopyGroup, TopologicalSpace};
    ///
    /// let hg = HomotopyGroup::new(1, TopologicalSpace::circle(4), 0);
    /// assert_eq!(hg.group_operation(&[1.0], &[2.0]), vec![3.0]);
    /// ```
    pub fn group_operation(&self, a: &[f64], b: &[f64]) -> Vec<f64> {
        if a.len() != b.len() {
            return a.to_vec();
        }
        a.iter().zip(b.iter()).map(|(x, y)| x + y).collect()
    }

    /// Fallible form of [`group_operation`](Self::group_operation).
    ///
    /// Returns `None` when the two representatives have different lengths.
    pub fn try_group_operation(&self, a: &[f64], b: &[f64]) -> Option<Vec<f64>> {
        if a.len() != b.len() {
            return None;
        }
        Some(self.group_operation(a, b))
    }

    /// The identity element: the zero vector of the group's dimension.
    ///
    /// For dimension 0 the identity is the one-element vector `[0.0]`, which
    /// is the representative of the first connected component.
    pub fn identity(&self) -> Vec<f64> {
        vec![0.0; self.dimension.max(1)]
    }

    /// The inverse of a representative: its componentwise negation.
    pub fn inverse(&self, element: &[f64]) -> Vec<f64> {
        element.iter().map(|x| -x).collect()
    }

    /// The number of representatives, that is, the order of the group.
    pub fn order(&self) -> usize {
        self.elements.len()
    }
}

// ---------------------------------------------------------------------------
// 7. AbelianGroup
// ---------------------------------------------------------------------------

/// A finitely generated abelian group `Z^rank + Z/t_1 + Z/t_2 + ...`.
///
/// # Conventions
///
/// * `rank` is the number of free generators.
/// * `torsion` lists the orders of the cyclic summands. A summand of order
///   `0` denotes `Z/0 = Z`, which is infinite; see
///   [`order`](Self::order).
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::AbelianGroup;
///
/// assert_eq!(AbelianGroup::zn(5).order(), Some(5));
/// assert_eq!(AbelianGroup::z().order(), None);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AbelianGroup {
    /// The number of free generators.
    pub rank: usize,
    /// The orders of the cyclic summands.
    pub torsion: Vec<usize>,
}

impl AbelianGroup {
    /// Build the group `Z^rank + Z/t_1 + ...` from its free rank and its
    /// cyclic summand orders.
    pub fn new(rank: usize, torsion: Vec<usize>) -> Self {
        Self { rank, torsion }
    }

    /// The trivial group: one element.
    pub fn trivial() -> Self {
        Self {
            rank: 0,
            torsion: vec![],
        }
    }

    /// The infinite cyclic group `Z`.
    pub fn z() -> Self {
        Self {
            rank: 1,
            torsion: vec![],
        }
    }

    /// The cyclic group `Z/n`.
    ///
    /// For `n = 0` this is `Z/0 = Z`, the infinite cyclic group, whose
    /// order is `None`.
    pub fn zn(n: usize) -> Self {
        Self {
            rank: 0,
            torsion: vec![n],
        }
    }

    /// The order of the group, or `None` when it is infinite.
    ///
    /// The order is `None` when the free rank is positive, when a cyclic
    /// summand has order `0` (that summand is `Z`, hence infinite), or
    /// when the product of the summand orders overflows `usize`.
    ///
    /// Cost: `O(t)` time for `t` cyclic summands.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::AbelianGroup;
    ///
    /// assert_eq!(AbelianGroup::trivial().order(), Some(1));
    /// assert_eq!(AbelianGroup::zn(2).direct_sum(&AbelianGroup::zn(3)).order(), Some(6));
    /// assert_eq!(AbelianGroup::zn(0).order(), None);
    /// ```
    pub fn order(&self) -> Option<usize> {
        if self.rank > 0 {
            return None;
        }
        let mut o = 1usize;
        for &t in &self.torsion {
            if t == 0 {
                // Z/0 = Z is infinite.
                return None;
            }
            o = o.checked_mul(t)?;
        }
        Some(o)
    }

    /// Whether the group is trivial, that is, has exactly one element.
    pub fn is_trivial(&self) -> bool {
        self.rank == 0 && self.torsion.is_empty()
    }

    /// The direct sum of two groups.
    ///
    /// The free ranks are added and the cyclic summands are concatenated.
    pub fn direct_sum(&self, other: &AbelianGroup) -> AbelianGroup {
        let mut torsion = self.torsion.clone();
        torsion.extend_from_slice(&other.torsion);
        AbelianGroup {
            rank: self.rank + other.rank,
            torsion,
        }
    }
}

// ---------------------------------------------------------------------------
// 8. SparseMatrix
// ---------------------------------------------------------------------------

/// A sparse integer matrix, used to represent homomorphisms between groups.
///
/// The matrix is `rows` by `cols`; `entries` holds the non-zero
/// `(row, column, value)` triples. Entries whose row index is at least
/// `rows`, or whose column index is at least `cols`, are ignored by every
/// operation of this type: a malformed matrix is never a panic.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::SparseMatrix;
///
/// let m = SparseMatrix::identity(2);
/// assert_eq!(m.apply(&[3, 7]), vec![3, 7]);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SparseMatrix {
    /// Number of rows.
    pub rows: usize,
    /// Number of columns.
    pub cols: usize,
    /// The non-zero entries, as `(row, column, value)` triples.
    pub entries: Vec<(usize, usize, i64)>,
}

impl SparseMatrix {
    /// The `rows` by `cols` zero matrix.
    pub fn zero(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            entries: vec![],
        }
    }

    /// The `n` by `n` identity matrix.
    pub fn identity(n: usize) -> Self {
        Self {
            rows: n,
            cols: n,
            entries: (0..n).map(|i| (i, i, 1)).collect(),
        }
    }

    /// Apply the matrix to a vector.
    ///
    /// The result has `rows` entries; entry `r` is the sum over all stored
    /// entries in row `r` of `value * v[column]`. Columns beyond the end
    /// of `v` contribute nothing, and entries whose row index is at least
    /// `rows` are ignored.
    ///
    /// The accumulation is carried out in a wider integer type and saturated
    /// into `i64` at the end, so the result is the same in debug and release
    /// builds and no arithmetic overflow panics.
    ///
    /// Cost: `O(rows + entries)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::SparseMatrix;
    ///
    /// let m = SparseMatrix::identity(3);
    /// assert_eq!(m.apply(&[1, 2, 3]), vec![1, 2, 3]);
    /// assert_eq!(SparseMatrix::zero(2, 2).apply(&[1, 2]), vec![0, 0]);
    /// ```
    pub fn apply(&self, v: &[i64]) -> Vec<i64> {
        let mut acc = vec![0i128; self.rows];
        for &(r, c, val) in &self.entries {
            if r < self.rows && c < v.len() {
                acc[r] += (val as i128) * (v[c] as i128);
            }
        }
        acc.iter()
            .map(|&x| x.clamp(i64::MIN as i128, i64::MAX as i128) as i64)
            .collect()
    }

    /// The columns of the matrix that are not zero: a generating set of the
    /// image.
    ///
    /// The result holds one vector per non-zero column, each of length
    /// `rows`, and each equal to `apply` applied to the corresponding
    /// basis vector. The vectors span the image but are not all of it. Their
    /// number is the number of non-zero columns, which is an upper bound for
    /// the rank: two dependent columns are counted twice.
    ///
    /// Cost: `O(cols * (cols + entries))` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::SparseMatrix;
    ///
    /// let m = SparseMatrix::identity(2);
    /// assert_eq!(m.image(), vec![vec![1, 0], vec![0, 1]]);
    /// ```
    pub fn image(&self) -> Vec<Vec<i64>> {
        let mut img = Vec::new();
        for c in 0..self.cols {
            let mut basis = vec![0i64; self.cols];
            basis[c] = 1;
            let column = self.apply(&basis);
            if column.iter().any(|&x| x != 0) {
                img.push(column);
            }
        }
        img
    }

    /// The standard basis vectors that lie in the kernel.
    ///
    /// The result holds one vector per column of the matrix whose column is
    /// annihilated by the matrix. These vectors lie in the kernel, but they
    /// do not span it: their number is at most the nullity of the matrix and
    /// can be smaller, because a kernel vector that is not a standard basis
    /// vector is never listed.
    ///
    /// Cost: `O(cols * (cols + entries))` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::SparseMatrix;
    ///
    /// let m = SparseMatrix::identity(2);
    /// assert!(m.kernel().is_empty());
    /// ```
    pub fn kernel(&self) -> Vec<Vec<i64>> {
        let mut ker = Vec::new();
        for c in 0..self.cols {
            let mut basis = vec![0i64; self.cols];
            basis[c] = 1;
            let applied = self.apply(&basis);
            if applied.iter().all(|&x| x == 0) {
                ker.push(basis);
            }
        }
        ker
    }
}

// ---------------------------------------------------------------------------
// 9. ExactSequence
// ---------------------------------------------------------------------------

/// A chain of abelian groups joined by homomorphisms.
///
/// The chain is `groups[0] -> groups[1] -> ... -> groups[n]` with the maps
/// `maps[0], ..., maps[n - 1]` between consecutive groups. The chain is
/// exact when the image of every map is contained in the kernel of the next
/// one.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{AbelianGroup, ExactSequence, SparseMatrix};
///
/// let seq = ExactSequence::new(
///     vec![AbelianGroup::trivial(), AbelianGroup::z()],
///     vec![SparseMatrix::zero(1, 1)],
/// );
/// assert!(seq.is_exact());
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExactSequence {
    /// The groups of the chain, in order.
    pub groups: Vec<AbelianGroup>,
    /// The homomorphisms between consecutive groups.
    pub maps: Vec<SparseMatrix>,
}

impl ExactSequence {
    /// Build a chain from its groups and its maps.
    pub fn new(groups: Vec<AbelianGroup>, maps: Vec<SparseMatrix>) -> Self {
        Self { groups, maps }
    }

    /// Whether the chain is exact.
    ///
    /// The chain must have one more group than maps. For every pair of
    /// consecutive maps the composition is tested on the standard basis of
    /// the domain of the later map, which is enough because the composition
    /// is linear.
    ///
    /// The matrices are not required to be shape-compatible: a map whose
    /// column count differs from the row count of the next map is tested on
    /// the truncated overlap, and the test can then pass for a chain that is
    /// not exact in the intended sense.
    ///
    /// Cost: `O(sum over maps of cols * (cols + entries))` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{AbelianGroup, ExactSequence, SparseMatrix};
    ///
    /// let seq = ExactSequence::new(
    ///     vec![AbelianGroup::trivial(), AbelianGroup::trivial()],
    ///     vec![SparseMatrix::zero(1, 1)],
    /// );
    /// assert!(seq.is_exact());
    /// ```
    pub fn is_exact(&self) -> bool {
        if self.maps.len() + 1 != self.groups.len() {
            return false;
        }
        for i in 0..self.maps.len().saturating_sub(1) {
            // For each basis vector of the source of maps[i+1], compose maps[i] ∘ maps[i+1].
            let dim = self.maps[i + 1].cols;
            for c in 0..dim {
                let mut v = vec![0i64; dim];
                v[c] = 1;
                let intermediate = self.maps[i + 1].apply(&v);
                let result = self.maps[i].apply(&intermediate);
                if result.iter().any(|&x| x != 0) {
                    return false;
                }
            }
        }
        true
    }

    /// Dimension estimates for the homology groups of the chain.
    ///
    /// One number is produced per map. The number at position `i` is the
    /// number of standard basis vectors in the kernel of `maps[i]` minus the
    /// number of non-zero columns of `maps[i+1]`, saturated at zero; for the
    /// first position the rank of `groups[0]` is used in place of the kernel
    /// count of the first map, and for the last position the image count is
    /// taken as zero.
    ///
    /// These are counts, not homology groups. The kernel count only sees
    /// standard basis vectors and the image count only sees non-zero
    /// columns, so both can be wrong for a matrix with dependent columns or
    /// with a kernel that has no basis vector in it. The crate does not
    /// compute integral homology, and the numbers are not certified for
    /// chains whose matrices have mismatched shapes.
    ///
    /// Cost: `O(maps * (cols^2 + cols * entries))` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{AbelianGroup, ExactSequence, SparseMatrix};
    ///
    /// let seq = ExactSequence::new(
    ///     vec![AbelianGroup::z(), AbelianGroup::trivial()],
    ///     vec![SparseMatrix::zero(1, 1)],
    /// );
    /// assert_eq!(seq.compute_homology().len(), 1);
    /// ```
    pub fn compute_homology(&self) -> Vec<usize> {
        self.maps
            .iter()
            .enumerate()
            .map(|(i, _)| {
                let ker_dim = if i > 0 {
                    self.maps[i].kernel().len()
                } else {
                    self.groups.get(i).map(|g| g.rank).unwrap_or(0)
                };
                let img_dim = if i + 1 < self.maps.len() {
                    self.maps[i + 1].image().len()
                } else {
                    0
                };
                ker_dim.saturating_sub(img_dim)
            })
            .collect()
    }
}

// ---------------------------------------------------------------------------
// 10. Fibration
// ---------------------------------------------------------------------------

/// A map from a total space to a base space, together with a fibre.
///
/// `projection_map[i]` is the index of the base vertex that total vertex
/// `i` is sent to. The map is stored as a vector, so a total vertex without
/// an entry has no image; [`projection`](Self::projection) reports vertex
/// `0` for it.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{Fibration, TopologicalSpace};
///
/// let base = TopologicalSpace::interval(2);
/// let total = TopologicalSpace::discrete(vec![0.0, 0.5, 1.0, 1.5]);
/// let fib = Fibration::new(total, base, TopologicalSpace::discrete(vec![0.0]), vec![0, 0, 1, 1]);
/// assert!(fib.is_fiber_bundle());
/// assert_eq!(fib.fiber_over(0), vec![0, 1]);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Fibration {
    /// The total space.
    pub total_space: TopologicalSpace,
    /// The base space.
    pub base_space: TopologicalSpace,
    /// The fibre.
    pub fiber: TopologicalSpace,
    /// projection[i] maps point i of total → point index in base.
    projection_map: Vec<usize>,
}

impl Fibration {
    /// Build a fibration from its spaces and the projection map.
    ///
    /// No validation is performed; see the type documentation for how a
    /// projection map that is shorter than the total space is treated.
    pub fn new(
        total: TopologicalSpace,
        base: TopologicalSpace,
        fiber: TopologicalSpace,
        projection_map: Vec<usize>,
    ) -> Self {
        Self {
            total_space: total,
            base_space: base,
            fiber,
            projection_map,
        }
    }

    /// Project a point in the total space to the base space.
    ///
    /// A point beyond the end of the projection map has no image; the base
    /// vertex `0` is reported for it.
    pub fn projection(&self, point: usize) -> usize {
        self.projection_map.get(point).copied().unwrap_or(0)
    }

    /// The fibre over a base point: the total vertices mapped to it.
    ///
    /// The result is in ascending order of total vertex index.
    pub fn fiber_over(&self, base_point: usize) -> Vec<usize> {
        self.projection_map
            .iter()
            .enumerate()
            .filter(|(_, &b)| b == base_point)
            .map(|(i, _)| i)
            .collect()
    }

    /// The sequence of homotopy groups associated with the fibration.
    ///
    /// The sequence has four groups — the orders of `pi_0` to `pi_3` of the
    /// fibre — joined by three zero maps. Because every boundary map is zero,
    /// the sequence is always exact, and it records the shape of the fibre
    /// rather than any relation between the total space and the base space.
    ///
    /// Cost: `O(1)` in the number of vertices of the fibre.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{Fibration, TopologicalSpace};
    ///
    /// let fib = Fibration::new(
    ///     TopologicalSpace::interval(3),
    ///     TopologicalSpace::interval(3),
    ///     TopologicalSpace::discrete(vec![0.0]),
    ///     vec![0, 1, 2],
    /// );
    /// let seq = fib.exact_sequence();
    /// assert_eq!(seq.groups.len(), 4);
    /// assert!(seq.is_exact());
    /// ```
    pub fn exact_sequence(&self) -> ExactSequence {
        let n = 4; // simplified: π₀, π₁, π₂, π₃
        let groups: Vec<AbelianGroup> = (0..n)
            .map(|dim| {
                let hg = HomotopyGroup::new(dim, self.fiber.clone(), 0);
                AbelianGroup::new(hg.order(), vec![])
            })
            .collect();
        let maps = vec![SparseMatrix::zero(n, n); n - 1];
        ExactSequence::new(groups, maps)
    }

    /// Whether the map is a fibre bundle.
    ///
    /// In this discrete model the test is that every base vertex has a fibre
    /// of the same size. A base space with no vertices is vacuously a bundle.
    ///
    /// Cost: `O(V * B)` time for `V` total vertices and `B` base vertices.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{Fibration, TopologicalSpace};
    ///
    /// let fib = Fibration::new(
    ///     TopologicalSpace::discrete(vec![0.0, 0.5, 1.0, 1.5]),
    ///     TopologicalSpace::interval(2),
    ///     TopologicalSpace::discrete(vec![0.0]),
    ///     vec![0, 0, 1, 1],
    /// );
    /// assert!(fib.is_fiber_bundle());
    /// ```
    pub fn is_fiber_bundle(&self) -> bool {
        let n = self.base_space.points.len();
        if n == 0 {
            return true;
        }
        let fiber_size = self.fiber_over(0).len();
        (0..n).all(|b| self.fiber_over(b).len() == fiber_size)
    }

    /// Whether the map has the homotopy lifting property.
    ///
    /// In this discrete model the test is the same as
    /// [`is_fiber_bundle`](Self::is_fiber_bundle).
    pub fn serre_fibration(&self) -> bool {
        self.is_fiber_bundle()
    }
}

// ---------------------------------------------------------------------------
// 11. SyntheticType
// ---------------------------------------------------------------------------

/// The truncation level of a type.
///
/// # Conventions
///
/// * `Contractible` has h-level 0, `Proposition` 1, `Set` 2 and
///   `Groupoid` 3.
/// * `HigherGroupoid(n)` has h-level `n` for every `n`, including
///   `n < 4`; the level, not the variant, is what the rest of the crate
///   reads.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum TypeKind {
    /// Contractible: at most one inhabitant. h-level 0.
    Contractible,
    /// Proposition: at most one proof of equality. h-level 1.
    Proposition,
    /// Set: equality proofs are unique. h-level 2.
    Set,
    /// Groupoid: equality of equalities is a proposition. h-level 3.
    Groupoid,
    /// Higher groupoid of the given h-level.
    HigherGroupoid(usize),
}

/// A type of homotopy type theory, described by its truncation level.
///
/// The type is a label, not a term: it records how deeply a type may be
/// truncated, and the predicates are cumulative — a contractible type is a
/// proposition, a set and a groupoid.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::SyntheticType;
///
/// let s = SyntheticType::set();
/// assert_eq!(s.h_level(), 2);
/// assert!(s.is_set());
/// assert!(!s.is_prop());
/// assert_eq!(s.identity_type().h_level(), 1);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntheticType {
    /// The truncation level of the type.
    pub kind: TypeKind,
}

impl SyntheticType {
    /// Build a type from its kind.
    pub fn new(kind: TypeKind) -> Self {
        Self { kind }
    }

    /// A contractible type: h-level 0.
    pub fn contractible() -> Self {
        Self::new(TypeKind::Contractible)
    }

    /// A proposition: h-level 1.
    pub fn proposition() -> Self {
        Self::new(TypeKind::Proposition)
    }

    /// A set: h-level 2.
    pub fn set() -> Self {
        Self::new(TypeKind::Set)
    }

    /// A groupoid: h-level 3.
    pub fn groupoid() -> Self {
        Self::new(TypeKind::Groupoid)
    }

    /// A higher groupoid of h-level `n`.
    ///
    /// The level is whatever `n` says, including values below 4.
    pub fn higher(n: usize) -> Self {
        Self::new(TypeKind::HigherGroupoid(n))
    }

    /// The h-level of the type.
    pub fn h_level(&self) -> usize {
        match self.kind {
            TypeKind::Contractible => 0,
            TypeKind::Proposition => 1,
            TypeKind::Set => 2,
            TypeKind::Groupoid => 3,
            TypeKind::HigherGroupoid(n) => n,
        }
    }

    /// The identity type of this type.
    ///
    /// The identity type has h-level `max(0, level - 1)`: the identity type
    /// of a contractible type is contractible, and every other level drops by
    /// one. The variant returned for `HigherGroupoid(4)` is
    /// `Groupoid`, which has the same h-level as `HigherGroupoid(3)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::SyntheticType;
    ///
    /// assert_eq!(SyntheticType::contractible().identity_type().h_level(), 0);
    /// assert_eq!(SyntheticType::groupoid().identity_type().h_level(), 2);
    /// assert_eq!(SyntheticType::higher(5).identity_type().h_level(), 4);
    /// ```
    pub fn identity_type(&self) -> SyntheticType {
        match self.kind {
            TypeKind::Contractible => SyntheticType::contractible(),
            TypeKind::Proposition => SyntheticType::contractible(),
            TypeKind::Set => SyntheticType::proposition(),
            TypeKind::Groupoid => SyntheticType::set(),
            TypeKind::HigherGroupoid(n) => {
                if n <= 4 {
                    SyntheticType::groupoid()
                } else {
                    SyntheticType::higher(n - 1)
                }
            }
        }
    }

    /// Whether the type is a proposition: h-level at most 1.
    ///
    /// The predicate is cumulative: a contractible type is a proposition.
    pub fn is_prop(&self) -> bool {
        self.h_level() <= 1
    }

    /// Whether the type is a set: h-level at most 2.
    ///
    /// The predicate is cumulative: a proposition is a set.
    pub fn is_set(&self) -> bool {
        self.h_level() <= 2
    }

    /// Whether the type is a groupoid: h-level at most 3.
    ///
    /// The predicate is cumulative: a set is a groupoid.
    pub fn is_groupoid(&self) -> bool {
        self.h_level() <= 3
    }

    /// The `level`-truncation of the type.
    ///
    /// The result has h-level `min(level, h_level of the type)`. Truncating
    /// to a level of 4 or more returns `HigherGroupoid(level)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::SyntheticType;
    ///
    /// assert_eq!(SyntheticType::higher(5).truncation(2).h_level(), 2);
    /// assert_eq!(SyntheticType::set().truncation(3).h_level(), 2);
    /// ```
    pub fn truncation(&self, level: usize) -> SyntheticType {
        if self.h_level() <= level {
            return self.clone();
        }
        match level {
            0 => SyntheticType::contractible(),
            1 => SyntheticType::proposition(),
            2 => SyntheticType::set(),
            3 => SyntheticType::groupoid(),
            _ => SyntheticType::higher(level),
        }
    }
}

// ---------------------------------------------------------------------------
// 12. Transition & AgentProtocol
// ---------------------------------------------------------------------------

/// A labelled transition between two states of an agent protocol.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::Transition;
///
/// let t = Transition::with_condition(0, 1, "SYN", "socket_ready");
/// assert_eq!(t.from_state, 0);
/// assert_eq!(t.to_state, 1);
/// assert_eq!(t.condition.as_deref(), Some("socket_ready"));
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Transition {
    /// Index of the source state.
    pub from_state: usize,
    /// Index of the target state.
    pub to_state: usize,
    /// The label carried by the transition.
    pub label: String,
    /// An optional condition guarding the transition.
    pub condition: Option<String>,
}

impl Transition {
    /// A transition without a condition.
    pub fn new(from: usize, to: usize, label: &str) -> Self {
        Self {
            from_state: from,
            to_state: to,
            label: label.to_string(),
            condition: None,
        }
    }

    /// A transition guarded by a condition.
    pub fn with_condition(from: usize, to: usize, label: &str, cond: &str) -> Self {
        Self {
            from_state: from,
            to_state: to,
            label: label.to_string(),
            condition: Some(cond.to_string()),
        }
    }
}

/// An agent communication protocol, modelled as a state machine with a
/// truncation level.
///
/// The states are the points of the protocol, the transitions are its paths,
/// and `path_type` is the h-level of the space of paths between two states.
///
/// # Examples
///
/// ```
/// use lau_categorical_homotopy::{AgentProtocol, SyntheticType, Transition};
///
/// let mut p = AgentProtocol::new("handshake", SyntheticType::contractible());
/// let a = p.add_state("init");
/// let b = p.add_state("done");
/// p.add_transition(Transition::new(a, b, "complete"));
/// assert!(p.is_correct());
/// assert!(p.deadlock_free());
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AgentProtocol {
    /// The name of the protocol.
    pub name: String,
    /// The h-level of the space of paths between two states.
    pub path_type: SyntheticType,
    /// The names of the states, in the order they were added.
    pub states: Vec<String>,
    /// The transitions of the protocol.
    pub transitions: Vec<Transition>,
    /// Homotopy paths proving protocol correctness.
    pub verification_paths: Vec<Path>,
}

impl AgentProtocol {
    /// Create a protocol with a given name and path type.
    pub fn new(name: &str, path_type: SyntheticType) -> Self {
        Self {
            name: name.to_string(),
            path_type,
            states: Vec::new(),
            transitions: Vec::new(),
            verification_paths: Vec::new(),
        }
    }

    /// Add a named state and return its index.
    pub fn add_state(&mut self, name: &str) -> usize {
        let idx = self.states.len();
        self.states.push(name.to_string());
        idx
    }

    /// Add a transition to the protocol.
    pub fn add_transition(&mut self, t: Transition) {
        self.transitions.push(t);
    }

    /// Whether every state of the protocol is reachable from state 0.
    ///
    /// The test is a depth-first search over the transition graph starting at
    /// the first state. A protocol with no states is correct. A transition
    /// whose target state index is outside `0..states.len()` names a state
    /// that does not exist and is ignored.
    ///
    /// Cost: `O(states + transitions)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{AgentProtocol, SyntheticType, Transition};
    ///
    /// let mut p = AgentProtocol::new("two-phase", SyntheticType::set());
    /// let a = p.add_state("idle");
    /// let b = p.add_state("committed");
    /// p.add_transition(Transition::new(a, b, "commit"));
    /// assert!(p.is_correct());
    /// ```
    pub fn is_correct(&self) -> bool {
        if self.states.is_empty() {
            return true;
        }
        let n = self.states.len();
        // DFS: are all states reachable from state 0?
        let mut reachable = vec![false; n];
        let mut stack = vec![0];
        while let Some(s) = stack.pop() {
            if reachable[s] {
                continue;
            }
            reachable[s] = true;
            for t in &self.transitions {
                if t.from_state == s && t.to_state < n && !reachable[t.to_state] {
                    stack.push(t.to_state);
                }
            }
        }
        reachable.iter().all(|&r| r)
    }

    /// Whether the protocol can deadlock.
    ///
    /// A state with no outgoing transition is a deadlock, unless it is the
    /// last state of the protocol. When the path type is contractible the
    /// answer is `true` without looking at the transitions at all: the
    /// contractible case short-circuits.
    ///
    /// Cost: `O(states * transitions)` time.
    ///
    /// # Examples
    ///
    /// ```
    /// use lau_categorical_homotopy::{AgentProtocol, SyntheticType};
    ///
    /// let mut p = AgentProtocol::new("stuck", SyntheticType::set());
    /// p.add_state("start");
    /// p.add_state("middle");
    /// p.add_state("end");
    /// assert!(!p.deadlock_free()); // "middle" has no outgoing transition
    /// ```
    pub fn deadlock_free(&self) -> bool {
        if self.path_type.kind == TypeKind::Contractible {
            return true;
        }
        let n = self.states.len();
        if n == 0 {
            return true;
        }
        let final_state = n - 1;
        for i in 0..n {
            if i == final_state {
                continue;
            }
            let has_outgoing = self.transitions.iter().any(|t| t.from_state == i);
            if !has_outgoing {
                return false; // deadlock at state i
            }
        }
        true
    }
}

// ===========================================================================
// TESTS
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::*;

    // ---- Path ----

    #[test]
    fn path_start_end() {
        let p = Path::new(vec![0.0, 0.5, 1.0]);
        assert!((p.start() - 0.0).abs() < 1e-9);
        assert!((p.end() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn path_evaluate_endpoints() {
        let p = Path::new(vec![0.0, 1.0]);
        assert!((p.evaluate(0.0) - 0.0).abs() < 1e-9);
        assert!((p.evaluate(1.0) - 1.0).abs() < 1e-9);
        assert!((p.evaluate(0.5) - 0.5).abs() < 1e-9);
    }

    #[test]
    fn path_evaluate_mid() {
        let p = Path::new(vec![0.0, 1.0, 2.0, 3.0]);
        assert!((p.evaluate(0.5) - 1.5).abs() < 1e-9);
        assert!((p.evaluate(0.25) - 0.75).abs() < 1e-9);
    }

    #[test]
    fn path_reverse() {
        let p = Path::new(vec![0.0, 1.0, 2.0]);
        let r = p.reverse();
        assert_eq!(r.points, vec![2.0, 1.0, 0.0]);
    }

    #[test]
    fn path_concat_success() {
        let a = Path::new(vec![0.0, 1.0]);
        let b = Path::new(vec![1.0, 2.0]);
        let c = a.concat(&b).unwrap();
        assert_eq!(c.points, vec![0.0, 1.0, 2.0]);
    }

    #[test]
    fn path_concat_fail() {
        let a = Path::new(vec![0.0, 1.0]);
        let b = Path::new(vec![2.0, 3.0]);
        assert!(a.concat(&b).is_none());
    }

    #[test]
    fn path_length() {
        let p = Path::new(vec![0.0, 1.0, 3.0]);
        assert!((p.length() - 3.0).abs() < 1e-9);
    }

    #[test]
    fn path_reparametrize() {
        let p = Path::new(vec![0.0, 2.0]);
        let r = p.reparametrize(5);
        assert_eq!(r.points.len(), 5);
        assert!((r.start() - 0.0).abs() < 1e-9);
        assert!((r.end() - 2.0).abs() < 1e-9);
        assert!((r.evaluate(0.5) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn path_constant() {
        let p = Path::constant(42.0, 4);
        assert!(p.points.iter().all(|&x| (x - 42.0).abs() < 1e-9));
        assert_eq!(p.points.len(), 4);
    }

    // ---- TopologicalSpace ----

    #[test]
    fn space_discrete() {
        let s = TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]);
        assert_eq!(s.connected_components().len(), 3);
        // Discrete space with 3 points is NOT contractible (3 connected components)
        assert!(!s.contractible());
        // But a single-point discrete space is
        let s1 = TopologicalSpace::discrete(vec![0.0]);
        assert!(s1.contractible());
    }

    #[test]
    fn space_interval_contractible() {
        let s = TopologicalSpace::interval(5);
        assert!(s.contractible());
        assert_eq!(s.euler_characteristic(), 1); // V=5, E=4, V-E=1
    }

    #[test]
    fn space_circle_not_contractible() {
        let s = TopologicalSpace::circle(6);
        assert!(!s.contractible());
        assert_eq!(s.euler_characteristic(), 0); // V=6, E=6
    }

    #[test]
    fn space_circle_connected() {
        let s = TopologicalSpace::circle(8);
        assert_eq!(s.connected_components().len(), 1);
    }

    #[test]
    fn space_dimension() {
        let s = TopologicalSpace::interval(3);
        assert_eq!(s.dimension(), 1);
        let d = TopologicalSpace::discrete(vec![1.0]);
        assert_eq!(d.dimension(), 0);
    }

    #[test]
    fn space_euler_characteristic_line() {
        // Line with 2 points: V=2, E=1, χ=1
        let s = TopologicalSpace::interval(2);
        assert_eq!(s.euler_characteristic(), 1);
    }

    // ---- Homotopy ----

    #[test]
    fn homotopy_valid_same_endpoints() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.8, 1.0]);
        let h = Homotopy::new(p1, p2, 10);
        assert!(h.is_valid());
    }

    #[test]
    fn homotopy_invalid_different_endpoints() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.5, 2.0]);
        let h = Homotopy::new(p1, p2, 10);
        assert!(!h.is_valid());
    }

    #[test]
    fn homotopy_intermediate_endpoints() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.8, 1.0]);
        let h = Homotopy::new(p1, p2, 10);
        let at0 = h.intermediate(0.0);
        let at1 = h.intermediate(1.0);
        assert!((at0.start() - 0.0).abs() < 1e-9);
        assert!((at0.end() - 1.0).abs() < 1e-9);
        assert!((at1.start() - 0.0).abs() < 1e-9);
        assert!((at1.end() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn homotopy_endpoint_preserving() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.9, 1.0]);
        let h = Homotopy::new(p1, p2, 10);
        assert!(h.endpoint_preserving());
    }

    #[test]
    fn homotopy_relative() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.7, 1.0]);
        let h = Homotopy::new(p1, p2, 10);
        assert!(h.relative(&[0.0, 1.0]));
    }

    #[test]
    fn homotopy_linear_deformation() {
        let p1 = Path::new(vec![0.0, 1.0]);
        let p2 = Path::new(vec![0.0, 0.0]);
        let h = Homotopy::new(p1, p2, 10);
        let mid = h.intermediate(0.5);
        // At t=0.5, the intermediate path is the average of p1 and p2 reparametrized to 10 points
        // p1 reparam'd: 0,0.11,0.22,...,1.0  p2 reparam'd: 0,0,...,0
        // Average at index 5: ~0.5 * 0.556 = 0.278
        assert!(mid.points[5] > 0.0 && mid.points[5] < 0.6);
    }

    // ---- FundamentalGroupoid ----

    #[test]
    fn groupoid_contractible_trivial() {
        let space = TopologicalSpace::interval(5);
        let fg = FundamentalGroupoid::new(space, vec![0, 4]);
        assert!(fg.is_simply_connected());
    }

    #[test]
    fn groupoid_invertible() {
        let space = TopologicalSpace::circle(6);
        let fg = FundamentalGroupoid::new(space, vec![0]);
        assert!(fg.is_invertible(0));
    }

    #[test]
    fn groupoid_inverse() {
        let space = TopologicalSpace::circle(6);
        let fg = FundamentalGroupoid::new(space, vec![0, 3]);
        let p = Path::new(vec![0.0, 0.5, 1.0]);
        let cls = fg.homotopy_class(&p);
        let inv = fg.inverse(cls);
        // Inverse of inverse should give back same class (up to our simple model)
        let inv2 = fg.inverse(inv);
        assert_eq!(inv2, cls);
    }

    #[test]
    fn groupoid_compose() {
        let space = TopologicalSpace::interval(5);
        let fg = FundamentalGroupoid::new(space.clone(), vec![0, 2, 4]);
        // Compose (0,2) with (2,4) should give (0,4)
        let cls_02 = fg.homotopy_class(&Path::new(vec![space.points[0], space.points[2]]));
        let cls_24 = fg.homotopy_class(&Path::new(vec![space.points[2], space.points[4]]));
        let composed = fg.compose(cls_02, cls_24);
        assert!(composed.is_some());
    }

    #[test]
    fn groupoid_fundamental_group() {
        let space = TopologicalSpace::interval(5);
        let fg = FundamentalGroupoid::new(space, vec![2]);
        let pi1 = fg.fundamental_group(2);
        // For a contractible space, the fundamental group at any point is trivial
        assert!(!pi1.is_empty()); // at least the identity class
    }

    #[test]
    fn groupoid_circle_not_simply_connected() {
        let space = TopologicalSpace::circle(8);
        let fg = FundamentalGroupoid::new(space, vec![0]);
        assert!(!fg.is_simply_connected());
    }

    // ---- HigherHomotopy ----

    #[test]
    fn higher_homotopy_valid() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.8, 1.0]);
        let h1 = Homotopy::new(p1.clone(), p2.clone(), 10);
        let h2 = Homotopy::new(p1, p2, 10);
        let hh = HigherHomotopy::new(h1, h2);
        assert!(hh.is_valid());
    }

    #[test]
    fn higher_homotopy_intermediate() {
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.8, 1.0]);
        let h1 = Homotopy::new(p1.clone(), p2.clone(), 10);
        let h2 = Homotopy::new(p1, p2, 10);
        let hh = HigherHomotopy::new(h1, h2);
        // At s=0.5, should be average
        let val = hh.intermediate(0.5, 0.5);
        assert!(val.is_finite());
    }

    // ---- AbelianGroup ----

    #[test]
    fn abelian_trivial() {
        let g = AbelianGroup::trivial();
        assert!(g.is_trivial());
        assert_eq!(g.order(), Some(1));
    }

    #[test]
    fn abelian_z() {
        let g = AbelianGroup::z();
        assert!(!g.is_trivial());
        assert_eq!(g.order(), None); // infinite
    }

    #[test]
    fn abelian_zn() {
        let g = AbelianGroup::zn(5);
        assert_eq!(g.order(), Some(5));
    }

    #[test]
    fn abelian_direct_sum() {
        let g1 = AbelianGroup::z();
        let g2 = AbelianGroup::zn(3);
        let sum = g1.direct_sum(&g2);
        assert_eq!(sum.rank, 1);
        assert_eq!(sum.torsion, vec![3]);
        assert_eq!(sum.order(), None); // infinite because rank > 0
    }

    #[test]
    fn abelian_direct_sum_finite() {
        let g1 = AbelianGroup::zn(2);
        let g2 = AbelianGroup::zn(3);
        let sum = g1.direct_sum(&g2);
        assert_eq!(sum.order(), Some(6));
    }

    // ---- ExactSequence ----

    #[test]
    fn exact_sequence_trivial() {
        let groups = vec![AbelianGroup::trivial(), AbelianGroup::trivial()];
        let maps = vec![SparseMatrix::zero(1, 1)];
        let seq = ExactSequence::new(groups, maps);
        assert!(seq.is_exact());
    }

    #[test]
    fn exact_sequence_identity_not_exact() {
        let groups = vec![AbelianGroup::z(), AbelianGroup::z(), AbelianGroup::z()];
        let maps = vec![SparseMatrix::identity(1), SparseMatrix::zero(1, 1)];
        let seq = ExactSequence::new(groups, maps);
        // id ∘ zero = zero, so at position 0: im(zero) = {0} ⊆ ker(id) = {0}. OK.
        // At position 1: im(id) = Z, ker(zero) = Z. So im ⊆ ker → exact at 1.
        assert!(seq.is_exact());
    }

    #[test]
    fn exact_sequence_compute_homology() {
        let groups = vec![AbelianGroup::z(), AbelianGroup::trivial()];
        let maps = vec![SparseMatrix::zero(1, 1)];
        let seq = ExactSequence::new(groups, maps);
        let hom = seq.compute_homology();
        assert_eq!(hom.len(), 1);
    }

    // ---- SparseMatrix ----

    #[test]
    fn sparse_matrix_apply() {
        let m = SparseMatrix::identity(2);
        let v = vec![3, 7];
        assert_eq!(m.apply(&v), vec![3, 7]);
    }

    #[test]
    fn sparse_matrix_zero() {
        let m = SparseMatrix::zero(2, 3);
        assert_eq!(m.apply(&[1, 2, 3]), vec![0, 0]);
    }

    #[test]
    fn sparse_matrix_kernel_identity() {
        let m = SparseMatrix::identity(2);
        let ker = m.kernel();
        assert!(ker.is_empty()); // only trivial kernel
    }

    // ---- HomotopyGroup ----

    #[test]
    fn homotopy_group_pi0() {
        let space = TopologicalSpace::discrete(vec![0.0, 1.0, 2.0]);
        let hg = HomotopyGroup::new(0, space, 0);
        assert_eq!(hg.order(), 3); // 3 components
    }

    #[test]
    fn homotopy_group_identity() {
        let space = TopologicalSpace::circle(5);
        let hg = HomotopyGroup::new(1, space, 0);
        let id = hg.identity();
        assert_eq!(id, vec![0.0]);
    }

    #[test]
    fn homotopy_group_inverse() {
        let space = TopologicalSpace::circle(5);
        let hg = HomotopyGroup::new(1, space, 0);
        let inv = hg.inverse(&[1.0]);
        assert_eq!(inv, vec![-1.0]);
    }

    #[test]
    fn homotopy_group_operation() {
        let hg = HomotopyGroup::new(1, TopologicalSpace::circle(4), 0);
        let result = hg.group_operation(&[1.0], &[2.0]);
        assert_eq!(result, vec![3.0]);
    }

    // ---- Fibration ----

    #[test]
    fn fibration_trivial_bundle() {
        let base = TopologicalSpace::interval(3);
        let fiber = TopologicalSpace::discrete(vec![0.0]);
        let total = TopologicalSpace::interval(3);
        // Trivial projection: each point maps to itself.
        let fib = Fibration::new(total, base, fiber, vec![0, 1, 2]);
        assert!(fib.is_fiber_bundle());
        assert_eq!(fib.fiber_over(0), vec![0]);
        assert_eq!(fib.projection(1), 1);
    }

    #[test]
    fn fibration_product_bundle() {
        let base = TopologicalSpace::interval(2);
        let fiber = TopologicalSpace::discrete(vec![0.0, 1.0]);
        // Total = base × fiber, 4 points
        let total = TopologicalSpace::discrete(vec![0.0, 0.0, 1.0, 1.0]);
        // Projection: (b, f) → b
        let fib = Fibration::new(total, base, fiber, vec![0, 0, 1, 1]);
        assert!(fib.is_fiber_bundle());
        assert_eq!(fib.fiber_over(0).len(), 2);
        assert_eq!(fib.fiber_over(1).len(), 2);
    }

    #[test]
    fn fibration_serre() {
        let base = TopologicalSpace::interval(2);
        let fiber = TopologicalSpace::discrete(vec![0.0]);
        let total = TopologicalSpace::interval(2);
        let fib = Fibration::new(total, base, fiber, vec![0, 1]);
        assert!(fib.serre_fibration());
    }

    // ---- SyntheticType ----

    #[test]
    fn synthetic_contractible() {
        let t = SyntheticType::contractible();
        assert!(t.is_prop());
        assert!(t.is_set());
        assert!(t.is_groupoid());
        assert_eq!(t.h_level(), 0);
    }

    #[test]
    fn synthetic_proposition() {
        let t = SyntheticType::proposition();
        assert!(t.is_prop());
        assert!(t.is_set());
        assert_eq!(t.h_level(), 1);
    }

    #[test]
    fn synthetic_set() {
        let t = SyntheticType::set();
        assert!(!t.is_prop());
        assert!(t.is_set());
        assert_eq!(t.h_level(), 2);
    }

    #[test]
    fn synthetic_groupoid() {
        let t = SyntheticType::groupoid();
        assert!(!t.is_set());
        assert!(t.is_groupoid());
        assert_eq!(t.h_level(), 3);
    }

    #[test]
    fn synthetic_identity_type() {
        // Identity of a set is a proposition
        let t = SyntheticType::set();
        let id = t.identity_type();
        assert!(id.is_prop());
        assert_eq!(id.h_level(), 1);
    }

    #[test]
    fn synthetic_identity_groupoid() {
        let t = SyntheticType::groupoid();
        let id = t.identity_type();
        assert!(id.is_set());
        assert_eq!(id.h_level(), 2);
    }

    #[test]
    fn synthetic_truncation() {
        let t = SyntheticType::higher(5);
        let trunc = t.truncation(2);
        assert_eq!(trunc.h_level(), 2); // truncated to set
    }

    #[test]
    fn synthetic_truncation_noop() {
        let t = SyntheticType::set();
        let trunc = t.truncation(3);
        assert_eq!(trunc.h_level(), 2); // unchanged
    }

    #[test]
    fn synthetic_truncation_s1_is_set() {
        // Theorem 7: 0-truncation of S¹ gives a set (decidable equality)
        let s1_type = SyntheticType::groupoid(); // S¹ is a groupoid
        let trunc = s1_type.truncation(2); // truncate to set
        assert!(trunc.is_set());
    }

    // ---- AgentProtocol ----

    #[test]
    fn protocol_correct_simple() {
        let mut p = AgentProtocol::new("test", SyntheticType::contractible());
        let s0 = p.add_state("start");
        let s1 = p.add_state("end");
        p.add_transition(Transition::new(s0, s1, "go"));
        assert!(p.is_correct());
    }

    #[test]
    fn protocol_deadlock_free_contractible() {
        let mut p = AgentProtocol::new("test", SyntheticType::contractible());
        let s0 = p.add_state("start");
        let _s1 = p.add_state("end");
        p.add_transition(Transition::new(s0, s0, "loop"));
        assert!(p.deadlock_free()); // contractible => always deadlock-free
    }

    #[test]
    fn protocol_deadlock_detected() {
        let mut p = AgentProtocol::new("test", SyntheticType::set());
        let _s0 = p.add_state("start");
        let _s1 = p.add_state("middle"); // no outgoing, not final
        let _s2 = p.add_state("end");
        // No transitions from middle → deadlock
        assert!(!p.deadlock_free());
    }

    #[test]
    fn protocol_deadlock_free_with_all_paths() {
        let mut p = AgentProtocol::new("test", SyntheticType::set());
        let s0 = p.add_state("start");
        let s1 = p.add_state("mid");
        let s2 = p.add_state("end");
        p.add_transition(Transition::new(s0, s1, "a"));
        p.add_transition(Transition::new(s1, s2, "b"));
        assert!(p.deadlock_free());
    }

    // ---- Properties stated in the README ----

    // The circle is not simply connected. The class table holds exactly one
    // automorphism class per base point, so the fundamental group of the
    // circle is NOT represented as the infinite cyclic group in this model.
    #[test]
    fn circle_is_not_simply_connected_and_has_one_identity_class() {
        let s1 = TopologicalSpace::circle(12);
        let fg = FundamentalGroupoid::new(s1, vec![0]);
        let pi1 = fg.fundamental_group(0);
        assert_eq!(pi1.len(), 1);
        assert!(!fg.is_simply_connected());
    }

    // Theorem 2: Fundamental group of contractible space is trivial
    #[test]
    fn theorem_2_contractible_trivial_pi1() {
        let space = TopologicalSpace::interval(10);
        assert!(space.contractible());
        let fg = FundamentalGroupoid::new(space, vec![0]);
        assert!(fg.is_simply_connected());
    }

    // Theorem 3: Concatenation of homotopic paths gives homotopic result
    #[test]
    fn theorem_3_concat_homotopic_paths() {
        let p1a = Path::new(vec![0.0, 0.5, 1.0]);
        let p1b = Path::new(vec![0.0, 0.8, 1.0]);
        let p2 = Path::new(vec![1.0, 1.5, 2.0]);

        // p1a and p1b are homotopic (same endpoints)
        let h = Homotopy::new(p1a.clone(), p1b.clone(), 10);
        assert!(h.is_valid());

        let c1 = p1a.concat(&p2).unwrap();
        let c2 = p1b.concat(&p2).unwrap();

        // Concatenated paths are homotopic
        let h2 = Homotopy::new(c1, c2, 10);
        assert!(h2.is_valid());
    }

    // The fibration sequence is well formed and, because every boundary map
    // is zero, always exact.
    #[test]
    fn theorem_4_fibration_exact_sequence() {
        let base = TopologicalSpace::interval(3);
        let fiber = TopologicalSpace::discrete(vec![0.0]);
        let total = TopologicalSpace::interval(3);
        let fib = Fibration::new(total, base, fiber, vec![0, 1, 2]);
        let seq = fib.exact_sequence();
        // The exact sequence is well-formed
        assert_eq!(seq.groups.len(), seq.maps.len() + 1);
    }

    // Theorem 5: Euler characteristic is homotopy invariant
    #[test]
    fn theorem_5_euler_homotopy_invariant() {
        let line = TopologicalSpace::interval(5);
        let line2 = TopologicalSpace::interval(10);
        // Both are contractible, same homotopy type
        assert!(line.contractible());
        assert!(line2.contractible());
        assert_eq!(line.euler_characteristic(), 1);
        assert_eq!(line2.euler_characteristic(), 1);
    }

    // Groupoid composition is associative on the class table.
    #[test]
    fn theorem_6_groupoid_associative() {
        let space = TopologicalSpace::interval(10);
        let fg = FundamentalGroupoid::new(space.clone(), vec![0, 3, 6, 9]);

        // Use exact point values from interval(10): 0.0, 1/3, 2/3, 1.0
        let p01 = Path::new(vec![space.points[0], space.points[3]]);
        let p12 = Path::new(vec![space.points[3], space.points[6]]);
        let p23 = Path::new(vec![space.points[6], space.points[9]]);

        let c01 = fg.homotopy_class(&p01);
        let c12 = fg.homotopy_class(&p12);
        let c23 = fg.homotopy_class(&p23);

        let left = fg.compose(c01, c12).and_then(|a| fg.compose(a, c23));
        let right = fg.compose(c12, c23).and_then(|b| fg.compose(c01, b));
        // Both should succeed and give same result (associativity)
        assert!(left.is_some());
        assert!(right.is_some());
        assert_eq!(left.unwrap(), right.unwrap());
    }

    // Theorem 8: Contractible path type => deadlock-free
    #[test]
    fn theorem_8_contractible_deadlock_free() {
        let mut p = AgentProtocol::new("test", SyntheticType::contractible());
        let s0 = p.add_state("start");
        let s1 = p.add_state("end");
        p.add_transition(Transition::new(s0, s1, "finish"));
        assert!(p.deadlock_free());
    }

    // Theorem 9: Path reversal gives groupoid inverse
    #[test]
    fn theorem_9_path_reversal_inverse() {
        let p = Path::new(vec![0.0, 0.5, 1.0]);
        let r = p.reverse();
        // p · r should be a loop
        let concat = p.concat(&r).unwrap();
        assert!((concat.start() - 0.0).abs() < 1e-9);
        assert!((concat.end() - 0.0).abs() < 1e-9);

        // r · p should also be a loop
        let concat2 = r.concat(&p).unwrap();
        assert!((concat2.start() - 1.0).abs() < 1e-9);
        assert!((concat2.end() - 1.0).abs() < 1e-9);
    }

    // Theorem 10: Simply connected means unique path up to homotopy
    #[test]
    fn theorem_10_simply_connected_unique_path() {
        let space = TopologicalSpace::interval(10);
        let fg = FundamentalGroupoid::new(space, vec![0, 9]);
        assert!(fg.is_simply_connected());

        // Two different paths between same endpoints
        let p1 = Path::new(vec![0.0, 0.5, 1.0]);
        let p2 = Path::new(vec![0.0, 0.8, 1.0]);
        assert_eq!(fg.homotopy_class(&p1), fg.homotopy_class(&p2));
    }

    // ---- Serde round-trip ----

    #[test]
    fn serde_path() {
        let p = Path::new(vec![0.0, 1.0, 2.0]);
        let json = serde_json::to_string(&p).unwrap();
        let p2: Path = serde_json::from_str(&json).unwrap();
        assert_eq!(p.points, p2.points);
    }

    #[test]
    fn serde_topological_space() {
        let s = TopologicalSpace::circle(5);
        let json = serde_json::to_string(&s).unwrap();
        let s2: TopologicalSpace = serde_json::from_str(&json).unwrap();
        assert_eq!(s.points, s2.points);
    }

    #[test]
    fn serde_homotopy() {
        let h = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 0.5]), 5);
        let json = serde_json::to_string(&h).unwrap();
        let h2: Homotopy = serde_json::from_str(&json).unwrap();
        assert_eq!(h.steps, h2.steps);
    }

    #[test]
    fn serde_synthetic_type() {
        let t = SyntheticType::higher(5);
        let json = serde_json::to_string(&t).unwrap();
        let t2: SyntheticType = serde_json::from_str(&json).unwrap();
        assert_eq!(t.kind, t2.kind);
    }

    #[test]
    fn serde_agent_protocol() {
        let mut p = AgentProtocol::new("test", SyntheticType::set());
        p.add_state("a");
        p.add_state("b");
        p.add_transition(Transition::new(0, 1, "go"));
        let json = serde_json::to_string(&p).unwrap();
        let p2: AgentProtocol = serde_json::from_str(&json).unwrap();
        assert_eq!(p.name, p2.name);
        assert_eq!(p.states, p2.states);
    }

    #[test]
    fn serde_abelian_group() {
        let g = AbelianGroup::new(2, vec![3, 5]);
        let json = serde_json::to_string(&g).unwrap();
        let g2: AbelianGroup = serde_json::from_str(&json).unwrap();
        assert_eq!(g.rank, g2.rank);
        assert_eq!(g.torsion, g2.torsion);
    }

    #[test]
    fn serde_fibration() {
        let base = TopologicalSpace::interval(2);
        let fiber = TopologicalSpace::discrete(vec![0.0]);
        let total = TopologicalSpace::interval(2);
        let fib = Fibration::new(total, base, fiber, vec![0, 1]);
        let json = serde_json::to_string(&fib).unwrap();
        let fib2: Fibration = serde_json::from_str(&json).unwrap();
        assert_eq!(fib.projection_map, fib2.projection_map);
    }

    #[test]
    fn serde_exact_sequence() {
        let groups = vec![AbelianGroup::trivial(), AbelianGroup::z()];
        let maps = vec![SparseMatrix::zero(1, 1)];
        let seq = ExactSequence::new(groups, maps);
        let json = serde_json::to_string(&seq).unwrap();
        let seq2: ExactSequence = serde_json::from_str(&json).unwrap();
        assert_eq!(seq.groups.len(), seq2.groups.len());
    }

    #[test]
    fn serde_homotopy_group() {
        let hg = HomotopyGroup::new(1, TopologicalSpace::circle(6), 0);
        let json = serde_json::to_string(&hg).unwrap();
        let hg2: HomotopyGroup = serde_json::from_str(&json).unwrap();
        assert_eq!(hg.dimension, hg2.dimension);
    }

    #[test]
    fn serde_higher_homotopy() {
        let h1 = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 0.5]), 5);
        let h2 = Homotopy::new(Path::new(vec![0.0, 1.0]), Path::new(vec![0.0, 0.6]), 5);
        let hh = HigherHomotopy::new(h1, h2);
        let json = serde_json::to_string(&hh).unwrap();
        let hh2: HigherHomotopy = serde_json::from_str(&json).unwrap();
        assert_eq!(hh.h1.steps, hh2.h1.steps);
    }

    #[test]
    fn serde_transition() {
        let t = Transition::with_condition(0, 1, "go", "ready");
        let json = serde_json::to_string(&t).unwrap();
        let t2: Transition = serde_json::from_str(&json).unwrap();
        assert_eq!(t.label, t2.label);
        assert_eq!(t.condition, t2.condition);
    }

    #[test]
    fn serde_sparse_matrix() {
        let m = SparseMatrix::identity(3);
        let json = serde_json::to_string(&m).unwrap();
        let m2: SparseMatrix = serde_json::from_str(&json).unwrap();
        assert_eq!(m.entries, m2.entries);
    }
}
