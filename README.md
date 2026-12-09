# Linear-time polygon triangulation in Julia

Exact-rational Julia implementations, test suites, and benchmarks for **three** deterministic $O(n)$-time simple-polygon triangulation and open-chain vertical-decomposition algorithms:

1. **Centroid (`Centroid`)** — our one-shot trial-tree centroid cut search with non-recursive planar-separator cage ray shooting, accompanying Sariel Har-Peled’s *Yet Another Linear-Time Triangulation Algorithm for a Simple Polygon*.
2. **Dallant–Iacono (`DI`)** — our independent implementation of Justin Dallant and John Iacono’s [*Simple Linear-Time Polygon Triangulation*](https://arxiv.org/abs/2612.04591) (hierarchical rough trapezoidations, recursive separator-guided shooting, and multi-round balanced-chord search).
3. **Chazelle (1991) (`Chazelle`)** — our implementation of Bernard Chazelle’s original deterministic linear-time algorithm (*Triangulating a Simple Polygon in Linear Time*, DCG 6(5):485–524, 1991: conformal $\gamma$-granular submaps, two-way region-tracking fusion, centroid-tree conformality restoration with Lemma 2.4 shielding, planar-separator ray-shooting oracles, and down-phase refinement).

This repository and the accompanying paper were developed with AI assistance.

## Quick start: try the twenty-gon

From a terminal with Julia 1.13 installed (tested with 1.13.4):

```sh
git clone https://github.com/sarielhp/linear_time_triangulation.git
cd linear_time_triangulation
export QUICKENV_DISABLE_AUTO=true   # keep Julia pinned to --project=. (scripts use QuickEnv)
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/twenty_gon.jl
```

This runs all three algorithms (`Centroid`, `DI`, and `Chazelle`) on the 20-vertex running example, prints the centroid trial columns (**6 and 11**, choosing **11**), checks that all three return **18 triangles**, and verifies that all three produce identical open-chain vertical hits and face walks.

## Try your own polygon

Start Julia with `julia --project=.` from the checkout after the setup above and run:

```julia
include("src/LinearTimeTriangulations.jl")
using .LinearTimeTriangulations

vertices = [(0,0), (2,0), (3,2), (1,3)]
a = Centroid.triangulate(vertices)
b = DI.triangulate(vertices; K=16)
c = Chazelle.triangulate(vertices; beta=1//5, base_size=8)
a.triangles  # counterclockwise triples of one-based original vertex indices

frame = (-1,-1,5,5)  # xmin, ymin, xmax, ymax
ca = Centroid.decompose_chain(vertices; frame)
cb = DI.decompose_chain(vertices; frame, K=16)
cc = Chazelle.decompose_chain(vertices; frame, beta=1//5, base_size=8)
ca.hits[1,2]  # upper vertical contact from the first vertex
ca.faces[1]   # cyclic list of directed edges for one interior face
```

Supply a simple polygon in either orientation without repeating the first vertex. The implementations use exact `Rational{BigInt}` arithmetic and assume distinct vertex $x$-coordinates and no three collinear vertices. For an open chain, pass vertices in traversal order together with a strictly enclosing rectangle `frame`.

- `Centroid` uses the paper’s thresholds (`base_limit=64`, `fine_floor=48`, `sample_divisor=1`, `root_stop=48`, all overridable via keyword arguments).
- `DI` defaults to the illustrative parameter `K=16` so its recursive paths run on modest inputs; it also accepts the theoretical value `K=big(2)^258`.
- `Chazelle` defaults to `beta=1//5` and `base_size=8` (canonical granularity $\gamma(\lambda) = 2^{\lceil \lambda/5 \rceil}$); passing `base_size=2` forces multi-step down-phase refinement even on 64–128 vertices.

## Running the tests

```sh
export QUICKENV_DISABLE_AUTO=true JULIA_NUM_THREADS=1
julia --project=. test/runtests.jl
```

This runs the complete test suites for all three implementations (**over 74,000 assertions**):
- **Centroid (`CentroidTests`):** boundary/slit-disk invariants, exact ray-query differential checks on 256-edge fixtures, 10-sided degree-reduction and sparse-supplier fixtures, static batch and centroid tests, and the 27-polygon corpus in both orientations across all three cut strategies (`:online`, `:batch`, `:centroid`).
- **Dallant–Iacono (`DITests`):** exact open-chain parity against `Centroid`, 27-polygon corpus in both orientations, closing-edge traversal, practical vs. `big(2)^258` cutoff tests, and core/ray-oracle tests.
- **Chazelle (`ChazelleCoreTests`, `ChazelleMergeTests`, `ChazelleTests`):** coarsening, centroid trees, separator-oracle ray-shooting parity, $O(M \log M)$ chord builder, two-way fusion across granularities $\gamma \in \{1,2,4,8\}$, explicit Lemma 2.4 shielding splits, exact open-chain parity against `Centroid`, 27-polygon corpus in both orientations, multi-step down-phase (`base_size=2`), and validated polygons up to 513 vertices.

## Benchmarks and measurements

```sh
export QUICKENV_DISABLE_AUTO=true JULIA_NUM_THREADS=1
julia --project=. bench/polygon_table.jl          # prints the paper's Table 6.2 in LaTeX from data/
julia --project=. bench/compare_linear.jl 256     # quick 3-way timing trial at n=256
julia --project=. bench/work.jl                   # untimed operation counters at n=1024
```

Full reproduction commands (including the [BasicCompGeometry](https://github.com/sarielhp/BasicCompGeometry.jl) and C++/Julia [Triage](https://github.com/sarielhp/triage) library comparison) are in [bench/README.md](bench/README.md), and the archived 4-repeat raw measurements live in [data/](data/).

Median polygon triangulation times in milliseconds (4 runs, single-threaded Julia 1.13.4 on AMD Ryzen 7 5700G):

| Algorithm | Comb 223 | Comb 780 | Comb 1439 | Spiral 256 | Spiral 1024 | Spiral 2019 | Star 256 | Star 1024 | Star 2048 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Centroid** | 64.3 | 440 | 913 | 73.2 | 626 | 1,494 | 110 | 1,035 | 2,259 |
| **Dallant–Iacono** | 132 | 1,144 | 1,415 | 93.8 | 784 | 1,491 | 278 | 2,448 | 5,079 |
| **Chazelle (1991)** | 578 | 2,267 | 3,614 | 459 | 2,099 | 4,328 | 519 | 2,572 | 5,551 |
| *BasicCompGeometry sweep (exact)* | 1.582 | 4.978 | 9.101 | 2.263 | 9.385 | 19.7 | 2.860 | 13.5 | 28.5 |
| *Triage C++ (default)* | 0.034 | 0.063 | 0.130 | 0.016 | 0.033 | 0.056 | 0.068 | 0.326 | 0.963 |

All three deterministic linear-time algorithms remain 32×–455× slower than an exact-rational $O(n \log n)$ sweep and up to 77,000× slower than C++ `Triage` at these sizes.

## Explore the code

- **Entry module:** [src/LinearTimeTriangulations.jl](src/LinearTimeTriangulations.jl)
- **Centroid:** [cut selection](src/centroid/centroid.jl), [two-scan ray shooting](src/centroid/query.jl), [hierarchy & thresholds](src/centroid/hierarchy.jl)
- **Dallant–Iacono:** [chord search](src/di/refine.jl), [recursive ray shooting](src/di/shoot.jl)
- **Chazelle (1991):** [submaps & coarsening](src/chazelle/core.jl), [separator oracle](src/chazelle/oracle.jl), [fusion & Lemma 2.4 shielding](src/chazelle/merge.jl), [up-phase & down-phase](src/chazelle/hierarchy.jl)
- **Examples & tests:** [twenty-gon example](examples/twenty_gon.jl), [test runner](test/runtests.jl), [exact validators](test/validation.jl)

Available under the [MIT license](LICENSE).
