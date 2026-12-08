# Linear-time polygon triangulation in Julia

Welcome! If you have wondered what a linear-time polygon triangulator actually does on twenty vertices, try the example below. It prints the two candidate cuts, shows which one is selected, and runs a second algorithm on the same polygon.

This is the companion code for Sariel Har-Peled’s *Triangulating a polygon via centroid cuts and two-scan rays* (manuscript 142). It also includes our independent implementation of Justin Dallant and John Iacono’s algorithm. Their paper is a wonderful place to start if you would like to understand how to triangulate a simple polygon in deterministic linear time. [Read *Simple Linear-Time Polygon Triangulation* on arXiv.](https://arxiv.org/abs/2612.04591)

## Try the twenty-gon

From a terminal with Julia 1.13 installed (tested with 1.13.4):

```sh
git clone --branch v0.1.0 https://github.com/sarielhp/linear_time_triagulation.git
cd linear_time_triagulation
export QUICKENV_DISABLE_AUTO=true
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/twenty_gon.jl
```

Look for trial columns **6 and 11**. The centroid search chooses **11**, and both implementations return **18 triangles**. The example then drops the closing edge and builds the vertical decomposition of the resulting open chain.

## Try your own polygon

Run this in Julia from the checkout after the setup above:

```julia
include("src/LinearTimeTriangulations.jl")
using .LinearTimeTriangulations

vertices = [(0,0), (2,0), (3,2), (1,3)]
a = Centroid.triangulate(vertices)
b = DI.triangulate(vertices; K=16)
a.triangles  # counterclockwise triples of one-based original vertex indices

frame = (-1,-1,5,5)  # xmin, ymin, xmax, ymax
c = Centroid.decompose_chain(vertices; frame)
d = DI.decompose_chain(vertices; frame, K=16)
c.hits[1,2]  # upper vertical contact from the first vertex
c.faces[1]   # cyclic list of directed edges for one interior face
```

Supply a simple polygon in either orientation, without repeating the first vertex. The algorithms assume distinct x-coordinates and no three collinear input vertices. For an open chain, list its vertices in traversal order and give a strictly enclosing frame. Each triangle uses original vertices. In the chain output, a dart’s endpoints index the returned points, and its carrier or generator identifies the input feature responsible for it.

The centroid implementation builds a trial tree to choose a balanced cut. DI builds rough trapezoidations and searches for a balanced chord. The DI code defaults to the illustrative parameter `K=16` so its recursive paths run on modest inputs. Appendix B of the DI paper gives a sufficient value of `2^258` for its theoretical recurrence. The code also accepts `K=big(2)^258`.

## Tests and measurements

```sh
julia --project=. test/runtests.jl
julia --project=. bench/polygon_table.jl
```

The first command checks both algorithms against polygon and open-chain fixtures. The second prints Table 8.2 in LaTeX from the archived measurements, without rerunning the benchmarks. If you would like to time the programs on your machine, the drivers and exact commands are in the [benchmark guide](bench/README.md).

For a sense of scale, on the 2,019-vertex double spiral, our centroid implementation took 20.0 seconds, our DI implementation took 1.695 seconds, and BasicCompGeometry’s exact-rational sweep took 19.7 milliseconds. These are median times from four measured calls on the same polygon. The raw data include every repetition. [Benchmark data](data/)

## Explore the code

- [Centroid cut selection](src/centroid/centroid.jl) and [two-scan ray shooting](src/centroid/query.jl)
- [DI chord search](src/di/refine.jl) and [recursive ray shooting](src/di/shoot.jl)
- [Twenty-gon example](examples/twenty_gon.jl) and [exact output checks](test/validation.jl)

If you find a polygon that produces a surprising result, an issue with the vertices in boundary order and the call you tried would be very welcome. The code is available under the [MIT license](LICENSE).
