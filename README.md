# Textures.jl

Textures.jl is a pure Julia reimplementation of the Python package
[`textures`](https://github.com/marcos1561/textures).

Fast statistics of linked, rearranging patterns in Julia, integrated with
[Grids.jl](https://github.com/marcos1561/Grids.jl). Implements Graner, Dollet,
Raufaste and Marmottant, *Discrete rearranging disordered patterns, part I:
Robust statistical tools in two or three dimensions*, **Eur. Phys. J. E** 25,
349–369 (2008), [doi:10.1140/epje/i2007-10298-8](https://doi.org/10.1140/epje/i2007-10298-8).

The numerical kernels also work in other dimensions. Voronoi links, measured
networks, persistent site IDs, variable populations, time pooling, and optional
[Makie](https://makie.org/) plots are supported. The numerical package does not load a plotting backend
or use a Python runtime.

## Setup

Requires Julia 1.12+. Install from GitHub in your application's environment:

```julia
using Pkg
Pkg.add(url="https://github.com/marcos1561/Grids.jl.git")
Pkg.add(url="https://github.com/marcos1561/Textures.jl.git")

using Textures
```

On Julia 1.12, add Grids first as shown above. On Julia 1.13+, adding Textures
by URL also installs Grids through the GitHub entry in Textures' `[sources]`.
Add `Grids` and `StaticArrays` directly to your environment if you use them in
your own code, as the examples below do.

For local development, clone both repositories wherever you prefer and activate
the Textures checkout's `dev` environment. Replace the paths below with your
local checkout paths:

```julia
using Pkg
Pkg.activate("/path/to/Textures/dev")
Pkg.develop(path="/path/to/Grids")
Pkg.develop(path="/path/to/Textures")
Pkg.instantiate()

using Revise
using Textures, Grids
```

This environment uses your local Grids and Textures files. Its Grids source
overrides the root project's GitHub source for development. Load Revise before
the packages to reload supported edits during a session.

## One network

```julia
using Textures, Grids, StaticArrays

grid = RegularGrid((8, 6); extent=(4.0, 3.0))
points = [SVector(-0.8, -0.4), SVector(0.7, -0.3),
          SVector(0.0, 0.9), SVector(0.2, 0.1)]
links = voronoilinks(points; max_distance=2.0)

stats = texture_sum(grid, points, links)
M = cellnormalize(stats.sum, stats.count) # also texture(grid, points, links)
M[4, 3]                                # an SMatrix{2,2}
```

Each point is an `SVector{D,T}`. A `(D, number_of_points)` real coordinate matrix
is also accepted. Links are integer pairs or a `(2, number_of_links)` integer
matrix. Point indices are **1-based**. `Frame` sorts and deduplicates undirected
links; low-level binning counts repeated input links repeatedly.

Tensor results are arrays of full `SMatrix{D,D,T}` values shaped `size(grid)`.
This keeps each small tensor contiguous and makes matrix algebra natural:
`M[I]`, `tr.(M)`, and `strain_rate.(M, C)`. Use `pack_symmetric` /
`unpack_symmetric` for old upper-triangle data, ordered `(xx, xy, yy)` in 2D.

Grids controls spatial lookup: rectangular axes are `[x, y, z, …]`, polar axes
are `[radius, angle]`; cells include the lower edge and exclude the upper edge.
Exterior samples are ignored. Tensor components remain Cartesian even on polar
grids. Regular, nonuniform rectangular, and polar grids all work directly.

`points_per_link=3` samples endpoints and midpoint. `1` samples only the midpoint,
`2` samples both endpoints, and larger integers sample uniformly. Each sample
has unit count. Sums and counts depend on sampling density; their ratio is a
mean texture. Use the same density for all quantities. This is quadrature by
sampling, rather than an exact line integral or count of intersecting links.

## Two frames and persistent IDs

```julia
dt = 0.05
points1 = [SVector(1.02p[1] + 0.03p[2], 0.98p[2]) for p in points]
frame0 = Frame(points, links; ids=[10, 20, 30, 40])
frame1 = Frame(points1, voronoilinks(points1); ids=[10, 20, 30, 40])
r = analyze(grid, frame0, frame1; dt, reference=1.0)

r.M      # mean endpoint texture
r.B      # geometrical texture rate, C + C'
r.T      # topological texture rate
r.V      # symmetric statistical velocity gradient
r.Omega  # antisymmetric statistical rotation tensor
r.P      # symmetric topological rearrangement rate
r.U      # internal strain; nothing unless a reference is supplied
```

`analyze(grid, points0, points1; dt, links=VoronoiLinks(), ids0=..., ids1=...)`
generates each frame's links. A link generator can be any callable taking points
and returning index pairs.

IDs identify sites across frames, so point order and population may change.
They must be unique, hashable, and orderable. Without explicit IDs, identity is
the point index. Links incident on a birth/death appear/disappear too. Matching
uses the original full networks without retriangulating a reduced site set.
`commonlinks` returns consistently oriented index pairs in **both** frames;
`commondata` matches point arrays. `linkchanges` compares undirected index pairs
when the site indexing is the same.

`Frame` borrows point and ID storage. Do not mutate these arrays during analysis.
Concurrent callers can use separate output buffers; kernels do not spawn threads.

## Definitions and normalization

For a link vector `l`, texture is `m = l*l'`, and `M = mean(m)` (Eq. 3).
Conserved links use `lmid = (l0+l1)/2` and `dl = (l1-l0)/dt`:

| Quantity | Definition |
| --- | --- |
| `C` | Sum of `lmid * dl'`, divided by mean total count (C.7) |
| `B` | `C + C'` (C.8) |
| `T` | Appearing minus disappearing textures, divided by `dt` and mean total count (C.11) |
| `W` | `M⁺ * C` (17) |
| `V` | `(W + W')/2` (18) |
| `Omega` | `(W - W')/2` (19) |
| `P` | `-(M⁺ * T + T * M⁺)/4` (20) |
| `U` | `(log(M) - log(reference))/2` (14) |

In full-rank cells, `M⁺` is the ordinary inverse. Rank-deficient cells default
to a spectral Moore–Penrose inverse, with cutoff `sqrt(eps(T))` relative to the
largest eigenvalue. `singular=:error` requires full rank. No identity matrix is
substituted for singular texture. Empty cells have zero texture and rates.
Internal strain requires positive definiteness; `internal_strain` throws on
unresolved eigenvalues, or returns NaN with `invalid=:nan`. High-level analysis
uses NaN for undefined strain. A reference can be a positive scalar eigenvalue,
a positive definite matrix, or a field of reference matrices.

`W[i,j]` follows the paper's convention `∂v[j]/∂x[i]`, the transpose of the common
Jacobian convention. Counterclockwise rotation has positive `Omega[1,2]`.
**The printed Eq. C.9 appears transposed relative to C.7, B.13, and Eqs. 28–30.**
Julia follows `C = <l ⊗ dl/dt>`, recovering `W = ∇v` for anisotropic affine flow.
See [mathematical notes](docs/mathematics.md) for the finite-time balance and
corrections to Python.

`analyze` pools endpoint texture sums and counts before division. The denominator
for **all** rates is `count = (count0 + count1)/2`, rather than the count of
conserved or rearranged links. Average textures before taking logarithms.

## Cell crossings and transport

Conserved samples that change cells contribute half of C to each endpoint cell.
`conserved_count` can contain halves. Net incoming texture rate is returned in
`transport`, including entry/exit through the grid boundary. This is the
contribution `-div(J_M)`, rather than the rank-three flux J itself.

If S0 and S1 are the extensive sums from `texture_sum`, then, per cell,

```julia
(S1 - S0) / dt == count * (B + T + transport) # up to roundoff
```

This is an extensive balance. With changing counts or transport, B + T alone
does not equal the finite difference of normalized textures.

## Time pooling and reusable buffers

```julia
pooled = analyze_series(grid, [frame0, frame0], [frame1, frame1]; dt)

s = texture_sum(grid, points, links)
texture_sum!(s.sum, s.count, grid, points1, links)

geo = geometrical_sum(grid, points, points1, links; dt)
geometrical_sum!(geo.C, geo.count, grid, points, points1, links;
                dt, transport_buffer=geo.transport)
```

`analyze_series` accepts iterators of `Frame`s with variable site counts. It pools
extensive statistics before normalization and computes rates once. Each pair
has equal weight; fixed intervals give a uniform time average. `dt` may also
be an interval per pair. Frame and interval lengths must agree.

The `!` functions reset by default; `accumulate=true` adds to existing buffers.
Buffers must have the grid shape, appropriate static tensor type, and must not
alias inputs or each other. `texture_sum!` takes integer counts;
`geometrical_sum!` takes floating counts. Both use constant scratch space.

## Voronoi links

`voronoilinks` uses Qhull via MiniQhull, then extracts Voronoi facet adjacency.
Artificial co-spherical triangulation edges are removed: a square has four
links, and a cube has twelve. Degeneracy tolerance is relative to rescaled
coordinates; nearly degenerate configurations can change topology under small
perturbations. The strict `max_distance` cutoff matches Python. In 1D, consecutive
sites are neighbors. Empty/singleton sets have no links; two sites have one.
Larger sets must span their ambient dimension. Duplicate/nonfinite sites are
rejected instead of silently perturbed.

## Optional plotting and playground

Install and load a [Makie](https://makie.org/) backend in your application:

```julia
using CairoMakie
fig = Figure()
ax = Axis(fig[1,1]; aspect=DataAspect())
plotgrid!(ax, grid)
plotlinks!(ax, points, links; color=:gray)
plottexture!(ax, grid, M; scale=0.3, color=:blue)
save("texture.png", fig)
```

Ellipse semiaxes scale with absolute eigenvalues, as in the paper. Thin lines
mark positive eigenvalues. Zero tensors draw nothing; undefined strain is
omitted. `plottexture!` accepts Observable fields. Scalar maps use standard
[Makie](https://makie.org/) heatmaps with Grids' axis order.

```julia
using GLMakie
app = playground(; points0=points, points1, grid, dt, quantity=:T)
display(app.figure)
```

Left click adds/drags sites; right click removes them. Copy buttons preserve IDs.
The menu selects M, B, T, V, P, or U. Collinear editor configurations temporarily
have no links. Returned observables expose `sites`, `frames`, `results`, and
`quantity`. `app.set_frame!(i, points; ids=...)` and
`app.copy_frame!(source, destination)` support programmatic editing.

## Validation and performance

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=test test/runtests.jl
julia --project=. benchmark/benchmarks.jl 100000
```

Tests cover Grids boundaries in 1D–4D, polar and irregular grids, Float32 and
noncontiguous buffers, anisotropic affine kinematics, singular cells,
noncommuting logarithms, per-cell texture balance, population changes,
identity matching, pooling, degenerate Voronoi adjacency, bounded allocations,
rendered plots, and editor updates. Saved fixtures exercise the original Python
functions without requiring Python at test time. Regenerate them with
`python3 test/python_reference.py /path/to/python/textures`.

See [measured benchmarks](benchmark/RESULTS.md) and [runnable examples](examples/basic.jl).
