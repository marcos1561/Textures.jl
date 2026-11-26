# Measured results

Measured on 2026-11-25, Julia 1.13.4, CPU reported by Julia as `skylake`, one
Julia thread; StaticArrays 1.9.25 and MiniQhull 0.4.0. Values are the minimum of
five warmed runs (three for Voronoi). These are local measurements, not portable
performance guarantees.

100,000 two-dimensional links, three samples per link, 40 × 40 regular grid:

| Operation | Time | Throughput | Julia allocated bytes |
| --- | ---: | ---: | ---: |
| `texture_sum` | 6.91 ms | 14.47 million links/s | 64,176 |
| `texture_sum!` | 6.86 ms | 14.58 million links/s | 0 |
| `geometrical_sum!` including transport | 17.51 ms | 5.71 million links/s | 0 |

`voronoilinks` on 10,000 random two-dimensional sites took 97.75 ms and allocated
12.66 MB. Degenerate configurations perform additional dual-geometry checks;
their timing can differ. The initial implementation checked every edge and took
386 ms / 102.87 MB on the same input. The final implementation uses static
circumcenter calculations and restricts dual-rank checks to degeneracy candidates.

For context, the original Python `bin_texture_sum` function took 143.29 ms
(0.70 million links/s), with 29.82 MB peak traced memory, on an equivalent-sized
input. That run used Python 3.14.3, NumPy 2.4.3, and the fixture's NumPy grid
adapter. **This comparison includes the adapter's reduction implementation;
it is not a measurement against the original Python Grids package.** The input
distributions are equivalent, but the language-specific RNGs produce different
coordinates. Python peak memory and Julia allocated bytes are different metrics.

Reproduce:

```sh
julia --project=. benchmark/benchmarks.jl 100000
python3 benchmark/python_baseline.py /path/to/python/textures 100000
```

Both Julia streaming kernels include input validation in the timed call.
Performance tests also check that allocations do not grow with link count.
