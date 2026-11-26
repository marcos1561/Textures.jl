"""
    plotlinks!(axis, points, links; kwargs...)

Draw a 2D network using Makie. Load a backend such as CairoMakie or GLMakie first.
"""
function plotlinks! end

"""
    plottexture!(axis, grid, tensors; scale=1, resolution=64, kwargs...)

Draw 2D symmetric tensor ellipses at cell centers with Makie. Semiaxes are
proportional to absolute eigenvalues (not square roots), as in the paper;
positive eigenvalues also get axis lines. Zero tensors draw nothing.
Returns `(ellipses, axes)` plot handles. `tensors` can be an Observable field.
"""
function plottexture! end

"""
    playground(; points0, points1=copy(points0), grid, dt=1, quantity=:M, ...)

Interactive Makie two-frame network editor. Load GLMakie for mouse interaction.
Left click adds or drags sites; right click removes them. Copy buttons preserve
site IDs across frames. Returns a figure and observable state; see README.
"""
function playground end
