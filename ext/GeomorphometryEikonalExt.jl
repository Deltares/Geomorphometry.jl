module GeomorphometryEikonalExt

using Geomorphometry
using Eikonal: Eikonal

"""
    spread(::FastSweeping, points::Vector{CartesianIndex{2}}, initial::AbstractMatrix{<:Real}, friction::AbstractMatrix{<:Real}; cellsize=cellsize(friction), limit=Inf)

Total friction distance spread from `points` as described by [Zhao, H (2005)](@cite zhaoFastSweepingMethod2005).
Requires square cells, as Eikonal.jl uses a single grid spacing.

# Output
- Total friction distance, an array like `friction` with a floating-point element type

# Arguments
- `points::Vector{CartesianIndex}` Source cells to spread from
- `initial::AbstractMatrix{<:Real}` Initial values of the result at the source cells
- `friction::Matrix{<:Real}` Friction (cost per unit distance) per cell
- `cellsize=cellsize(friction)` Cell size, used to scale distances
- `limit=Inf` Value for unreached cells
"""
function Geomorphometry.spread(
    fs::Geomorphometry.FastSweeping,
    points,
    initial,
    friction;
    cellsize = Geomorphometry.cellsize(friction),
    limit = Inf,
)
    δx, δy = abs.(cellsize)
    δx ≈ δy || throw(
        ArgumentError(
            "FastSweeping requires square cells, as Eikonal.jl uses a single grid spacing. Got cellsize $cellsize; use Tomlin() or Eastman() instead.",
        ),
    )
    # Eikonal.jl solves on the corners (vertices) of its cells. We use these vertices as
    # our cell centres, so its cells lie between four of our cells and get their mean
    # friction, scaled from cost per unit distance to cost per cell.
    n, m = size(friction)
    f = friction
    σ = fill(typemax(float(eltype(f))), n, m)
    @views σ[1:(n - 1), 1:(m - 1)] .=
        δx .* (
            f[1:(end - 1), 1:(end - 1)] .+ f[2:end, 1:(end - 1)] .+ f[1:(end - 1), 2:end] .+
            f[2:end, 2:end]
        ) ./ 4

    solver = Eikonal.FastSweeping(σ)
    for I in points
        solver.t[I] = initial[I]
    end
    Eikonal.sweep!(solver; nsweeps = fs.iterations, verbose = fs.debug, epsilon = fs.eps)
    result = similar(friction, float(eltype(friction)))
    result .= min.(view(solver.t, 1:n, 1:m), limit)
    return result
end

end
