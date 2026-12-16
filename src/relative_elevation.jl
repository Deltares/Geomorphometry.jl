"""
    RelativeElevationMethod

Abstract type for the methods of [`relative_elevation`](@ref): [`HAND`](@ref),
[`Spread`](@ref) and [`Nearest`](@ref).
"""
abstract type RelativeElevationMethod end

"""
    FlowAggregation

Abstract type for combining the heights reached via multiple flow directions in
[`HAND`](@ref): [`FlowWeighted`](@ref), [`Minimum`](@ref) and [`Maximum`](@ref).
"""
abstract type FlowAggregation end

"""
    FlowWeighted()

Combine the heights reached via multiple flow directions by their mean, weighted by the flow
accumulation (upslope area) of each receiving cell.
"""
struct FlowWeighted <: FlowAggregation end

"""
    Minimum()

Combine the heights reached via multiple flow directions by their minimum: the lowest rise
above any drainage reached via any direction.
"""
struct Minimum <: FlowAggregation end

"""
    Maximum()

Combine the heights reached via multiple flow directions by their maximum: the highest rise
above any drainage reached via any direction.
"""
struct Maximum <: FlowAggregation end

function _aggregate(::FlowWeighted, values, weights)
    total = zero(promote_type(eltype(values), eltype(weights)))
    weight = zero(eltype(weights))
    for (value, w) in zip(values, weights)
        total += value * w
        weight += w
    end
    return total / weight
end
_aggregate(::Minimum, values, weights) = minimum(values)
_aggregate(::Maximum, values, weights) = maximum(values)

# `_relative_elevation(method, dem, drainage, cellsize)`: `drainage` is `nothing` or a boolean
# mask with the axes of `dem`. Returns a floating-point array like `dem`, `NaN` where unreached.
function _relative_elevation end

"""
    relative_elevation(dem; method=HAND(), cellsize=cellsize(dem))
    relative_elevation(dem, drainage::AbstractArray{Bool}; method=HAND(), cellsize=cellsize(dem))

Relative elevation model (REM): the height of each cell above the drainage network. Without a
`drainage` mask, the drainage cells have an upslope area of at least the `threshold` (in m²)
of `method`. A `drainage` mask is `true` on the drainage cells and must have the axes of
`dem`. `cellsize` scales the horizontal distances and is derived from `dem` by default.
Cells that are not connected to the drainage are `NaN`.

Methods:
- [`HAND`](@ref): height above the drainage reached by following the flow directions.
- [`Spread`](@ref): friction distance from the drainage over the slope, not across divides.
- [`Nearest`](@ref): height above the nearest drainage cell in a straight line.

A method can also be called directly: `HAND()(dem)` equals `relative_elevation(dem; method = HAND())`,
and `HAND()(dem, drainage)` equals `relative_elevation(dem, drainage; method = HAND())`.
"""
relative_elevation(
    dem;
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
) = _relative_elevation(method, dem, nothing, cellsize)
function relative_elevation(
    dem,
    drainage::AbstractArray{Bool};
    method::RelativeElevationMethod = HAND(),
    cellsize = cellsize(dem),
)
    axes(drainage) == axes(dem) || throw(
        DimensionMismatch(
            "drainage has axes $(axes(drainage)), but dem has axes $(axes(dem))",
        ),
    )
    return _relative_elevation(method, dem, drainage, cellsize)
end

(method::RelativeElevationMethod)(dem, args...; cellsize = cellsize(dem)) =
    relative_elevation(dem, args...; method, cellsize)

const _MAX_RECEIVERS = 8  # receivers per cell on a grid with eight neighbours

function _linearindices(dem)
    L = similar(dem, Int)
    L .= LinearIndices(dem)
    return L
end

# Store the receivers of `cell` in `receivers` and return their number. `receivers` must hold
# at least `_MAX_RECEIVERS` cells. `cellsize` must be the one passed to `flowaccumulation`,
# because its signs orient the directions.
function _receivers!(receivers, flowdir, cell, cellsize)
    ispit(flowdir) && return 0
    RelativeIndex = typeof(cell - cell)
    k = 0
    for relative in _relativeindices(RelativeIndex, flowdir, cell, cellsize)
        k += 1
        receivers[k] = cell + relative
    end
    return k
end

# Linear index of the receiver with the largest flow accumulation, 0 for outlets. Ties go to
# the first receiver in the order in which the direction is decoded.
function _dominant_receivers(flowdirs, acc, R, L, cellsize)
    dominant = zeros(Int, length(R))
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
    for i in eachindex(dominant)
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        k == 0 && continue
        best = L[receivers[1]]
        for q in 2:k
            j = L[receivers[q]]
            acc[j] > acc[best] && (best = j)
        end
        dominant[i] = best
    end
    return dominant
end

# Linear indices in an order in which every cell comes after all of its receivers. Throws if
# some cells drain into a cycle or outside the grid. Assumes that `neighbors` is symmetric: a
# receiver lists its donors as neighbours.
function _receiver_order(dem, flowdirs, R, L, cellsize)
    n = length(R)
    pending = zeros(Int8, n)
    queue = Vector{Int}(undef, n)
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
    tail = 0
    for i in 1:n
        pending[i] = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        if iszero(pending[i])
            tail += 1
            queue[tail] = i
        end
    end
    head = 0
    while head < tail
        head += 1
        cell = R[queue[head]]
        for neighbor in neighbors(dem, cell)
            j = L[neighbor]
            pending[j] > 0 || continue
            k = _receivers!(receivers, flowdirs[j], neighbor, cellsize)
            for q in 1:k
                receivers[q] == cell || continue
                pending[j] -= 1
                if iszero(pending[j])
                    tail += 1
                    queue[tail] = j
                end
            end
        end
    end
    tail == n || error(
        "Flow directions do not form an acyclic graph within the grid: ",
        n - tail, " of ", n, " cells drain into a cycle or outside the grid.",
    )
    return queue
end
