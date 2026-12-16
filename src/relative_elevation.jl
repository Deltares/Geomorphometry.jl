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
`drainage` mask, the drainage cells are the cells with an upslope area of at least the
`threshold` (in m²) of `method`; [`HAND`](@ref) extends them downstream so that the network
is connected. A `drainage` mask is `true` on the drainage cells and must have the axes of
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

# Mark the dominant receiver of every stream cell as stream, so the network stays connected
# down to an outlet. `order` lists receivers first, so in reverse every donor comes first.
function _burn_dominant!(stream, order, dominant)
    for i in Iterators.reverse(order)
        stream[i] && dominant[i] > 0 && (stream[dominant[i]] = true)
    end
    return stream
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

"""
    HAND(; method=DInf(), threshold=1e6, aggregate=FlowWeighted())

Height Above Nearest Drainage [nobreHeightNearestDrainage2011](@cite) as method for
[`relative_elevation`](@ref). Follows the flow directions of `method` ([`D8`](@ref),
[`DInf`](@ref) or [`FD8`](@ref)) over the depression-filled DEM from each cell to a drainage
cell. Without a drainage mask, the drainage cells are the cells with an upslope area of at
least `threshold` (in m²). This network is extended downstream along the dominant receiver
(the receiver with the largest flow accumulation) of each drainage cell, so that it stays
connected down to an outlet.

With multiple flow directions, `aggregate` combines the heights reached via each direction,
like the statistics of [Tesfa et al. (2011)](@cite tesfaExtractionHydrologicalProximity2011):
[`FlowWeighted`](@ref), [`Minimum`](@ref) or [`Maximum`](@ref). Directions whose flow leaves
the grid without reaching drainage are ignored, so a cell is `NaN` only if none of its
directions reaches drainage. `NaN` cells in the DEM block the flow: crop or fill nodata
borders first.

Differences from [`height_above_nearest_drainage`](@ref): cells whose flow leaves the grid
without reaching drainage are `NaN` instead of 0, and for [`DInf`](@ref) and [`FD8`](@ref)
the network is extended along the dominant receiver instead of along the priority-flood path,
so the results differ.
"""
Base.@kwdef struct HAND{M <: FlowDirectionMethod, T <: Real, A <: FlowAggregation} <:
                   RelativeElevationMethod
    method::M = DInf()
    threshold::T = 1.0e6  # a type parameter, so `threshold = 200` works too
    aggregate::A = FlowWeighted()
end

function _relative_elevation(m::HAND, dem, drainage, cellsize)
    acc, flowdirs = flowaccumulation(dem; method = m.method, cellsize)
    R = eachcell(dem)
    L = _linearindices(dem)
    order = _receiver_order(dem, flowdirs, R, L, cellsize)
    stream = if isnothing(drainage)
        network = acc .>= m.threshold
        any(network) || @warn(
            "No drainage cells: no upslope area reaches the threshold of $(m.threshold) m². " *
            "Lower the threshold or check the cellsize."
        )
        _burn_dominant!(network, order, _dominant_receivers(flowdirs, acc, R, L, cellsize))
    else
        drainage
    end

    filled = similar(dem, promote_type(Float32, eltype(dem)))
    _fill_flow_depressions!(filled, order, flowdirs, R, dem, cellsize)
    output = fill!(similar(filled), NaN)
    receivers = Vector{eltype(R)}(undef, _MAX_RECEIVERS)
    values = Vector{eltype(output)}(undef, _MAX_RECEIVERS)
    weights = Vector{eltype(acc)}(undef, _MAX_RECEIVERS)
    for i in order
        isfinite(filled[i]) || continue
        if stream[i]
            output[i] = 0
            continue
        end
        k = _receivers!(receivers, flowdirs[i], R[i], cellsize)
        n = 0
        for q in 1:k
            d = L[receivers[q]]
            value = output[d] + filled[i] - filled[d]
            isfinite(value) || continue
            n += 1
            values[n] = value
            weights[n] = acc[d]
        end
        # No receiver with a height: the flow leaves the grid without reaching drainage.
        n > 0 && (output[i] = _aggregate(m.aggregate, view(values, 1:n), view(weights, 1:n)))
    end
    return output
end
