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
