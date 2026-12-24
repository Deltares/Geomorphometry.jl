"""
    mask = skewness_balancing(A; iterations = 1, mean = nothing)

Return a Boolean mask the same size as `A`, with `true` for ground and `false` for objects and
non-finite values.

Skewness balancing [Bartels et al. (2006)](@cite bartelsDTMGenerationLIDAR2006) assumes roughly
normal ground elevations and a positive skew from higher objects. It rejects the highest values
until the remaining values are no longer positively skewed. Ties stay together and skewness near
zero counts as balanced.

`iterations` sets the maximum number of passes. Extra passes reapply the filter to the rejected
values while they are still positively skewed, as in [Bartels & Wei (2010)](@cite bartelsThresholdfreeObjectGround2010).
Use `typemax(Int)` to continue until the rejected values are balanced. A single elevation
threshold cannot separate objects and ground whose elevation ranges overlap.

When ground is scarce, supply an expected ground elevation as `mean`: a finite scalar or a
reference surface the same size as `A`. The filter balances deviations from this reference
instead of using the mean of the remaining values. A reference surface can account for sloped
terrain; cells with a non-finite reference are rejected. `iterations` has no effect with `mean`.
"""
function skewness_balancing(
        A::AbstractArray{<:Real};
        iterations::Integer = 1,
        mean::Union{Nothing, Real, AbstractArray{<:Real}} = nothing,
    )
    iterations >= 1 || throw(ArgumentError("`iterations` must be at least 1, got $iterations."))
    if mean isa AbstractArray
        if size(mean) != size(A)
            throw(DimensionMismatch("`mean` has size $(size(mean)), but `A` has size $(size(A))."))
        end
        # Convert to floating point to avoid unsigned wraparound.
        R = float.(A) .- mean
        center = 0.0
    else
        if !isnothing(mean) && !isfinite(mean)
            throw(ArgumentError("`mean` must be finite, got $mean."))
        end
        R = A
        center = mean
    end

    # Each pass works on a suffix of the same sorted values.
    v = sort!(filter(isfinite, vec(R)))
    nground = 0
    for pass in 1:iterations
        objects = view(v, (nground + 1):lastindex(v))
        isempty(objects) && break
        k = _balanced_length(objects, center)
        # An already balanced object set adds no ground.
        pass > 1 && k == length(objects) && break
        k == 0 && break
        nground += k
    end

    threshold = nground > 0 ? v[nground] : -Inf
    return isfinite.(R) .& (R .<= threshold)
end
@deprecate skb skewness_balancing

"""
    _balanced_length(v, nothing)

Return the length of the longest prefix of sorted `v` with nonpositive skewness, keeping ties
together. Skewness can cross zero more than once, so bisection can miss this prefix.
"""
function _balanced_length(v::AbstractVector{<:Real}, ::Nothing)
    Base.require_one_based_indexing(v)
    n = length(v)
    n == 0 && return 0
    # Shift and scale to limit rounding error and overflow in the moments.
    s = _unit_scale(max(abs(Float64(v[1])), abs(Float64(v[n]))))
    shift = Float64(v[1]) * s
    k = 0
    i = 0
    μ = M2 = M3 = 0.0  # Mean and sums of squared and cubed deviations.
    E = 0.0  # Magnitude of the M3 updates, for the zero tolerance.
    nupdates = 0
    j = 1
    while j <= n
        m = _runlength(v, j)
        # Merge central moments (Pébay, 2008) to avoid cancellation in sums of raw powers.
        δ = @inbounds(Float64(v[j])) * s - shift - μ
        fold = i / (i + m)
        fnew = m / (i + m)
        ΔM3 = δ^3 * fold * fnew * (i - m)
        ΔM3μ = 3 * δ * fnew * M2  # Use M2 before updating it.
        M3 += ΔM3 - ΔM3μ
        E += abs(ΔM3) + abs(ΔM3μ)
        M2 += δ^2 * i * fnew
        μ += δ * fnew
        i += m
        j += m
        nupdates += 1
        # M3 gives the sign of skewness; allow for rounding near zero.
        if M3 <= 8 * eps() * sqrt(nupdates) * E
            k = i
        end
    end
    return k
end

"""
    _balanced_length(v, center)

Return the length of the longest prefix of sorted `v` whose cubed deviations from `center`
sum to at most zero. Keep ties together.
"""
function _balanced_length(v::AbstractVector{<:Real}, center::Real)
    Base.require_one_based_indexing(v)
    n = length(v)
    n == 0 && return 0
    # Scale before subtracting to limit overflow in the cubed deviations.
    s = _unit_scale(max(abs(Float64(v[1])), abs(Float64(v[n])), abs(Float64(center))))
    c = Float64(center) * s
    k = 0
    i = 0
    S3 = 0.0
    E = 0.0
    nupdates = 0
    j = 1
    while j <= n
        m = _runlength(v, j)
        ΔS3 = m * (@inbounds(Float64(v[j])) * s - c)^3
        S3 += ΔS3
        E += abs(ΔS3)
        i += m
        j += m
        nupdates += 1
        if S3 <= 8 * eps() * sqrt(nupdates) * E
            k = i
        end
    end
    return k
end

# Power-of-two scaling preserves precision in the normal range.
_unit_scale(x::Float64) = iszero(x) ? 1.0 : ldexp(1.0, -clamp(exponent(x), -1000, 1000))

function _runlength(v::AbstractVector, j::Integer)
    m = 1
    @inbounds while j + m <= lastindex(v) && v[j + m] == v[j]
        m += 1
    end
    return m
end
