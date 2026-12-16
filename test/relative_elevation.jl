struct EchoMethod <: Geomorphometry.RelativeElevationMethod end
Geomorphometry._relative_elevation(::EchoMethod, dem, drainage, cellsize) = (drainage, cellsize)

@testset "relative elevation" begin
    @testset "aggregations" begin
        values, weights = [1.0, 3.0], Float32[1, 4]
        @test Geomorphometry._aggregate(FlowWeighted(), values, weights) ≈ 2.6
        @test Geomorphometry._aggregate(Minimum(), values, weights) == 1
        @test Geomorphometry._aggregate(Maximum(), values, weights) == 3
        @test Geomorphometry._aggregate(
            FlowWeighted(),
            view(values, 1:2),
            view(weights, 1:2),
        ) ≈ 2.6
    end
    @testset "entry point" begin
        dem = ones(3, 4)
        m = falses(3, 4)
        @test relative_elevation(dem; method = EchoMethod(), cellsize = (2, 2)) ==
              (nothing, (2, 2))
        @test relative_elevation(dem, m; method = EchoMethod(), cellsize = (2, 2))[1] === m
        @test EchoMethod()(dem, m; cellsize = (2, 2))[1] === m
        @test EchoMethod()(ones(3, 4)) == (nothing, (1.0, 1.0))
        @test_throws DimensionMismatch relative_elevation(
            dem,
            falses(4, 3);
            method = EchoMethod(),
            cellsize = (1, 1),
        )
    end

    # Smooth test surface without flats
    x = range(0, 6π; length = 120)
    y = range(0, 4π; length = 90)
    wavy = [50 + 10sin(a) * cos(b / 2) + 0.3a + 0.2b for a in x, b in y]
    unit = (1.0, 1.0)

    @testset "receivers from a direction field" begin
        for cs in ((1.0, 1.0), (2.0, -3.0)), flow in (D8(), DInf(), FD8())
            acc, flowdirs = flowaccumulation(wavy; method = flow, cellsize = cs)
            R = Geomorphometry.eachcell(wavy)
            L = Geomorphometry._linearindices(wavy)
            order = Geomorphometry._receiver_order(wavy, flowdirs, R, L, cs)
            dominant = Geomorphometry._dominant_receivers(flowdirs, acc, R, L, cs)
            @test length(order) == length(wavy)
            position = zeros(Int, length(wavy))
            position[order] .= eachindex(order)
            receivers = Vector{eltype(R)}(undef, Geomorphometry._MAX_RECEIVERS)
            # Every cell comes after its receivers, and the dominant receiver is the
            # receiver with the largest accumulation.
            function ok(i)
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], cs)
                k == 0 && return dominant[i] == 0
                indices = [L[receivers[q]] for q in 1:k]
                return all(j -> position[j] < position[i], indices) &&
                       dominant[i] in indices && acc[dominant[i]] == maximum(acc[indices])
            end
            bad = filter(i -> !ok(i), eachindex(wavy))
            @test isempty(bad)
        end
    end

    @testset "incomplete receiver order" begin
        dem = rand(5, 5)
        R, L = CartesianIndices(dem), Geomorphometry._linearindices(dem)
        cycle = fill(FlowDirection{D8D, UInt8}(0), size(dem))
        cycle[2, 2] = FlowDirection{D8D}(CartesianIndex(1, 0))
        cycle[3, 2] = FlowDirection{D8D}(CartesianIndex(-1, 0))
        @test_throws ErrorException Geomorphometry._receiver_order(dem, cycle, R, L, (1, 1))
        outside = fill(FlowDirection{D8D, UInt8}(0), size(dem))
        outside[1, 1] = FlowDirection{D8D}(CartesianIndex(-1, 0))
        @test_throws ErrorException Geomorphometry._receiver_order(dem, outside, R, L, (1, 1))
    end

    # V-shaped valley draining to the outlet (1, c), with a high rim around it.
    function rimmed_valley(; n = 31, m = 21, c = 11)
        dem = [abs(j - c) + 0.01 * (i - 1) for i in 1:n, j in 1:m]
        for i in 1:n, j in 1:m
            onrim = i == 1 || i == n || j == 1 || j == m
            onrim && !(i == 1 && j == c) && (dem[i, j] += 100)
        end
        stream = [j == c for i in 1:n, j in 1:m]
        lateral = [Float64(abs(j - c)) for i in 1:n, j in 1:m]
        interior = falses(n, m)
        interior[2:(end - 1), 2:(end - 1)] .= true
        return dem, stream, lateral, interior
    end

    @testset "HAND" begin
        # Same values as height_above_nearest_drainage, except where flow leaves the grid
        new = relative_elevation(
            wavy;
            method = HAND(method = D8(), threshold = 200, aggregate = Minimum()),
            cellsize = unit,
        )
        old = height_above_nearest_drainage(wavy; method = D8(), threshold = 200, cellsize = unit)
        defined = isfinite.(new)
        @test count(defined) > length(wavy) / 2
        @test new[defined] ≈ old[defined]

        dem, stream, lateral, interior = rimmed_valley()
        for flow in (D8(), DInf(), FD8()), aggregate in (FlowWeighted(), Minimum())
            h = relative_elevation(dem, stream; method = HAND(; method = flow, aggregate), cellsize = unit)
            @test all(iszero, h[stream])
            @test all(isnan, h[.!interior .& .!stream])  # rim: flow leaves the grid
            # Within two valley slopes (1% each) of the lateral height
            @test all(abs.(h[interior] .- lateral[interior]) .<= 0.02 .* lateral[interior] .+ 1e-9)
        end
        for flow in (DInf(), FD8())
            low, mid, high = (
                relative_elevation(dem, stream; method = HAND(; method = flow, aggregate), cellsize = unit)
                for aggregate in (Minimum(), FlowWeighted(), Maximum())
            )
            @test all(low[interior] .<= mid[interior] .+ 1e-12)
            @test all(mid[interior] .<= high[interior] .+ 1e-12)
        end
        # Drainage from the threshold, and the method as a function
        method = HAND(method = D8(), threshold = 20)
        @test isequal(relative_elevation(dem; method, cellsize = unit), method(dem; cellsize = unit))
    end
end
