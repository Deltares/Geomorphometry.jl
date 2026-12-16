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
        @test new[defined] == old[defined]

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
        @test eltype(relative_elevation(Float32.(dem), stream; method = HAND(), cellsize = unit)) ==
              Float32
        # A nodata hole in the stream blocks flow, but the drainage above it is still drainage.
        hole = copy(dem)
        hole[15, 11] = NaN
        expected = .!interior .& .!stream
        expected[15, 11] = true
        for flow in (D8(), DInf(), FD8())
            h = relative_elevation(hole, stream; method = HAND(; method = flow), cellsize = unit)
            @test isnan.(h) == expected
        end
        # Drainage from the threshold, and the method as a function
        method = HAND(method = D8(), threshold = 20)
        @test isequal(relative_elevation(dem; method, cellsize = unit), method(dem; cellsize = unit))
        @test_logs relative_elevation(dem; method, cellsize = unit)
        @test_logs (:warn, r"No drainage cells") relative_elevation(
            [Float64(i + 2j) for i in 1:5, j in 1:5];
            method = HAND(method = D8(), threshold = 1.0e9),
            cellsize = unit,
        )
    end

    @testset "HAND stream burning" begin
        # Chain 1 → 2 → 3 → 4 → 5 (outlet); `order` lists receivers first.
        stream = [true, false, false, false, false]
        @test Geomorphometry._burn_dominant!(stream, [5, 4, 3, 2, 1], [2, 3, 4, 5, 0]) == trues(5)
        # Branches 1 → 2 → 5 and 3 → 4 → 5: only the stream branch is burned.
        stream = [true, false, false, false, false]
        @test Geomorphometry._burn_dominant!(stream, [5, 2, 4, 1, 3], [2, 5, 4, 5, 0]) ==
              [true, true, false, false, true]
    end

    @testset "HAND flow weights" begin
        R = Geomorphometry.eachcell(wavy)
        L = Geomorphometry._linearindices(wavy)
        receivers = Vector{eltype(R)}(undef, Geomorphometry._MAX_RECEIVERS)
        for flow in (DInf(), FD8())
            h = relative_elevation(wavy; method = HAND(method = flow, threshold = 200), cellsize = unit)
            acc, flowdirs = flowaccumulation(wavy; method = flow, cellsize = unit)
            order = Geomorphometry._receiver_order(wavy, flowdirs, R, L, unit)
            filled = similar(wavy)
            Geomorphometry._fill_flow_depressions!(filled, order, flowdirs, R, wavy, unit)
            # Mean of the heights via each receiver, weighted by the receiver's accumulation
            function weighted(i)
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], unit)
                ds = filter(d -> isfinite(h[d]), [L[receivers[q]] for q in 1:k])
                return sum(acc[d] * (h[d] + filled[i] - filled[d]) for d in ds) /
                       sum(acc[d] for d in ds)
            end
            cells = filter(i -> isfinite(h[i]) && h[i] > 0, eachindex(h))
            @test length(cells) > length(wavy) / 2
            bad = filter(i -> !isapprox(weighted(i), h[i]; rtol = 1.0e-5), cells)
            @test isempty(bad)
        end
    end

    @testset "Nearest" begin
        # Exact nearest drainage cell, also for cells that are not square
        mask = falses(37, 23)
        mask[[5, 100, 233, 400, 512, 600, 777, 801]] .= true
        cs = (2.0, 5.0)
        nearest = Geomorphometry._nearest_feature(mask, cs)
        C = CartesianIndices(mask)
        features = findall(mask)
        distance(a, b) = hypot((a[1] - b[1]) * cs[1], (a[2] - b[2]) * cs[2])
        @test all(distance(I, C[nearest[I]]) ≈ minimum(distance(I, F) for F in features) for I in C)
        @test all(iszero, Geomorphometry._nearest_feature(falses(4, 5), cs))
        # The sign of the cellsize does not matter
        flipped = Geomorphometry._nearest_feature(mask, (2.0, -5.0))
        @test all(distance(I, C[flipped[I]]) ≈ distance(I, C[nearest[I]]) for I in C)

        dem, stream, lateral, interior = rimmed_valley()
        r = relative_elevation(dem, stream; method = Nearest(), cellsize = unit)
        @test all(iszero, r[stream])
        @test r[interior] ≈ lateral[interior]
        @test eltype(relative_elevation(Float32.(dem), stream; method = Nearest(), cellsize = unit)) ==
              Float32
        # Drainage cells without elevation are ignored, and NaN cells give NaN
        hole = copy(dem)
        hole[15, 11] = NaN
        r = relative_elevation(hole, stream; method = Nearest(), cellsize = unit)
        @test isnan.(r) == isnan.(hole)
        @test all(x -> isfinite(x) && x >= 0, r[interior .& .!isnan.(hole)])
        # Unsigned integers are subtracted in floating point
        dem16 = UInt16[5 5 5; 4 5 6]
        mask16 = falses(2, 3)
        mask16[1, 1] = true
        @test relative_elevation(dem16, mask16; method = Nearest(), cellsize = unit) == [0 0 0; -1 0 1]
        # Drainage from the threshold, with the flow method and cellsize of the method
        cs2 = (2.0, 2.0)
        drainage = flowaccumulation(dem; method = DInf(), cellsize = cs2)[1] .>= 80  # 20 cells
        r = relative_elevation(dem; method = Nearest(flow = DInf(), threshold = 80), cellsize = cs2)
        @test any(drainage)
        @test iszero.(r) == drainage
        @test all(isfinite, r)
    end
end
