struct EchoMethod <: Geomorphometry.RelativeElevationMethod end
Geomorphometry._relative_elevation(::EchoMethod, dem, drainage, cellsize) =
    (drainage, cellsize)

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
        m[1, 1] = true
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
        # Warns if no drainage cell has a finite elevation, as the result is then all NaN
        @test_logs relative_elevation(dem, m; method = EchoMethod(), cellsize = (2, 2))
        nodata = copy(dem)
        nodata[1, 1] = NaN
        for (z, mask) in ((dem, falses(3, 4)), (nodata, m))
            @test_logs (:warn, r"no cell with a finite elevation") relative_elevation(
                z,
                mask;
                method = EchoMethod(),
                cellsize = (2, 2),
            )
        end
        for method in (HAND(), Spread(), Nearest())
            r = @test_logs (:warn, r"no cell with a finite elevation") relative_elevation(
                [Float64(i + 2j) for i in 1:5, j in 1:5],
                falses(5, 5);
                method,
                cellsize = (1, 1),
            )
            @test all(isnan, r)
        end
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
                       dominant[i] in indices &&
                       acc[dominant[i]] == maximum(acc[indices])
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
        @test_throws ErrorException Geomorphometry._receiver_order(
            dem,
            outside,
            R,
            L,
            (1, 1),
        )
    end

    # V-shaped valley (`side` and `down` slopes) draining to the outlet (1, c), with a high rim.
    function rimmed_valley(; n = 31, m = 21, c = 11, side = 1.0, down = 0.01)
        dem = [side * abs(j - c) + down * (i - 1) for i in 1:n, j in 1:m]
        for i in 1:n, j in 1:m
            onrim = i == 1 || i == n || j == 1 || j == m
            onrim && !(i == 1 && j == c) && (dem[i, j] += 100)
        end
        stream = [j == c for i in 1:n, j in 1:m]
        lateral = [side * abs(j - c) for i in 1:n, j in 1:m]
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
        old = height_above_nearest_drainage(
            wavy;
            method = D8(),
            threshold = 200,
            cellsize = unit,
        )
        defined = isfinite.(new)
        @test count(defined) > length(wavy) / 2
        @test new[defined] == old[defined]

        dem, stream, lateral, interior = rimmed_valley()
        for flow in (D8(), DInf(), FD8()), aggregate in (FlowWeighted(), Minimum())
            h = relative_elevation(
                dem,
                stream;
                method = HAND(; method = flow, aggregate),
                cellsize = unit,
            )
            @test all(iszero, h[stream])
            @test all(isnan, h[.!interior .& .!stream])  # rim: flow leaves the grid
            # Within two valley slopes (1% each) of the lateral height
            @test all(
                abs.(h[interior] .- lateral[interior]) .<=
                0.02 .* lateral[interior] .+ 1e-9,
            )
        end
        for flow in (DInf(), FD8())
            low, mid, high = (
                relative_elevation(
                    dem,
                    stream;
                    method = HAND(; method = flow, aggregate),
                    cellsize = unit,
                ) for aggregate in (Minimum(), FlowWeighted(), Maximum())
            )
            @test all(low[interior] .<= mid[interior] .+ 1e-12)
            @test all(mid[interior] .<= high[interior] .+ 1e-12)
        end
        @test eltype(
            relative_elevation(Float32.(dem), stream; method = HAND(), cellsize = unit),
        ) == Float32
        # A nodata hole in the stream blocks flow, but the drainage above it is still drainage.
        hole = copy(dem)
        hole[15, 11] = NaN
        expected = .!interior .& .!stream
        expected[15, 11] = true
        for flow in (D8(), DInf(), FD8())
            h = relative_elevation(
                hole,
                stream;
                method = HAND(; method = flow),
                cellsize = unit,
            )
            @test isnan.(h) == expected
        end
        # Drainage from the threshold, and the method as a function
        method = HAND(method = D8(), threshold = 20)
        @test isequal(
            relative_elevation(dem; method, cellsize = unit),
            method(dem; cellsize = unit),
        )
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
        @test Geomorphometry._burn_dominant!(stream, [5, 4, 3, 2, 1], [2, 3, 4, 5, 0]) ==
              trues(5)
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
            h = relative_elevation(
                wavy;
                method = HAND(method = flow, threshold = 200),
                cellsize = unit,
            )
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
        @test all(
            distance(I, C[nearest[I]]) ≈ minimum(distance(I, F) for F in features) for
            I in C
        )
        @test all(iszero, Geomorphometry._nearest_feature(falses(4, 5), cs))
        # The sign of the cellsize does not matter
        flipped = Geomorphometry._nearest_feature(mask, (2.0, -5.0))
        @test all(distance(I, C[flipped[I]]) ≈ distance(I, C[nearest[I]]) for I in C)

        dem, stream, lateral, interior = rimmed_valley()
        r = relative_elevation(dem, stream; method = Nearest(), cellsize = unit)
        @test all(iszero, r[stream])
        @test r[interior] ≈ lateral[interior]
        @test eltype(
            relative_elevation(Float32.(dem), stream; method = Nearest(), cellsize = unit),
        ) == Float32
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
        @test relative_elevation(dem16, mask16; method = Nearest(), cellsize = unit) ==
              [0 0 0; -1 0 1]
        # Drainage from the threshold, with the flow method and cellsize of the method
        cs2 = (2.0, 2.0)
        drainage = flowaccumulation(dem; method = DInf(), cellsize = cs2)[1] .>= 80  # 20 cells
        r = relative_elevation(
            dem;
            method = Nearest(flow = DInf(), threshold = 80),
            cellsize = cs2,
        )
        @test any(drainage)
        @test iszero.(r) == drainage
        @test all(isfinite, r)
    end

    # Two valleys (floors 0 and 5, ridge of 10 at column 28) sloping 1% to the outlets
    # (1, 6) and (1, 36), with a high rim elsewhere.
    function two_valleys(; n = 21)
        profile = [
            j <= 6 ? 6.0 - j :
            j <= 28 ? 10 * (j - 6) / 22 : j <= 36 ? 10 - 5 * (j - 28) / 8 : 5.0 + (j - 36) for j in 1:41
        ]
        dem = [profile[j] + 0.01 * (i - 1) for i in 1:n, j in 1:41]
        for i in 1:n, j in 1:41
            onrim = i == 1 || i == n || j == 1 || j == 41
            onrim && !(i == 1 && (j == 6 || j == 36)) && (dem[i, j] += 100)
        end
        streams = [j == 6 || j == 36 for i in 1:n, j in 1:41]
        return dem, streams, profile
    end

    # Y-shaped valley with 1:1 side slopes and a high rim: a stem from the outlet (1, 21) up to
    # the confluence (15, 21), a gentle branch up to the left and a steep branch up to the right.
    function y_valley(; n = 41)
        floor = [((i, 21), 0.01 * (i - 1)) for i in 1:15]
        for t in 1:18
            push!(
                floor,
                ((15 + t, 21 - t), 0.14 + 0.01 * t),
                ((15 + t, 21 + t), 0.14 + 0.5 * t),
            )
        end
        dem = [
            minimum(z + hypot(i - p[1], j - p[2]) for (p, z) in floor) for
            i in 1:n, j in 1:n
        ]
        for i in 1:n, j in 1:n
            onrim = i == 1 || i == n || j == 1 || j == n
            onrim && !(i == 1 && j == 21) && (dem[i, j] += 100)
        end
        stream = falses(n, n)
        for (p, _) in floor
            stream[p...] = true
        end
        return dem, stream
    end

    # Valley with a flat floor 7 cells wide, sloping 0.1% (with a little noise) to the outlets
    # (1, 20:22), with 1:1 side slopes and a high rim.
    function floodplain(; n = 61, m = 41, c = 21)
        dem = [
            max(abs(j - c) - 3, 0) + 0.001 * (i - 1) + 0.001 * (1 + sin(7.3i + 3.1j))
            for i in 1:n, j in 1:m
        ]
        for i in 1:n, j in 1:m
            onrim = i == 1 || i == n || j == 1 || j == m
            onrim && !(i == 1 && abs(j - c) <= 1) && (dem[i, j] += 100)
        end
        return dem
    end

    @testset "Spread" begin
        # tan(slope) friction: the height climbed, within half a cell of relief
        dem, stream, lateral, _ = rimmed_valley()
        s = relative_elevation(dem, stream; method = Spread(), cellsize = unit)
        inner = falses(size(dem))
        inner[3:(end - 2), 3:(end - 2)] .= true
        @test all(iszero, s[stream])
        @test all(abs.(s[inner] .- lateral[inner]) .<= 0.6)
        # The friction is per metre, so other cell sizes climb the same height
        s = relative_elevation(dem, stream; method = Spread(), cellsize = (2.0, -3.0))
        @test all(abs.(s[inner] .- lateral[inner]) .<= 0.6)

        # Column 26 drains to the low valley: its height above that stream (9.1), not the
        # cheaper climb over the ridge from the high valley (5.9).
        dem, streams, profile = two_valleys()
        r = relative_elevation(dem, streams; method = Spread(), cellsize = unit)
        @test all(abs.(r[3:19, 26] .- profile[26]) .<= 0.6)
        @test all(isfinite, r[2:(end - 1), 2:(end - 1)])  # divide cells get a value too

        # Only the friction changes, so any spread method works
        f = relative_elevation(
            dem,
            streams;
            method = Spread(method = Geomorphometry.FastSweeping()),
            cellsize = unit,
        )
        inner = falses(size(dem))
        inner[3:(end - 2), 3:(end - 2)] .= true
        @test isapprox(f[inner], r[inner]; rtol = 0.1)
        e = relative_elevation(
            dem,
            streams;
            method = Spread(method = Eastman()),
            cellsize = unit,
        )
        @test isapprox(e[inner], r[inner]; rtol = 0.1)
        # Eastman and Tomlin both find the exact friction distance, after the relaxation
        @test maximum(abs.(e[inner] .- r[inner])) <= 1.0e-9

        # The result type follows the DEM
        @test eltype(r) == Float64
        @test eltype(
            relative_elevation(Float32.(dem), streams; method = Spread(), cellsize = unit),
        ) == Float32

        # Drainage from the threshold: only the drainage cells cost nothing
        network = flowaccumulation(dem; method = D8(), cellsize = unit)[1] .>= 20
        t = relative_elevation(dem; method = Spread(threshold = 20), cellsize = unit)
        @test any(network)
        @test iszero.(t) == network
        # A DInf network from the threshold has gaps; it is extended downstream, as for HAND
        acc = flowaccumulation(wavy; method = DInf(), cellsize = unit)[1]
        t = relative_elevation(
            wavy;
            method = Spread(flow = DInf(), threshold = 50),
            cellsize = unit,
        )
        @test all(iszero, t[acc .>= 50])
        @test count(iszero, t) > count(acc .>= 50)

        # NaN cells give NaN, and the other drainage cells stay drainage
        dem, stream, _, _ = rimmed_valley()
        hole = copy(dem)
        hole[15, 11] = NaN
        h = relative_elevation(hole, stream; method = Spread(), cellsize = unit)
        @test isnan(h[15, 11])
        @test all(iszero, h[stream .& .!isnan.(hole)])
        # Cells next to nodata climb at the rise over run to their finite neighbours
        dem, stream, lateral, _ =
            rimmed_valley(; n = 41, m = 31, c = 16, side = 0.05, down = 0.001)
        dem[20:21, 20:21] .= NaN
        h = relative_elevation(dem, stream; method = Spread(), cellsize = unit)
        ring = falses(size(dem))
        ring[19:22, 19:22] .= true
        ring[20:21, 20:21] .= false
        @test all(abs.(h[ring] .- lateral[ring]) .<= 0.03)

        # Catchments follow the flow to the drainage, so cells are NaN where HAND is NaN: where
        # the flow leaves the grid without reaching drainage.
        for flow in (D8(), DInf(), FD8()), threshold in (50, 200)
            r = relative_elevation(
                wavy;
                method = Spread(; flow, threshold),
                cellsize = unit,
            )
            h = relative_elevation(
                wavy;
                method = HAND(; method = flow, threshold),
                cellsize = unit,
            )
            @test isnan.(r) == isnan.(h)
        end
        # A connected drainage mask is one link, also where it is wider than a flow path or flow
        # paths miss it, so the floodplain climbs from the river.
        dem = floodplain()
        lateral = [max(abs(j - 21) - 3, 0.0) for i in axes(dem, 1), j in axes(dem, 2)]
        inner = falses(size(dem))
        inner[3:(end - 2), 3:(end - 2)] .= true
        method = Spread(threshold = 50)  # each lane drains more than the threshold
        for width in (1, 3, 5)
            mask = [abs(j - 21) <= width ÷ 2 for i in axes(dem, 1), j in axes(dem, 2)]
            @test allequal(
                Geomorphometry._spread_setup(method, dem, mask, unit).labels[mask],
            )
            r = relative_elevation(dem, mask; method, cellsize = unit)
            h = relative_elevation(dem, mask; method = HAND(method = D8()), cellsize = unit)
            @test isnan.(r) == isnan.(h)
            ok = inner .& isfinite.(r)
            @test count(ok) > count(inner) / 3
            @test all(abs.(r[ok] .- lateral[ok]) .<= 0.6)
        end

        # In the threshold network, a tributary with an upslope area of at least `threshold`
        # starts its own catchment, so the cells beside the ridge between the branches climb from
        # their own, low branch: not over the ridge from the steep branch.
        dem, stream = y_valley()
        method = Spread(threshold = 50)
        labels = Geomorphometry._spread_setup(method, dem, nothing, unit).labels
        @test allunique((labels[10, 21], labels[25, 11], labels[25, 31]))
        r = relative_elevation(dem; method, cellsize = unit)
        h = relative_elevation(
            dem;
            method = HAND(method = D8(), threshold = 50),
            cellsize = unit,
        )
        @test all(r[27:32, 22] .>= h[27:32, 22] .- 1)
        # The branches of the mask step diagonally, but they are connected: one link
        @test allequal(
            Geomorphometry._spread_setup(method, dem, stream, unit).labels[stream],
        )
        # Tributaries need the upslope area along the receivers, so the wider networks of
        # multiple flow directions do not split into many more links than D8.
        function links(flow)
            parts = Geomorphometry._spread_setup(
                Spread(; flow, threshold = 200),
                wavy,
                nothing,
                unit,
            )
            return length(unique(parts.labels[parts.stream]))
        end
        @test links(DInf()) <= 2 * links(D8())
        @test links(FD8()) <= 2 * links(D8())

        # Each cost is that of the cheapest path within the cell's own catchment: a spread from
        # the drainage of each catchment in turn, with the other catchments impassable.
        function incatchment(dem, drainage, method, cs)
            (; stream, labels, friction) =
                Geomorphometry._spread_setup(method, dem, drainage, cs)
            cost = fill(Inf, size(dem))
            for label in unique(labels[stream])
                inside = labels .== label
                c = spread(
                    stream .& inside,
                    0.0,
                    ifelse.(inside, friction, Inf);
                    cellsize = cs,
                )
                cost[inside] .= c[inside]
            end
            return cost
        end
        dem, streams, _ = two_valleys()
        cases = Any[(dem, streams, Spread())]
        for flow in (D8(), DInf(), FD8()), threshold in (50, 200)
            push!(cases, (wavy, nothing, Spread(; flow, threshold)))
        end
        for width in (1, 3, 5)
            mask = [abs(j - 21) <= width ÷ 2 for i in 1:61, j in 1:41]
            push!(cases, (floodplain(), mask, Spread()))
        end
        for (dem, drainage, method) in cases
            args = isnothing(drainage) ? (dem,) : (dem, drainage)
            r = relative_elevation(args...; method, cellsize = unit)
            cost = incatchment(dem, drainage, method, unit)
            @test isfinite.(r) == isfinite.(cost)
            ok = isfinite.(r)
            @test all(abs.(r[ok] .- cost[ok]) .<= 1.0e-9)
        end
        # FastSweeping solves the continuous problem, so it can be lower than these paths between
        # cell centres: by up to 8% (their detour), and half a cell of relief at the drainage.
        for (dem, drainage, method) in cases[1:3]
            args = isnothing(drainage) ? (dem,) : (dem, drainage)
            fast = Spread(;
                method = Geomorphometry.FastSweeping(),
                method.flow,
                method.threshold,
            )
            f = relative_elevation(args...; method = fast, cellsize = unit)
            cost = incatchment(dem, drainage, method, unit)
            ok = isfinite.(f)
            @test all(f[ok] .>= 0.9 .* cost[ok] .- 0.5)
        end
        # The relaxation stops when no cost gets lower, or warns after `limit` sweeps
        (; stream, labels, divide, friction) =
            Geomorphometry._spread_setup(Spread(threshold = 50), wavy, nothing, unit)
        cost = spread(stream, 0.0, ifelse.(divide, Inf, friction); cellsize = unit)
        sweeps = Geomorphometry._relax!(copy(cost), .!stream, labels, friction, wavy, unit)
        @test 2 < sweeps < 20
        @test_logs (:warn, r"did not converge") Geomorphometry._relax!(
            copy(cost),
            .!stream,
            labels,
            friction,
            wavy,
            unit;
            limit = sweeps - 2,
        )

        # Divides lie on the side of the lower label, so they are one cell wide, and next to
        # drainage of another link. Drainage is no divide.
        labels = [1 1 2 2; 1 1 2 2; 3 3 3 3]
        @test Geomorphometry._divides(labels, falses(3, 4), labels) ==
              Bool[0 1 0 0; 1 1 1 1; 0 0 0 0]
        drainage = Bool[1 0 0 0; 1 0 0 0; 0 0 0 0]
        @test Geomorphometry._divides(labels, drainage, labels) ==
              Bool[0 1 0 0; 0 1 1 1; 1 1 0 0]

        # Cells of different catchments are not neighbours unless one is a divide (or both are
        # drainage), and every divide cell gets the cost of its cheapest step from a neighbour
        # in the same catchment.
        cs = (2.0, 3.0)
        C = CartesianIndices(wavy)
        for flow in (D8(), DInf(), FD8())
            method = Spread(; flow, threshold = 600)  # 100 cells
            parts = Geomorphometry._spread_setup(method, wavy, nothing, cs)
            r = relative_elevation(wavy; method, cellsize = cs)
            passable = .!parts.stream .& .!parts.divide
            function separated(cell)
                passable[cell] || return true
                return all(Geomorphometry.neighbors(wavy, cell)) do n
                    parts.divide[n] || parts.labels[n] == parts.labels[cell]
                end
            end
            @test all(separated, C)
            function cheapest(cell)
                best = Inf
                for n in Geomorphometry.neighbors(wavy, cell)
                    parts.labels[n] == parts.labels[cell] && isfinite(r[n]) || continue
                    distance = Geomorphometry.celldistance(wavy, cell, n; cellsize = cs)
                    best = min(
                        best,
                        r[n] + distance * (parts.friction[cell] + parts.friction[n]) / 2,
                    )
                end
                return best
            end
            divides = filter(cell -> parts.divide[cell] && isfinite(r[cell]), C)
            @test length(divides) > 100
            @test all(cell -> r[cell] ≈ cheapest(cell), divides)
        end
    end

    @testset "GeoArray" begin
        # A GeoArray gives a GeoArray, with the cellsize of the GeoArray (2 by 2 m)
        dem, stream, _, _ = rimmed_valley()
        n, m = size(dem)
        ga = GeoArray(copy(dem))
        GeoArrays.bbox!(ga, (min_x = 0.0, min_y = 0.0, max_x = 2.0n, max_y = 2.0m))
        cs = (2.0, 2.0)
        @test Geomorphometry.cellsize(ga) == cs
        for method in (HAND(), Spread(), Nearest())
            r = relative_elevation(ga, stream; method)
            @test r isa GeoArray
            @test size(r) == size(ga)
            @test r.f == ga.f
            @test isequal(parent(r), relative_elevation(dem, stream; method, cellsize = cs))
        end
        # The threshold is an area: 20 cells of 2 by 2 m, but 80 cells of 1 by 1 m
        for method in (
            HAND(method = D8(), threshold = 80),
            Spread(threshold = 80),
            Nearest(threshold = 80),
        )
            r = relative_elevation(ga; method)
            @test r isa GeoArray
            @test size(r) == size(ga)
            @test isequal(parent(r), relative_elevation(dem; method, cellsize = cs))
            @test !isequal(parent(r), relative_elevation(dem; method, cellsize = unit))
        end
    end
end
