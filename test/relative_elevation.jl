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
        for flow in (D8(), DInf(), FD8())
            acc, flowdirs = flowaccumulation(wavy; method = flow, cellsize = unit)
            R = Geomorphometry.eachcell(wavy)
            L = Geomorphometry._linearindices(wavy)
            order = Geomorphometry._receiver_order(wavy, flowdirs, R, L, unit)
            dominant = Geomorphometry._dominant_receivers(flowdirs, acc, R, L, unit)
            @test length(order) == length(wavy)
            position = zeros(Int, length(wavy))
            position[order] .= eachindex(order)
            receivers = Vector{eltype(R)}(undef, 8)
            # Every cell comes after its receivers, and the dominant receiver is the
            # receiver with the largest accumulation.
            @test all(eachindex(wavy)) do i
                k = Geomorphometry._receivers!(receivers, flowdirs[i], R[i], unit)
                k == 0 && return dominant[i] == 0
                indices = [L[receivers[q]] for q in 1:k]
                all(j -> position[j] < position[i], indices) &&
                    dominant[i] in indices && acc[dominant[i]] == maximum(acc[indices])
            end
        end
    end
end
