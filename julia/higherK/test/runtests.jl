using Test

include(joinpath(@__DIR__, "..", "analysis.jl"))

@testset "analysis" begin
    @testset "local_maxima" begin
        @test local_maxima([0, 1, 0, 2, 0, 3, 0]) == [2, 4, 6]
        @test local_maxima([0, 1, NaN, 0, 2, 0]) == [2, 5]
    end

    @testset "prominence" begin
        y = [0, 1, 0, 2, 0, 3, 0]
        @test [prominence(y, i) for i in local_maxima(y)] ≈ [1.0, 2.0, 3.0]
    end

    @testset "synthetic curve" begin
        x = collect(1.0:200.0)
        y = 0.8 .- 0.001 .* x .+ 0.05 .* exp.(-((x .- 120) ./ 6).^2) .+
            0.02 .* exp.(-((x .- 60) ./ 4).^2)
        lam = x ./ 120
        peaks = peak_table(x, y, lam, y)
        @test length(peaks) == 2
        @test [p.x for p in peaks] == [60.0, 120.0]
        @test all(p -> p.robust, peaks)
        ref = reference_peak(peaks)
        @test ref !== nothing
        @test ref.x == 120.0

        ycheck2 = vcat(y[3:end], [NaN, NaN])
        peaks2 = peak_table(x, y, lam, ycheck2)
        @test length(peaks2) == 2
        @test all(p -> !p.robust, peaks2)

        ycheck1 = vcat(y[2:end], [NaN])
        peaks1 = peak_table(x, y, lam, ycheck1)
        @test length(peaks1) == 2
        @test all(p -> p.robust, peaks1)
    end

    @testset "reference_peak" begin
        peaks = [(index=1, x=1.0, e=0.9, prominence=0.1, lambda=0.5, robust=true, de=0.0),
                 (index=2, x=2.0, e=0.8, prominence=0.1, lambda=0.83, robust=true, de=0.0),
                 (index=3, x=3.0, e=0.85, prominence=0.1, lambda=1.0, robust=true, de=0.0)]
        ref = reference_peak(peaks)
        @test ref !== nothing
        @test ref.e == 0.85
        @test ref.lambda == 1.0
    end

    @testset "harmonic_label" begin
        @test harmonic_label(0.5) == 2
        @test harmonic_label(0.34) == 3
        @test harmonic_label(0.75) == 0
    end

    @testset "spacing_stats" begin
        m, s, n = spacing_stats([4.5, 2.4, 3.4])
        @test m ≈ 1.05
        @test round(s; digits=4) == 0.0707
        @test n == 2
        m0, s0, n0 = spacing_stats([2.0])
        @test n0 == 0
        @test isnan(m0)
        @test isnan(s0)
    end

    @testset "read_table" begin
        path = tempname()
        open(path, "w") do io
            write(io, "a,b,c\n")
            write(io, "1.5,NaN,Inf\n")
            write(io, "2.0,3.0,-0.5\n")
        end
        try
            data, col = read_table(path)
            @test size(data) == (2, 3)
            @test col == Dict("a" => 1, "b" => 2, "c" => 3)
            @test data[1, 1] == 1.5
            @test isnan(data[1, 2])
            @test isinf(data[1, 3])
            @test data[2, 3] == -0.5
        finally
            rm(path; force=true)
        end
    end
end

include(joinpath(@__DIR__, "test_figure_common.jl"))
