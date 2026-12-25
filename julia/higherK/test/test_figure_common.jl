# Tests of the shared figure helpers.

isdefined(@__MODULE__, :FIGURE_COMMON) || include(joinpath(@__DIR__, "..", "figure_common.jl"))

@testset "figure helpers" begin
    @testset "running_median" begin
        @test running_median([1.0, 5.0, 2.0, 8.0, 3.0]; half=1) == [3.0, 2.0, 5.0, 3.0, 5.5]
        @test running_median([1.0, NaN, 3.0]; half=1) == [1.0, 2.0, 3.0]
        @test all(isnan, running_median([NaN, NaN]; half=0))
    end

    @testset "contact_openings" begin
        @test contact_openings([0.0, 1.0, 2.0, 3.0, 4.0], [-0.1, -0.05, 0.02, -0.01, 0.0]) == [2.0, 4.0]
        @test isempty(contact_openings([0.0, 1.0], [-0.2, -0.1]))
    end

    @testset "light_variant" begin
        @test light_variant(String[]) == false
        @test light_variant(["light"]) == true
        @test_throws ErrorException light_variant(["lite"])
    end

    @testset "compact_number" begin
        @test compact_number(1.0) == "1"
        @test compact_number(0.0025) == "0.0025"
    end

    @testset "fix_pdf_date!" begin
        path = tempname() * ".pdf"
        try
            write(path, "%PDF-1.4\n<< /CreationDate (D:20261224082225-05'00) >>\n%%EOF\n")
            before = filesize(path)
            fix_pdf_date!(path)
            @test read(path, String) == "%PDF-1.4\n<< /CreationDate (D:20000101000000+00'00) >>\n%%EOF\n"
            @test filesize(path) == before
        finally
            rm(path; force=true)
        end
    end
end
