# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module QualityTests

using Test, Aqua, Documenter, ExplicitImports
using WaterWaveBase, HighOrderSpectral, WaterWaveTestSuite, InternalWaveKinematics

const K = InternalWaveKinematics
const S = WaterWaveTestSuite
const Ext = Base.get_extension(K, :InternalWaveKinematicsHOSExt)

@testset "Package quality" begin
    Aqua.test_all(K)
    @test !isnothing(Ext)

    packages = (K, WaterWaveBase, HighOrderSpectral, S)
    for (i, m) in enumerate(packages), n in packages[i+1:end]
        for name in intersect(names(m), names(n))
            @test getfield(m, name) === getfield(n, name)
        end
    end
    @test isempty(Test.detect_ambiguities(packages..., Ext))

    for m in (K, Ext)
        @testset "Explicit imports in $m" begin
            @test isnothing(check_no_implicit_imports(m))
            @test isnothing(check_no_stale_explicit_imports(m))
            @test isnothing(check_all_explicit_imports_via_owners(m))
            @test isnothing(check_all_explicit_imports_are_public(m))
            @test isnothing(check_all_qualified_accesses_via_owners(m))
            # Arblib 1.8.1 does not mark dft! and dft_prod! as public.
            ignore = m === K ? (:dft!, :dft_prod!) : ()
            @test isnothing(check_all_qualified_accesses_are_public(m; ignore))
            @test isnothing(check_no_self_qualified_accesses(m))
        end
    end

    @testset "Executable help" begin
        function doctests(m)
            mktempdir() do root
                mkdir(joinpath(root, "src"))
                format = Documenter.HTML(edit_link = nothing, disable_git = true)
                Documenter.makedocs(; root, format, remotes = nothing,
                                    sitename = string(m), doctest = :only, modules = [m])
                true
            end
        end
        result = S.check_help(K; run = doctests)
        @test S.passed(result)
    end
end

end
