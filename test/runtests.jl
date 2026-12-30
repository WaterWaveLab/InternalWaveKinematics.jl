# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
import WaterWaveBase
using InternalWaveKinematics

const VALID_TEST_GROUPS = ("fast", "certified", "ecosystem", "qa", "docs", "all")

function selected_test_groups(args)
    isempty(args) && return Set(VALID_TEST_GROUPS)
    requested = Set(lowercase.(String.(args)))
    unknown = setdiff(requested, Set(VALID_TEST_GROUPS))
    if !isempty(unknown)
        throw(ArgumentError(
            "unknown test group(s): $(join(sort!(collect(unknown)), ", ")). " *
            "Valid groups are: $(join(VALID_TEST_GROUPS, ", "))"
        ))
    end
    "all" in requested ? Set(VALID_TEST_GROUPS) : requested
end

const RUN_GROUPS = selected_test_groups(ARGS)

@testset verbose = true "InternalWaveKinematics.jl" begin
    if "fast" in RUN_GROUPS
        include("fast_tests.jl")
    end

    if "certified" in RUN_GROUPS
        include("certified_tests.jl")
    end

    if "ecosystem" in RUN_GROUPS
        include("ecosystem.jl")
    end

    if "docs" in RUN_GROUPS
        @testset "Every exported name has a description" begin
            has_doc(n) = haskey(Base.Docs.meta(InternalWaveKinematics),
                                Base.Docs.Binding(InternalWaveKinematics, n)) ||
                         haskey(Base.Docs.meta(WaterWaveBase),
                                Base.Docs.Binding(WaterWaveBase, n))
            undocumented = [
                n for n in names(InternalWaveKinematics)
                if n !== :InternalWaveKinematics && !has_doc(n)
            ]
            @test isempty(undocumented)
        end
    end

    if "qa" in RUN_GROUPS
        include("qa.jl")
    end
end
