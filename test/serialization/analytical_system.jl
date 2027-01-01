using MagneticFieldSystems
using Test
using LinearAlgebra

# The files stay in the git-ignored folder `data`, so that they can be opened in the viewer.
const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

@testset "Analytical MagneticFieldSystem TOML Round-Trip" begin
    # Build a trivial system composed solely of analytical fields.
    homog = HomogenousField("homog", CoordinateSystem(), [0.0, 0.0, 1.0])
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    grad = GradientField("grad", c, diagm([0.1, 0.2, 0.3]))
    generators = ComposedField("FieldGenerators", [homog, grad])

    system = MagneticFieldSystem(generators)

    out = joinpath(DATA_DIR, "analytical_system.toml")
    save(out, system)
    @test isfile(out)

    systemFromFile = MagneticFieldSystem(out)
    @test system == systemFromFile

    # Verify the analytical children survived the round-trip with correct values.
    # Children are stored by name, so their order after loading is unspecified.
    fields2 = systemFromFile.generators.fields
    @test length(fields2) == 2
    homog2 = only(filter(f -> f.name == "homog", fields2))
    grad2 = only(filter(f -> f.name == "grad", fields2))
    @test homog2 isa HomogenousField
    @test grad2 isa GradientField
    @test homog2.A ≈ [0.0, 0.0, 1.0]
    @test grad2.G ≈ diagm([0.1, 0.2, 0.3])
end

@testset "Analytical Fields in ComposedField Dispatch" begin
    # Ensure AbstractField dispatch resolves HomogenousField/GradientField
    # when nested inside a ComposedField dict.
    homog = HomogenousField("inner_homog", CoordinateSystem(), [1.0, 0.0, 0.0])
    grad = GradientField("inner_grad", CoordinateSystem(), diagm([0.0, 0.0, 1.0]))
    composed = ComposedField("FieldGenerators", [homog, grad])

    d = toDict(composed)
    composed2 = ComposedField(d)
    @test composed == composed2
end
