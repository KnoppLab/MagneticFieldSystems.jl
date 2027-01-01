using MagneticFieldSystems
using Test

const _DATA_DIR = joinpath(@__DIR__, "data")
mkpath(_DATA_DIR)

@testset "RectangularCoil TOML Round-Trip" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    coil = RectangularCoil("rect", c, 1.0, 50, 0.04, 0.03, 0.002, 0.01, 0.002)
    generators = ComposedField("FieldGenerators", [coil])
    system = MagneticFieldSystem(generators)

    out = joinpath(_DATA_DIR, "rectangular_coil_system.toml")
    save(out, system)
    @test isfile(out)

    system2 = MagneticFieldSystem(out)
    @test system == system2

    coil2 = system2.generators.fields[1]
    @test coil2 isa RectangularCoil
    @test coil2.sideA ≈ 0.04
    @test coil2.sideB ≈ 0.03
    @test coil2.I ≈ 1.0
    @test coil2.windings == 50
end
