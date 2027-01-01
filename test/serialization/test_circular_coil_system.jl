using MagneticFieldSystems
using Test

const _DATA_DIR = joinpath(@__DIR__, "data")
mkpath(_DATA_DIR)

@testset "CircularCoil TOML Round-Trip" begin
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    coil = CircularCoil("circular", c, 1.0, 100, 0.05, 0.01, 0.002)
    generators = ComposedField("FieldGenerators", [coil])
    system = MagneticFieldSystem(generators)

    out = joinpath(_DATA_DIR, "circular_coil_system.toml")
    save(out, system)
    @test isfile(out)

    system2 = MagneticFieldSystem(out)
    @test system == system2

    coil2 = system2.generators.fields[1]
    @test coil2 isa CircularCoil
    @test coil2.radius ≈ 0.05
    @test coil2.I ≈ 1.0
    @test coil2.windings == 100
end
