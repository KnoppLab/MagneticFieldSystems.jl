using MagneticFieldSystems
using Test
using LinearAlgebra
using StaticArrays

const _FT_DIR = joinpath(@__DIR__, "data")
mkpath(_FT_DIR)

# coils in planes z = const with their axis along world z (coil axis is local x)
zCoil(name, x, z, side, turns) =
  RectangularCoil(name, CoordinateSystem([0, 0, 1.0], [0, 1.0, 0], [x, 0.0, z]), 0.0, turns, side, side, 0.0, 0.0, 0.0)

function ftSystem(; feedthrough = nothing)
  tx = [zCoil("tx1", -0.02, 0.0, 0.05, 5), zCoil("tx2", 0.02, 0.0, 0.05, 5)]
  rx = [zCoil("rx1", 0.0, 0.01, 0.03, 20), zCoil("rx2", 0.0, 0.03, 0.03, 20)]
  gens = ComposedField("FieldGenerators", vcat(tx, rx))
  MagneticFieldSystem(gens, CurrentSource([[tx[1]], [tx[2]]]),
                      InductiveReceiver([[rx[1]], [rx[1], rx[2]]]; factors = [[1.0], [1.0, -1.0]],
                                        transferFunction = ConstantTransferFunction([2.0, 3.0]));
                      feedthrough), (tx, rx)
end

@testset "Transfer function response" begin
  tf = ConstantTransferFunction([2.0, 3.0])
  @test response(tf, 100.0) == ComplexF64[2, 3]
  sim = SimulatedTransferFunction([1e-3], [2.0], 0.0)
  ω = 2π * 500
  @test response(sim, 500.0)[1] ≈ abs(2.0 + im * ω * 1e-3) * cis(angle(2.0 + im * ω * 1e-3))
end

@testset "Feedthrough models" begin
  fs, (tx, rx) = ftSystem()
  @test feedthroughResponse(fs, 1e3) == zeros(ComplexF64, 2, 2)
  M = mutualInductances(fs.receiver, fs.source)
  @test size(M) == (2, 2)
  Mc = evaluateInductanceMatrix(AbstractCoil[tx..., rx...])   # coupling between coils
  @test M[1, 1] ≈ Mc[3, 1]
  @test M[2, 2] ≈ Mc[3, 2] - Mc[4, 2]
  ft = MutualInductanceFeedthrough(M)
  @test response(ft, 1e3) ≈ -2π * im * 1e3 * M
  H = cat(ones(ComplexF64, 2, 2), 3im * ones(ComplexF64, 2, 2); dims = 3)
  sf = SampledFeedthrough([100.0, 300.0], H)
  @test response(sf, 200.0) ≈ (0.5 + 1.5im) * ones(2, 2)
  @test response(sf, 50.0) == H[:, :, 1] && response(sf, 1e4) == H[:, :, 2]
end

@testset "Round trip with feedthrough and RX transfer function" begin
  fs0, _ = ftSystem()
  for ft in (MutualInductanceFeedthrough([1e-6 2e-6; 3e-6 4e-6]),
             SampledFeedthrough([100.0, 300.0], cat(ones(ComplexF64, 2, 2), 3im * ones(ComplexF64, 2, 2); dims = 3)))
    fs, _ = ftSystem(; feedthrough = ft)
    out = joinpath(_FT_DIR, "ft_system.toml")
    save(out, fs)
    fs2 = MagneticFieldSystem(out)
    @test fs2 == fs
    @test fs2.receiver.transferFunction == ConstantTransferFunction([2.0, 3.0])
  end
end
