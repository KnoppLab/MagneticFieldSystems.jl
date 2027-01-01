using MagneticFieldSystems, Test, LinearAlgebra

@testset "Soft iron" begin
  c = CoordinateSystem([0, 0, 1.0], [0, 1.0, 0], [0, 0, 0])
  # Magnet above an iron plate. Reference: 205 mT with the plate and 160 mT without it (example in the README of
  # magpylib-material-response).
  magnet = PermanentMagnetCuboid(CoordinateSystem([0, 0, 1.0], [0, 1.0, 0], [0, 0, 0.0055]), 1.2, 0.005, 0.01, 0.01)
  plate = SoftIronCuboid(c, 1001, 0.006, 0.04, 0.04; cells = (3, 12, 12))
  p = [0.0, 0.0, 0.012]
  @test magnet[p][3] ≈ 0.160 atol = 0.0006
  @test (magnet + magnetize(plate, magnet))[p][3] ≈ 0.205 rtol = 0.02
  # weakly magnetic: J = χB
  weak = SoftIronCuboid(c, 1.001, 0.01, 0.01, 0.01; cells = (2, 2, 2))
  @test magneticMoment(magnetize(weak, HomogenousField([0.1, 0, 0]))) ≈ [0.1e-3 * 1e-6 / μ₀, 0, 0] rtol = 1e-3
  # Strongly magnetic cube in a uniform field: polarizability α/V = 3.64 of a cube with μr → ∞
  # (M. L. Mansfield et al., Phys. Rev. E 64, 061401, 2001).
  cube = SoftIronCuboid(c, 1e6, 0.01, 0.01, 0.01; cells = (10, 10, 10))
  @test magneticMoment(magnetize(cube, HomogenousField([0.0, 0, 0.1])))[3] ≈ 3.64 * 0.1 * 1e-6 / μ₀ rtol = 0.03
  # Field in the iron: the magnetization varies smoothly from layer to layer even in flat cells, and B is the same
  # on a face between cells as right beside it.
  thin = SoftIronCuboid(c, 1000, 0.006, 0.04, 0.04; cells = (5, 10, 10))
  response = magnetize(thin, magnet)
  layers = [response.J[1][i, 8, 5][3] for i in 1:5]
  @test maximum(abs, layers) < 2 * minimum(abs, layers) && allequal(sign.(layers))
  total = magnet + response
  @test total[[0.01, 0.0, 0.0]] ≈ total[[0.01 + 1e-7, 1e-7, 1e-7]] rtol = 1e-3
  @test norm(total[[0.01, 0.0, 0.0]]) > 0.05
  # the orientation of the pieces does not matter, and splitting a body into two pieces gives the same answer
  tilted = CoordinateSystem([1.0, 0, 0], [0, 0, 1.0], [0, 0, 0])
  whole = magnetize(SoftIronCuboid(c, 100, 0.01, 0.02, 0.02; cells = (2, 4, 4)), magnet)
  parts = magnetize([SoftIronCuboid(CoordinateSystem([1.0, 0, 0], [0, 0, 1.0], [x, 0, 0]), 100, 0.01, 0.01, 0.02; cells = (2, 2, 4)) for x in (-0.005, 0.005)], magnet)
  @test whole[[0.02, 0.01, 0.01]] ≈ parts[[0.02, 0.01, 0.01]] rtol = 1e-10
  @test AbstractField(toDict(plate)) == plate
  @test_throws ArgumentError SoftIronCuboid(c, 0.5, 0.01, 0.01, 0.01)
end
