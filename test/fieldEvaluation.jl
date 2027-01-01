@testset "FieldEvaluation Multi-threaded" begin
  c = CoordinateSystem()
  coil = CircularCoil(c, 1.0, 10, 0.05, 0.01, 0.005)

  x = range(-0.02, 0.02, length=5)
  y = range(-0.02, 0.02, length=5)
  z = range(-0.02, 0.02, length=5)

  # 1. evaluateField for AbstractField
  B = evaluateField(coil, x, y, z)
  @test size(B) == (3, 5, 5, 5)

  # Check correctness against point-by-point getindex
  for (iz, zv) in enumerate(z), (iy, yv) in enumerate(y), (ix, xv) in enumerate(x)
    @test B[:, ix, iy, iz] ≈ coil[SVector{3, Float64}(xv, yv, zv)]
  end

  # 2. MagneticFieldSystem & evaluateSensitivities
  source = CurrentSource([[coil]], factors=[[2.5]], currents=[3.0])
  sys = MagneticFieldSystem(ComposedField([coil]), source)

  S = evaluateSensitivities(sys.source, x, y, z)
  @test size(S) == (3, 1, 5, 5, 5)

  # S should be sensitivity of coil * factor (2.5)
  for (iz, zv) in enumerate(z), (iy, yv) in enumerate(y), (ix, xv) in enumerate(x)
    expected_s = sensitivity(coil, SVector{3, Float64}(xv, yv, zv)) * 2.5
    @test S[:, 1, ix, iy, iz] ≈ expected_s
  end

  # 3. evaluateFieldFromSensitivities! vs evaluateField(sys, ...)
  B_sys = evaluateField(sys, x, y, z; currents=[3.0])
  @test size(B_sys) == (3, 5, 5, 5)

  B_fast = Array{Float64, 4}(undef, 3, 5, 5, 5)
  evaluateFieldFromSensitivities!(B_fast, S, [3.0])
  @test B_fast ≈ B_sys

  # Changing currents dynamically with precalculated S
  evaluateFieldFromSensitivities!(B_fast, S, [6.0])
  @test B_fast ≈ 2.0 .* B_sys
end
