using MagneticFieldSystems, Test, LinearAlgebra

@testset "Magnetometers" begin
  axisX(r) = CoordinateSystem([1.0, 0, 0], [0, 1.0, 0], r)
  tx = CircularCoil("tx", axisX([0.0, 0, 0]), 1.0, 10, 0.05, 0.0, 0.0)
  rx = CircularCoil("rx", axisX([0.02, 0, 0]), 1.0, 20, 0.01, 0.0, 0.0)
  near, far = Magnetometer("near", axisX([0.03, 0.01, 0])), Magnetometer("far", axisX([0.08, 0.01, 0]))
  source = CurrentSource([[tx]]; currents = [2.0])
  receiver = Receiver([[near], [near, far], [rx]]; factors = [[1.0], [1.0, -1.0], [1.0]])
  @test measuresFluxChange(receiver) == [false, false, true]

  # reciprocity: p ⋅ m is the reading in the field of a small magnet
  r = [0.01, -0.02, 0.03]
  magnet = PermanentMagnetSphere(CoordinateSystem(normalize([1.0, 2, 0]), normalize([-2.0, 1, 0]), r), 1.0, 0.001)
  system = MagneticFieldSystem(ComposedField("parts", [tx, rx, near, far]), source, receiver;
                               feedthrough = MutualInductanceFeedthrough(receiver, source))
  P = rxSensitivities(system, r)
  @test dot(P[:, 1], magneticMoment(magnet)) ≈ measure(near, magnet)
  @test dot(P[:, 2], magneticMoment(magnet)) ≈ measure(near, magnet) - measure(far, magnet)

  # direct feedthrough: field per ampere at any frequency for magnetometers, −2πi f M for coils
  H0, H1 = feedthroughResponse(system, 0.0), feedthroughResponse(system, 1e3)
  @test H0[1] ≈ tx[near.c.t][1] / tx.I && H1[1] ≈ H0[1]
  @test H0[3] == 0 && H1[3] ≈ -2π * im * 1e3 * mutualInductance(rx, tx)

  file = joinpath(mktempdir(), "system.toml")
  save(file, system)
  loaded = MagneticFieldSystem(file)
  @test toDict(loaded.receiver) == toDict(receiver)
  @test loaded.feedthrough == system.feedthrough
  @test rxSensitivities(loaded, r) ≈ P
  # section and key names of MagneticFieldConfigurator, and factors without a channel, are accepted in files
  params = toDict(system)
  section = pop!(params, "Receiver")
  section["connectedCoils"] = pop!(section, "sensors")
  section["factors"] = [receiver.factors; [[1.0, -1.0]]]
  params["InductiveReceiver"] = section
  @test toDict(MagneticFieldSystem(params).receiver) == toDict(receiver)
  @test_throws ArgumentError Receiver([[near, rx]])
  @test_throws ArgumentError Receiver([[near]]; factors = [[1.0, 2.0]])
end

@testset "Static parts of a system with channels" begin
  c = CoordinateSystem([1.0, 0, 0], [0, 1.0, 0], [0.0, 0, 0])
  coil = CircularCoil(c, 1.0, 10, 0.05, 0.0, 0.0)
  magnet = PermanentMagnetSphere(c, 1.0, 0.005)
  system = MagneticFieldSystem(ComposedField([coil, magnet]), CurrentSource([[coil]]; currents = [1.0]))
  @test staticField(system).fields == [magnet]
  @test evaluateField(system, [0.02], [0.01], [0.0])[:] ≈ coil[0.02, 0.01, 0.0] + magnet[0.02, 0.01, 0.0]
end
