@testset "transferFunction" begin

r = 0.05 # m
windings = 40
c1 = CircularCoil(CoordinateSystem([1,0,0],[0,1,0],[r,0,r]), 0, windings, r, 0.01, 0.01)
c2 = CircularCoil(CoordinateSystem([0,1,0],[1,0,0],[0,r,r]), 0, windings, r, 0.01, 0.01)
c3 = CircularCoil(CoordinateSystem([0,0,1],[1,0,0],[0,0,0]), 0, windings, r, 0.01, 0.01)
  generators = ComposedField("FieldGenerators",[c1,c2,c3])



  factorCurrentToVolt = [0.10, 0.12, 0.15]
  testFreq = 100.0 # Hz
  # create dict for transfer function parameters
  params = Dict{String,Any}("type" => "ConstantTransferFunction",
                            "factorCurrentToVolt" =>  factorCurrentToVolt,
                            "L" => zeros(length(generators)), # L in H
                            "R" => zeros(length(generators)), # R in Ohm
                            "amplifier" => 0.0,
                            "tfPath" => "data/tf_test.h5")


  ##### Test ConstantTransferFunction
  tf_constant = ConstantTransferFunction(params["factorCurrentToVolt"])
  source_constant = CurrentSource(generators; factors=Float64[1,1,1,1], currents=I*ones(length(generators)),
                         transferFunction=tf_constant)

  @test isa(source_constant.transferFunction, ConstantTransferFunction)
  @test phaseTF(testFreq, source_constant.transferFunction) == zeros(length(generators))
  @test ampTF(testFreq, source_constant.transferFunction) == factorCurrentToVolt
  @test source_constant.transferFunction == tf_constant
  @test toDict(source_constant.transferFunction) == Dict("tfType" => "ConstantTransferFunction",
                                                          "tfAmplitude" => factorCurrentToVolt,
                                                          "tfPhase" => zeros(length(generators)))
  @test toDict(source_constant)["transferFunction"] == Dict("tfType" => "ConstantTransferFunction",
                                                          "tfAmplitude" => factorCurrentToVolt,
                                                          "tfPhase" => zeros(length(generators)))

  @test driveResponse(source_constant, testFreq) == complex.(factorCurrentToVolt)
  @test driveResponse(CurrentSource(generators), testFreq) == ones(ComplexF64, 3)
  # a configuration without transfer function gives the drive calibration as factorCurrentToVolt
  cfg = Dict{String,Any}("connectedCoils" => [[c.name] for c in generators.fields], "factors" => [[1.0], [1.0], [1.0]],
                         "currents" => zeros(3), "factorCurrentToVolt" => factorCurrentToVolt)
  @test CurrentSource(cfg, generators).transferFunction == tf_constant
  @test !haskey(toDict(source_constant), "factorCurrentToVolt")

  ##### Test SimulatedTransferFunction
  params["type"] = "SimulatedTransferFunction"
  params["L"] = [0.001, 0.0015, 0.002]  # L in H
  params["amplifier"] = 20.0 # in dB
  params["R"] = [3.0, 4.0, 5.0]   # R in Ohm   

  tf_simulated = SimulatedTransferFunction(params["L"], params["R"], params["amplifier"])
  source_simulated = CurrentSource(generators; factors=Float64[1,1,1,1], currents=I*ones(length(generators)), 
                                    transferFunction=tf_simulated)
  @test isa(source_simulated.transferFunction, SimulatedTransferFunction)
  @test driveResponse(source_simulated, testFreq) ≈
        [(params["R"][i] + 2π * im * testFreq * params["L"][i]) / 10^(params["amplifier"] / 20) for i in 1:3]
  @test isapprox(
            phaseTF(testFreq, source_simulated.transferFunction), 
            [atan(2π*testFreq*params["L"][i]/params["R"][i]) for i in 1:length(generators)];
            rtol = 1e-5
  )
  @test isapprox(
            ampTF(testFreq, source_simulated.transferFunction), 
            [sqrt(params["R"][i]^2 + (params["L"][i]*2*π*testFreq)^2) * 1/10^(params["amplifier"]/20) for i in 1:length(generators)];
            rtol = 1e-5
  )
  
  @test source_simulated.transferFunction == tf_simulated
  @test toDict(source_simulated.transferFunction) == Dict("tfType" => "SimulatedTransferFunction",
                                                          "R" => params["R"],
                                                          "L" => params["L"],
                                                          "amplifier" => params["amplifier"])
  @test toDict(source_simulated)["transferFunction"] == Dict("tfType" => "SimulatedTransferFunction",
                                                          "R" => params["R"],
                                                          "L" => params["L"],
                                                          "amplifier" => params["amplifier"])

  ##### Test SampledTransferFunction
  params["type"] = "SampledTransferFunction"
  # a series resistance and inductance per channel, sampled and written as a file
  params["tfPath"] = joinpath(mktempdir(), "tf_test.h5")
  h5open(params["tfPath"], "w") do file
    f = collect(10.0:10.0:2000.0)
    Z = [params["R"][i] + 2π * im * params["L"][i] * ν for i in 1:3, ν in f] ./ 10
    file["/freq"] = reshape(f, :, 1); file["/amp"] = abs.(Z); file["/phase"] = angle.(Z)
  end
  freqs, amp, phase = h5open(params["tfPath"], "r") do file      # read groundTruth
   vec(read(file,"/freq")),read(file,"/amp"), read(file,"/phase")
  end
 

  tf_sampled = SampledTransferFunction(params["tfPath"])
  source_sampled = CurrentSource(generators; factors=Float64[1,1,1,1], currents=I*ones(length(generators)), 
                                  transferFunction=tf_sampled)
  @test isa(source_sampled.transferFunction, SampledTransferFunction)

  for i in 1:length(generators)
    @test maximum(sqrt.(2 .-2 .*cos.([phaseTF(freq, source_sampled.transferFunction)[i] for freq in freqs] .- phase[i,:]))) < 1e-5
    @test maximum([ampTF(freq, source_sampled.transferFunction)[i] for freq in freqs] - amp[i,:]) < 1e-5
  end

  @test source_sampled.transferFunction == tf_sampled
  @test toDict(source_sampled.transferFunction) == Dict("tfType" => "SampledTransferFunction", "tfPath" => params["tfPath"])
  @test toDict(source_sampled)["transferFunction"] == Dict("tfType" => "SampledTransferFunction", "tfPath" => params["tfPath"])
  # read from a configuration: the path is written back as given there, relative to its directory
  tf_read = MagneticFieldSystems._readTransferFunction(
    Dict{String,Any}("transferFunction" => Dict{String,Any}("tfType" => "SampledTransferFunction", "tfPath" => "tf_test.h5"));
    systemConfigDir = dirname(params["tfPath"]))
  @test tf_read.data == tf_sampled.data
  @test toDict(tf_read) == Dict("tfType" => "SampledTransferFunction", "tfPath" => "tf_test.h5")

  # Plot the transfer function for all three types
  fig = Figure()
  for ch in 1:length(generators)
 
    ax = Axis(fig[1,ch], xlabel="Frequency (Hz)", ylabel="Amplitude", title="Amplitude CH $(ch)")
    lines!(ax, freqs, [ampTF(freq, source_sampled.transferFunction)[ch] for freq in freqs], label="Sampled TF", color=:blue)
    lines!(ax, freqs, [ampTF(freq, source_simulated.transferFunction)[ch] for freq in freqs], label="Simulated TF", color=:red)
    lines!(ax, freqs, [ampTF(freq, source_constant.transferFunction)[ch] for freq in freqs], label="Constant TF", color=:green)
    ax2 = Axis(fig[2,ch], xlabel="Frequency (Hz)", ylabel="Phase (in deg)", title="Phase CH $(ch)")
    lines!(ax2, freqs, rad2deg.([phaseTF(freq, source_sampled.transferFunction)[ch] for freq in freqs]), label="Sampled TF", color=:blue)
    lines!(ax2, freqs, rad2deg.([phaseTF(freq, source_simulated.transferFunction)[ch] for freq in freqs]), label="Simulated TF", color=:red)
    lines!(ax2, freqs, rad2deg.([phaseTF(freq, source_constant.transferFunction)[ch] for freq in freqs]), label="Constant TF", color=:green)

    if ch == length(generators)
      Legend(fig[1,ch+1],ax)
      save(joinpath(mktempdir(), "transferFunction.png"), fig)
    end
  end


  end