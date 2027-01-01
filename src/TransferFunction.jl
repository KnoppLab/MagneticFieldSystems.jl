export AbstractTransferFunction, SimulatedTransferFunction, ConstantTransferFunction,
       SampledTransferFunction, phaseTF, ampTF, response


abstract type AbstractTransferFunction end

mutable struct SimulatedTransferFunction <: AbstractTransferFunction
  tfPhase::Vector{Function}
  tfAmplitude::Vector{Function}
  R::Vector{Float64}  # Resistance in Ohm
  L::Vector{Float64}  # Inductance in H
  amplifier::Float64 # Amplifier gain in dB
end
mutable struct ConstantTransferFunction <: AbstractTransferFunction
  tfPhase::Vector{Float64}
  tfAmplitude::Vector{Float64}
end
mutable struct SampledTransferFunction{T} <: AbstractTransferFunction where {T<:AbstractInterpolation}
  freq::Vector{Float64}
  data::Matrix{ComplexF64}
  interpolator::Vector{T}
  path::String            # file as named in the configuration (relative to it); "" if not from a file
end
SampledTransferFunction(freq::Vector{Float64}, data::Matrix{ComplexF64}, interpolator::Vector) =
  SampledTransferFunction(freq, data, interpolator, "")

shortName(alg::Type{SampledTransferFunction}) = "SampledTransferFunction"
shortName(alg::Type{SimulatedTransferFunction}) = "SimulatedTransferFunction"
shortName(alg::Type{ConstantTransferFunction}) = "ConstantTransferFunction"

function Base.:(==)(a::T, b::T) where {T<:SimulatedTransferFunction}    # Compare two simulated transfer functions (needed for testing)
  return a.tfPhase == b.tfPhase && a.tfAmplitude == b.tfAmplitude &&
         a.R == b.R && a.L == b.L && a.amplifier == b.amplifier
end

function Base.:(==)(a::T, b::T) where {T<:ConstantTransferFunction}     # Compare two constant transfer functions (needed for testing)
  return a.tfPhase == b.tfPhase && a.tfAmplitude == b.tfAmplitude
end

function Base.:(==)(a::T, b::T) where {T<:SampledTransferFunction}      # Compare two sampled transfer functions (needed for testing)
  return a.freq == b.freq && a.data == b.data && a.interpolator == b.interpolator
end

function TransferFunction(params_::Dict)
  params = deepcopy(params_)
  type_ = params["tfType"]
  delete!(params, "tfType")

  if type_ == "SampledTransferFunction"
    return SampledTransferFunction(params)
  elseif type_ == "SimulatedTransferFunction"
    return SimulatedTransferFunction(params)
  elseif type_ == "ConstantTransferFunction"
    return ConstantTransferFunction(params)
  else
    error("Unknown oscillation parameter estimation algorithm")
  end
end

SimulatedTransferFunction(params::Dict) = SimulatedTransferFunction(params["L"],params["R"], params["amplifier"])
SampledTransferFunction(params::Dict) =
  SampledTransferFunction(params["tfPath"]; path = get(params, "tfPathAsGiven", params["tfPath"]))
# Hand-written configurations give "factorCurrentToVolt"; toDict writes amplitude and phase.
ConstantTransferFunction(params::Dict) = haskey(params, "tfAmplitude") ?
  ConstantTransferFunction(Float64.(params["tfPhase"]), Float64.(params["tfAmplitude"])) :
  ConstantTransferFunction(Float64.(params["factorCurrentToVolt"]))

"""
    SampledTransferFunction(filename; path = filename)

Sampled transfer function read from an h5 file (`/freq`, `/amp`, `/phase`). `path` is how the
configuration names the file; `toDict` writes it back as `tfPath`.
"""
function SampledTransferFunction(filename::String; path::String = filename)          
freq = nothing
amp = []
phase = []
  freq, amp, phase = h5open(filename    , "r") do file
   vec(read(file,"/freq")),read(file,"/amp"), read(file,"/phase")
  end
  tf = SampledTransferFunction(freq, amp, phase)
  tf.path = path
  return tf
end
#################### sampled transfer function ####################
"""for loading sampled TF data from HDF file and interpolate it"""
function SampledTransferFunction(freq::Vector{Float64}, ampdata::Matrix{Float64}, phasedata::Matrix{Float64})
  datain = ampdata.*exp.(im.*phasedata)
  interpolatoAbstract = Vector{AbstractInterpolation}(undef, size(ampdata, 1))
  for idx in 1:size(ampdata,1) 
     interpolatoAbstract[idx] = extrapolate(interpolate((freq,), datain[idx,:], Gridded(Linear())), Interpolations.Flat()) 
  end
  interpolator = identity.(interpolatoAbstract) # narrows the element type

  return SampledTransferFunction(freq,datain,interpolator)
end

function phaseTF(currFreq::Float64, tf::SampledTransferFunction)
  val = [tf.interpolator[i](currFreq) for i in 1:size(tf.interpolator,1)]
  return [angle(v) for v in val]
end

function ampTF(currFreq::Float64, tf::SampledTransferFunction)
  val = [tf.interpolator[i](currFreq) for i in 1:size(tf.interpolator,1)]
  return [abs(v) for v in val]
end

function toDict(tf::SampledTransferFunction)
  params = Dict{String,Any}()
  params["tfType"] = "SampledTransferFunction"
  isempty(tf.path) || (params["tfPath"] = tf.path)
  return params
end


#################### simulated transfer function ####################
""" for loading L, R and amplifier (in dB) from toml and simulate a frequency dependent TF"""
function SimulatedTransferFunction(L::Vector{Float64}, R::Vector{Float64},amplifier::Float64=0.0)
  simAmplitude = Vector{Function}(undef, length(L)) 
  simPhase = Vector{Function}(undef, length(L))
  for idx in 1:length(L) 
    simAmplitude[idx] = ω -> sqrt(R[idx]^2 + (L[idx]*2*π *ω)^2) *  1/ 10^(amplifier/20)  # amplitude = sqrt(R^2 + (L*ω)^2) * 1/10^(amplifier/20)
    simPhase[idx] = ω -> atan(L[idx] *2*π* ω / R[idx])       # phase = atan(L*ω/R)       
  end          
  return SimulatedTransferFunction(simPhase, simAmplitude, R, L,amplifier)
end

""" get phase for a given frequency"""
function phaseTF(currFreq::Float64, tf::SimulatedTransferFunction)
  return [tf.tfPhase[i](currFreq) for i in 1:length(tf.tfPhase)]
end

""" get amplitude for a given frequency"""
function ampTF(currFreq::Float64, tf::SimulatedTransferFunction)
  return [tf.tfAmplitude[i](currFreq) for i in 1:length(tf.tfAmplitude)]
end

function toDict(tf::SimulatedTransferFunction)
  params = Dict{String,Any}()
  params["tfType"] = "SimulatedTransferFunction"
  params["R"] = tf.R
  params["L"] = tf.L
  params["amplifier"] = tf.amplifier # in dB
  return params
end
#################### constant transfer function ####################
""" constant transfer function with phase 0: one gain per channel"""
ConstantTransferFunction(gain::Vector{Float64}) = ConstantTransferFunction(zeros(size(gain)), gain)

""" get phase for a given frequency"""
function phaseTF(currFreq::Float64, tf::ConstantTransferFunction)
  return tf.tfPhase
end
""" get amplitude for a given frequency"""
function ampTF(currFreq::Float64, tf::ConstantTransferFunction)
  return tf.tfAmplitude
end

function toDict(tf::ConstantTransferFunction)
  params = Dict{String,Any}()
  params["tfType"] = "ConstantTransferFunction"
  params["tfAmplitude"] = tf.tfAmplitude
  params["tfPhase"] = tf.tfPhase
  return params
end

"""
    response(tf::AbstractTransferFunction, f) -> Vector{ComplexF64}

Complex gain `ampTF · exp(i · phaseTF)` of every channel at frequency `f` [Hz].
"""
response(tf::AbstractTransferFunction, f::Real) = ampTF(Float64(f), tf) .* cis.(phaseTF(Float64(f), tf))
