export InductiveReceiver

"""
    InductiveReceiver(connectedCoils; factors, signalLostThreshold, transferFunction = nothing)

RX channels, each a weighted sum of coils. `transferFunction` (one gain per channel) maps the
voltage induced in a channel's coils to the voltage at the DAQ input; `nothing` means unity.
"""
mutable struct InductiveReceiver
  connectedCoils::Vector{Vector{AbstractCoil}}
  factors::Vector{Vector{Float64}}
  signalLostThreshold::Float64
  transferFunction::Union{AbstractTransferFunction,Nothing}
end

InductiveReceiver(connectedCoils::Vector{Vector{AbstractCoil}}, factors::Vector{Vector{Float64}}, signalLostThreshold::Real) =
  InductiveReceiver(connectedCoils, factors, Float64(signalLostThreshold), nothing)

function Base.:(==)(a::T, b::T) where {T<:InductiveReceiver}
  return a.connectedCoils == b.connectedCoils && a.factors == b.factors && a.signalLostThreshold == b.signalLostThreshold &&
         a.transferFunction == b.transferFunction
end

Base.length(c::InductiveReceiver) = length(c.connectedCoils)

function InductiveReceiver(connectedCoils::Vector{<:Vector}; 
                       factors = nothing, signalLostThreshold = nothing, transferFunction = nothing)
  if factors == nothing
    factors = [ones(length(connectedCoils[i])) for i=1:length(connectedCoils)]
  end

  if signalLostThreshold == nothing
    signalLostThreshold = 0.0
  end

  connectedCoils_ = [AbstractCoil[connectedCoils[i]...] for i=1:length(connectedCoils)]

  return InductiveReceiver(connectedCoils_, [Float64.(f) for f in factors], Float64(signalLostThreshold), transferFunction)
end

function InductiveReceiver(connectedCoils::Vector{<:AbstractField}; factors = nothing, signalLostThreshold = nothing,
                           transferFunction = nothing)
  connectedCoils_ = [AbstractCoil[connectedCoils[i]] for i=1:length(connectedCoils)]
  if factors == nothing
    factors_ = [ones(length(connectedCoils_[i])) for i=1:length(connectedCoils)]
  else
    factors_ = [[factors[i]] for i=1:length(connectedCoils)]
  end

  if signalLostThreshold == nothing
    signalLostThreshold = 0.0
  end
  return InductiveReceiver(connectedCoils_; factors=factors_, signalLostThreshold=signalLostThreshold, transferFunction)
end

function InductiveReceiver(cc::ComposedField; kargs...)
  return InductiveReceiver(cc.fields; kargs...)
end

function InductiveReceiver(params::Dict, generators::ComposedField; systemConfigDir = "")
  connectedCoilsStr = params["connectedCoils"]
  connectedCoils = [[generators.fields[findfirst(g->g.name == name, generators.fields)] for name in connectedCoilsStr[i]] for i=1:length(connectedCoilsStr)]

  factors = params["factors"]

  if haskey(params, "signalLostThreshold")
    signalLostThreshold = params["signalLostThreshold"]
  else
    signalLostThreshold = 0.0
  end
  return InductiveReceiver(connectedCoils; factors, signalLostThreshold,
                           transferFunction = _readTransferFunction(params; systemConfigDir))
end

function toDict(c::InductiveReceiver)
  params = Dict{String,Any}()
  connectedCoilsStr = [[c.connectedCoils[i][l].name for l=1:length(c.connectedCoils[i])] for i=1:length(c.connectedCoils)]
  params["connectedCoils"] = connectedCoilsStr
  params["factors"] = c.factors
  params["signalLostThreshold"] = c.signalLostThreshold
  isnothing(c.transferFunction) || (params["transferFunction"] = toDict(c.transferFunction))
  return params
end

function sensitivities(c::InductiveReceiver, pos::AbstractVector)
  T = float(eltype(pos))
  nCh = length(c)
  sens = zeros(T, 3, nCh)
  for i = 1:nCh
    coils = c.connectedCoils[i]
    factors = c.factors[i]
    for l = 1:length(coils)
      coil = coils[l]
      s = sensitivity(coil, pos) * factors[l]
      @inbounds sens[1, i] += s[1]
      @inbounds sens[2, i] += s[2]
      @inbounds sens[3, i] += s[3]
    end
  end
  return sens
end
