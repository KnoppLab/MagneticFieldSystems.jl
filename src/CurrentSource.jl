export CurrentSource, driveResponse, current, current!, absFieldAtUnitCurrentAndReferencePositions, 
       resistances, sensitivities, optimizeCurrents, electricalPower

"""
    CurrentSource(connectedCoils; factors, currents, maxCurrents, transferFunction = nothing, referencePositions)

Transmit channels, each driving a weighted sum of coils. `transferFunction` is the drive calibration:
DAQ output voltage per ampere of channel current over frequency (constant, sampled or simulated);
`nothing` stands for 1 V/A. See [`driveResponse`](@ref).
"""
mutable struct CurrentSource
  connectedCoils::Vector{Vector{AbstractCoil}}
  factors::Vector{Vector{Float64}}
  currents::Vector{Float64}
  maxCurrents::Vector{Float64}
  transferFunction::Union{AbstractTransferFunction,Nothing}
  referencePositions::Vector{SVector{3,Float64}}
end

function Base.:(==)(a::T, b::T) where {T<:CurrentSource}
  return a.connectedCoils == b.connectedCoils && a.factors == b.factors && a.currents == b.currents &&
         a.maxCurrents == b.maxCurrents && a.transferFunction == b.transferFunction &&
         a.referencePositions == b.referencePositions
end

Base.length(c::CurrentSource) = length(c.connectedCoils)

function CurrentSource(connectedCoils::Vector{<:Vector}; 
                       factors = nothing, currents::Vector{Float64} = zeros(length(connectedCoils)),
                       maxCurrents::Vector{Float64} = fill(Inf,length(connectedCoils)),
                       transferFunction::Union{AbstractTransferFunction,Nothing} = nothing,
                       referencePositions = defaultReferencePositions(connectedCoils))
  if factors == nothing
    factors = [ones(length(connectedCoils[i])) for i=1:length(connectedCoils)]
  end

  connectedCoils_ = [AbstractCoil[connectedCoils[i]...] for i=1:length(connectedCoils)]

  return CurrentSource(connectedCoils_,factors,currents,maxCurrents,transferFunction,referencePositions)
end

function CurrentSource(connectedCoils::Vector{<:AbstractField}; factors = nothing, kargs...)
  connectedCoils_ = [AbstractCoil[connectedCoils[i]] for i=1:length(connectedCoils)]
  if factors == nothing
    factors_ = [ones(length(connectedCoils_[i])) for i=1:length(connectedCoils)]
  else
    factors_ = [[factors[i]] for i=1:length(connectedCoils)]
  end
  return CurrentSource(connectedCoils_; factors=factors_, kargs...)
end

function CurrentSource(cc::ComposedField; kargs...)
  return CurrentSource(cc.fields; kargs...)
end

function CurrentSource(params::Dict, generators::ComposedField; systemConfigDir = "")
  connectedCoilsStr = params["connectedCoils"]
  connectedCoils = [[generators.fields[findfirst(g->g.name == name, generators.fields)] for name in connectedCoilsStr[i]] for i=1:length(connectedCoilsStr)]

  factors = params["factors"]
  currents = params["currents"]
  maxCurrents = get(params, "maxCurrents", fill(Inf,length(currents)))
  transferFunction = _readTransferFunction(params; systemConfigDir)
  # A configuration without a transfer function may give the drive calibration as one factor per channel.
  if isnothing(transferFunction) && haskey(params, "factorCurrentToVolt")
    transferFunction = ConstantTransferFunction(Float64.(params["factorCurrentToVolt"]))
  end
  if haskey(params, "referencePositions")
    referencePositions = [SVector{3,Float64}(params["referencePositions"][3*(i-1)+j] for j=1:3) for i=1:length(connectedCoils)]
  else
    referencePositions = defaultReferencePositions(connectedCoils)
  end
  return CurrentSource(connectedCoils,factors,currents,maxCurrents,transferFunction,referencePositions)
end

function toDict(c::CurrentSource)
  params = Dict{String,Any}()
  connectedCoilsStr = [[c.connectedCoils[i][l].name for l=1:length(c.connectedCoils[i])] for i=1:length(c.connectedCoils)]
  params["connectedCoils"] = connectedCoilsStr
  params["factors"] = c.factors
  params["currents"] = c.currents
  params["maxCurrents"] = c.maxCurrents
  params["referencePositions"] = vec([c.referencePositions[i][j] for i=1:length(c.referencePositions) for j=1:3])
  if !isnothing(c.transferFunction)
    params["transferFunction"]=toDict(c.transferFunction) 
  end
  return params
end

function current!(c::CurrentSource, currents::Vector{Float64})
  c.currents .= currents
  for i=1:length(c.connectedCoils)  
    for l=1:length(c.connectedCoils[i])
      c.connectedCoils[i][l].I = c.currents[i]*c.factors[i][l]
    end
  end
end

function current(c::CurrentSource)
  return c.currents
end

function defaultReferencePositions(connectedCoils)
  referencePositions = Vector{SVector{3,Float64}}(undef,length(connectedCoils))
  for i=1:length(connectedCoils)
    if isempty(connectedCoils[i])
      referencePositions[i] = SVector{3,Float64}(0.0, 0.0, 0.0)
    else
      referencePositions[i] = mean([SVector{3,Float64}(connectedCoils[i][l].c.t) for l=1:length(connectedCoils[i])]) 
    end
  end
  return referencePositions
end

function absFieldAtUnitCurrentAndReferencePositions(c::CurrentSource)
  absFields = zeros(length(c.connectedCoils))
  for i=1:length(c.connectedCoils)
    field = zeros(3)
    for l=1:length(c.connectedCoils[i])
      field .+= sensitivity(c.connectedCoils[i][l], c.referencePositions[i]) * c.factors[i][l]
    end
    absFields[i] += norm(field)
  end
  return absFields
end


function sensitivities(c::CurrentSource, pos::AbstractVector)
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

function resistances(c::CurrentSource)
  res = zeros(Float64,length(c))
  for i=1:length(c)
    for l=1:length(c.connectedCoils[i])
      res[i] += resistance(c.connectedCoils[i][l])
    end
  end
  return res
end


"""
    optimizeCurrents(source, pos, B) -> currents [A]
    optimizeCurrents(system, pos, B) -> currents [A]

Currents that generate the flux density `B` [T] at `pos` with the least dissipated power
`∑ R_c I_c²`. The currents are also set in the source. A field the channels cannot generate is
approximated in the least-squares sense.
"""
function optimizeCurrents(c::CurrentSource, pos::AbstractVector, targetField::AbstractVector)
  S = sensitivities(c, pos)
  # Minimising IᵀRI subject to S I = B gives I = R⁻¹Sᵀy with S R⁻¹Sᵀ y = B. The pseudoinverse
  # covers channels that do not span all three directions; its tolerance is far above rounding
  # errors of the sensitivities.
  WSt = Diagonal(1 ./ resistances(c)) * transpose(S)
  I = WSt * (pinv(S * WSt; rtol = 1e-10) * targetField)
  current!(c, I)
  return I
end

"""
    driveResponse(c::CurrentSource, f) -> Vector{ComplexF64}

DAQ output voltage per ampere of each channel at frequency `f` [Hz] (complex: magnitude and phase).
A current I e^{iφ} needs the voltage `driveResponse(c, f)[k] · I e^{iφ}`. 1 V/A without a transfer function.
"""
driveResponse(c::CurrentSource, f::Real) =
  isnothing(c.transferFunction) ? ones(ComplexF64, length(c)) : response(c.transferFunction, f)[1:length(c)]

function electricalPower(c::CurrentSource)
  P = 0.0
  R = resistances(c)
  for i=1:length(c)
    P += R[i] * c.currents[i]^2
  end
  return P
end

# Transfer function stored either as sub-dictionary "transferFunction" (as written by toDict)
# or with "tfType" and its parameters directly in `params` (hand-written configs).
function _readTransferFunction(params::Dict; systemConfigDir = "")
  tfParams = haskey(params, "transferFunction") ? copy(params["transferFunction"]) : params
  haskey(tfParams, "tfType") || return nothing
  if haskey(tfParams, "tfPath")
    tfParams = merge(tfParams, Dict("tfPath" => joinpath(systemConfigDir, tfParams["tfPath"]),
                                    "tfPathAsGiven" => tfParams["tfPath"]))
  end
  return TransferFunction(tfParams)
end
