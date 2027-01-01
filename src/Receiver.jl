export Receiver, measuresFluxChange

"What a receive channel can be made of: coils and magnetometers."
const Sensor = Union{AbstractCoil,Magnetometer}

"""
    Receiver(sensors; factors, signalLostThreshold = 0.0, transferFunction = nothing)

Receive channels, each a weighted sum of sensors: either coils, which pick up the voltage induced by
a changing flux, or magnetometers ([`Magnetometer`](@ref)), which read the flux density. One channel
cannot mix the two. `sensors` has one list per channel, or one sensor per channel.

`transferFunction` (one gain per channel) maps the induced voltage, or the flux density, to the
voltage at the DAQ input; `nothing` means unity.
"""
struct Receiver
  sensors::Vector{Vector{Sensor}}
  factors::Vector{Vector{Float64}}
  signalLostThreshold::Float64
  transferFunction::Union{AbstractTransferFunction,Nothing}
  function Receiver(sensors::Vector{<:AbstractVector}; factors = nothing, signalLostThreshold = nothing, transferFunction = nothing)
    sensors = Vector{Sensor}[Sensor[s...] for s in sensors]
    factors = isnothing(factors) ? [ones(length(s)) for s in sensors] : [collect(Float64, f) for f in factors]
    length.(sensors) == length.(factors) || throw(ArgumentError("one factor per sensor is needed in every channel"))
    for s in sensors
      allequal(x isa AbstractCoil for x in s) || throw(ArgumentError("a channel cannot combine coils with magnetometers"))
    end
    new(sensors, factors, something(signalLostThreshold, 0.0), transferFunction)
  end
end

Receiver(sensors::AbstractVector{<:AbstractField}; factors = nothing, kargs...) =
  Receiver([[s] for s in sensors]; factors = isnothing(factors) ? nothing : [[f] for f in factors], kargs...)

Receiver(sensors::ComposedField; kargs...) = Receiver(sensors.fields; kargs...)

Base.:(==)(a::Receiver, b::Receiver) =
  a.sensors == b.sensors && a.factors == b.factors && a.signalLostThreshold == b.signalLostThreshold &&
  a.transferFunction == b.transferFunction

Base.length(c::Receiver) = length(c.sensors)

"""
    measuresFluxChange(receiver) -> Vector{Bool}

Per channel: `true` for coils, whose signal is a time derivative, `false` for magnetometers.
"""
measuresFluxChange(c::Receiver) = [all(x -> x isa AbstractCoil, s) for s in c.sensors]

function Receiver(params::Dict, generators::ComposedField; systemConfigDir = "")
  byName = Dict(g.name => g for g in generators.fields)
  sensors = [[byName[name] for name in names] for names in get(params, "sensors", get(params, "connectedCoils", []))]
  # A file may list factors for more channels than it connects; those without a channel have no meaning.
  factors = params["factors"][1:min(end, length(sensors))]
  return Receiver(sensors; factors, signalLostThreshold = get(params, "signalLostThreshold", 0.0),
                  transferFunction = _readTransferFunction(params; systemConfigDir))
end

function toDict(c::Receiver)
  params = Dict{String,Any}()
  params["sensors"] = [[s.name for s in channel] for channel in c.sensors]
  params["factors"] = c.factors
  params["signalLostThreshold"] = c.signalLostThreshold
  isnothing(c.transferFunction) || (params["transferFunction"] = toDict(c.transferFunction))
  return params
end

function sensitivities(c::Receiver, pos::AbstractVector)
  sens = zeros(float(eltype(pos)), 3, length(c))
  for i in 1:length(c), (sensor, factor) in zip(c.sensors[i], c.factors[i])
    s = sensitivity(sensor, pos) * factor
    for k in 1:3
      @inbounds sens[k, i] += s[k]
    end
  end
  return sens
end
