export MagneticFieldSystem, save, txSensitivities, rxSensitivities,
       txSensitivityJacobians, rxSensitivityJacobians, feedthroughResponse

emptySource() = CurrentSource([Vector{AbstractCoil}()], factors=[Float64[]])
emptyReceiver() = InductiveReceiver([Vector{AbstractCoil}()], factors=[Float64[]])

"""
    MagneticFieldSystem(generators, source, receiver = …, bbox = BoundingBox(generators);
                        feedthrough = nothing)

Coils (`generators`) wired into the channels of a current source (`source`) and into RX
channels (`receiver`). How a source channel is driven (alternating, direct current) is not part
of the field system. `feedthrough` describes the direct source → RX coupling (see
[`AbstractFeedthrough`](@ref)).
"""
@kwdef struct MagneticFieldSystem
  generators::ComposedField
  source::CurrentSource = emptySource()
  receiver::InductiveReceiver = emptyReceiver()
  bbox::BoundingBox
  feedthrough::Union{Nothing,AbstractFeedthrough} = nothing
end

MagneticFieldSystem(generators::ComposedField, source::CurrentSource, receiver::InductiveReceiver, bbox::BoundingBox;
                    feedthrough = nothing) =
  MagneticFieldSystem(generators, source, receiver, bbox, feedthrough)

MagneticFieldSystem(generators::ComposedField, source::CurrentSource, receiver::InductiveReceiver = emptyReceiver(); kargs...) =
  MagneticFieldSystem(generators, source, receiver, BoundingBox(generators); kargs...)

MagneticFieldSystem(generators::ComposedField; kargs...) =
  MagneticFieldSystem(generators, emptySource(), emptyReceiver(), BoundingBox(generators); kargs...)

function Base.:(==)(a::T, b::T) where {T<:MagneticFieldSystem}
  return a.generators == b.generators && a.source == b.source && a.receiver == b.receiver && a.bbox == b.bbox &&
         a.feedthrough == b.feedthrough
end

function MagneticFieldSystem(params::Dict; kargs...)
  generatorsDict = params["FieldGenerators"]
  generatorsDict["name"] = "FieldGenerators"
  generators = AbstractField(generatorsDict)
  configDir = get(kargs, :systemConfigDir, "")
  source = CurrentSource(params["CurrentSource"], generators, systemConfigDir = configDir)
  receiver = InductiveReceiver(params["InductiveReceiver"], generators; systemConfigDir = configDir)
  if haskey(params, "BoundingBox")
    bbox = BoundingBox(params["BoundingBox"])
  else
    bbox = BoundingBox(generators)
  end
  feedthrough = haskey(params, "Feedthrough") ? Feedthrough(params["Feedthrough"]) : nothing
  return MagneticFieldSystem(generators, source, receiver, bbox, feedthrough)
end

function MagneticFieldSystem(filename::String; kargs...)
  params = TOML.parsefile(filename)
  MagneticFieldSystem(params; kargs...)
end

function toDict(fs::MagneticFieldSystem)
  params = Dict{String,Any}()
  params["FieldGenerators"] = toDict(fs.generators)
  params["CurrentSource"] = toDict(fs.source)
  params["InductiveReceiver"] = toDict(fs.receiver)
  params["BoundingBox"] = toDict(fs.bbox)
  isnothing(fs.feedthrough) || (params["Feedthrough"] = toDict(fs.feedthrough))
  return params
end

function FileIO.save(filename::String, fs::MagneticFieldSystem)
  open(filename,"w") do fd
    TOML.print(fd, toDict(fs))
  end
end

function Base.write(file::HDF5.File, fs::MagneticFieldSystem; path="/fieldSystem")
  buf = IOBuffer()
  TOML.print(buf, toDict(fs))
  str = String(take!(buf))
  write(file, path, str)
  return
end

function MagneticFieldSystem(file::HDF5.File; path="/fieldSystem", kargs...)
  str = read(file, path)
  params = TOML.parse(str)
  return MagneticFieldSystem(params; kargs...)
end

"""
    txSensitivities(fs, pos) -> Matrix (3 × nTx)

Field per ampere of every source channel at `pos` [T/A], one column per channel.
"""
function txSensitivities(fs::MagneticFieldSystem, pos::AbstractVector)
  return sensitivities(fs.source, pos)
end


function txResistances(fs::MagneticFieldSystem)
  return resistances(fs.source)
end

"""
    rxSensitivities(fs, pos) -> Matrix (3 × nRx)

Sensitivity of every receive channel at `pos` [T/A], one column per channel: a magnetic moment `m`
at `pos` induces `-p ⋅ dm/dt` in a channel with sensitivity `p`.
"""
function rxSensitivities(fs::MagneticFieldSystem, pos::AbstractVector)
  return sensitivities(fs.receiver, pos)
end

# J[i, j, c] = ∂S[i, c]/∂x_j for the 3×nCh sensitivity matrix S of `src` at `pos`
function sensitivityJacobians(src, pos::AbstractVector)
  p0 = SVector{3}(pos[1], pos[2], pos[3])
  S = sensitivities(src, p0)
  J = ForwardDiff.jacobian(p -> sensitivities(src, p), p0)   # (3·nCh) × 3, S in column-major order
  return permutedims(reshape(J, 3, size(S, 2), 3), (1, 3, 2))
end

"""
    txSensitivityJacobians(fs, pos) -> Array (3, 3, nTx)

Spatial derivative of the TX sensitivities: `J[i, j, c] = ∂S[i, c]/∂x_j` [T/(A m)], with `S`
from [`txSensitivities`](@ref). Computed by forward-mode automatic differentiation.
"""
txSensitivityJacobians(fs::MagneticFieldSystem, pos::AbstractVector) = sensitivityJacobians(fs.source, pos)

"""
    rxSensitivityJacobians(fs, pos) -> Array (3, 3, nRx)

Spatial derivative of the RX sensitivities: `J[i, j, c] = ∂S[i, c]/∂x_j` [T/(A m)], with `S`
from [`rxSensitivities`](@ref). Computed by forward-mode automatic differentiation.
"""
rxSensitivityJacobians(fs::MagneticFieldSystem, pos::AbstractVector) = sensitivityJacobians(fs.receiver, pos)

"""
    feedthroughResponse(fs, f) -> Matrix{ComplexF64} (nRx × nTx)

Feedthrough H(f) [V/A] from source currents to induced RX voltages; zero without a feedthrough model.
"""
feedthroughResponse(fs::MagneticFieldSystem, f::Real) =
  isnothing(fs.feedthrough) ? zeros(ComplexF64, length(fs.receiver), length(fs.source)) : response(fs.feedthrough, f)

BoundingBox(fs::MagneticFieldSystem) = fs.bbox

function optimizeCurrents(fs::MagneticFieldSystem, pos::AbstractVector, targetField::AbstractVector)
  return optimizeCurrents(fs.source, pos, targetField)
end

function electricalPower(fs::MagneticFieldSystem)
  return electricalPower(fs.source)
end
