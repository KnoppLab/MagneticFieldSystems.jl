export Magnetometer, measure

"""
    Magnetometer([name,] c)

Point sensor at the origin of the coordinate system `c` that measures the component of the flux
density along `u`, for instance a fluxgate or a Hall sensor. Use one magnetometer per axis of a
vector magnetometer. In a channel of a [`Receiver`](@ref), two of them with the factors `1` and `-1`
form a gradiometer. A magnetometer generates no field.
"""
struct Magnetometer <: AbstractField
  name::String
  c::CoordinateSystem
  Magnetometer(name::Union{String,Nothing}, c::CoordinateSystem) = new(newFieldName(Magnetometer, name), c)
end

Magnetometer(c::CoordinateSystem) = Magnetometer(nothing, c)

_sensorAxis(s::Magnetometer) = s.c.R[:, 1]

Base.getindex(::Magnetometer, pos::AbstractVector) = zero(SVector{3,float(eltype(pos))})

"""
    measure(magnetometer, field) -> B [T]

Component of `field` along the axis of the magnetometer, at its position.
"""
measure(s::Magnetometer, field::AbstractField) = dot(_sensorAxis(s), SVector{3}(field[s.c.t]))

"""
    sensitivity(magnetometer, pos) -> SVector{3} [T/(A m²)]

A magnetic moment `m` at `pos` gives the reading `p ⋅ m`. By reciprocity, `p` is the field that a
unit dipole along the sensor axis, placed at the sensor, generates at `pos`.
"""
sensitivity(s::Magnetometer, pos::AbstractVector) = dipoleField(_sensorAxis(s), SVector{3}(pos) - s.c.t)

BoundingBox(s::Magnetometer) = BoundingBox(zero(SVector{3,Float64}), s.c.t)

function toDict(s::Magnetometer)
  params = invoke(toDict, Tuple{AbstractField}, s)
  params["type"] = "Magnetometer"
  params["name"] = s.name
  return params
end

Magnetometer(params::Dict) = Magnetometer(params["name"], CoordinateSystem(params))
