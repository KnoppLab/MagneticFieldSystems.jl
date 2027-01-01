export HomogenousField

"""
    HomogenousField([c,] B)

The same flux density `B` [T] everywhere, given in the axes of the coordinate system `c`.
"""
struct HomogenousField <: AbstractAnalyticalField
  name::String
  c::CoordinateSystem
  A::AbstractVector
end

HomogenousField(name::Union{String,Nothing}, c::CoordinateSystem, A::AbstractVector) =
  HomogenousField(newFieldName(HomogenousField, name), c, A)

HomogenousField(c::CoordinateSystem, A::AbstractVector) = HomogenousField(nothing, c, A)
HomogenousField(A::AbstractVector) = HomogenousField(CoordinateSystem(), A)

function Base.getindex(field::HomogenousField, pos::AbstractVector)
  # Homogeneous field: constant in space, independent of position.
  return field.c.R * field.A
end

function toDict(field::HomogenousField)
  params = invoke(toDict, Tuple{AbstractField}, field)
  params["type"] = "HomogenousField"
  params["name"] = field.name
  params["A"] = vec(field.A)
  return params
end

function HomogenousField(params::Dict)
  name = params["name"]
  c = CoordinateSystem(params)
  A = params["A"]
  return HomogenousField(name, c, A)
end
