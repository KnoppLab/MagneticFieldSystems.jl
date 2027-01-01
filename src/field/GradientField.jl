export GradientField

"""
    GradientField([c,] G)

Field that grows linearly from zero at the origin of the coordinate system `c`: `B = G r` in its
axes. `G` [T/m] is a 3 × 3 matrix or the vector of its diagonal.
"""
struct GradientField <: AbstractAnalyticalField
  name::String
  c::CoordinateSystem
  G::AbstractMatrix
end

GradientField(name::Union{String,Nothing}, c::CoordinateSystem, G::AbstractMatrix) =
  GradientField(newFieldName(GradientField, name), c, G)

GradientField(c::CoordinateSystem, G::AbstractVector) = GradientField(c, diagm(G))
GradientField(c::CoordinateSystem, G::AbstractMatrix) = GradientField(nothing, c, G)
GradientField(G::AbstractVector) = GradientField(CoordinateSystem(), G)
GradientField(G::AbstractMatrix) = GradientField(CoordinateSystem(), G)

function Base.getindex(field::GradientField, pos::AbstractVector)
  posLocal = inv(field.c)(pos)
  return field.c.R * (field.G*posLocal)
end

function toDict(field::GradientField)
  params = invoke(toDict, Tuple{AbstractField}, field)
  params["type"] = "GradientField"
  params["name"] = field.name
  params["G"] = vec(field.G)
  return params
end

function GradientField(params::Dict)
  name = params["name"]
  c = CoordinateSystem(params)
  Gv = params["G"]
  G = reshape(Gv, 3, 3)
  return GradientField(name, c, G)
end
