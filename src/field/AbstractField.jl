export AbstractField, toDict, gradient, fieldJacobian

abstract type AbstractField end

function Base.:(==)(a::T, b::T) where {T<:AbstractField}
  N = fieldcount(typeof(a))
  for i in 1:N
      getfield(a, i) == getfield(b, i) || return false
  end
  return true  
end

const _fieldNames = Dict{Type, Vector{String}}()

function newFieldName(t::Type, name::String)
  if !haskey(_fieldNames, t)
    _fieldNames[t] = String[]
  end
  push!(_fieldNames[t], name)
  return name
end

function newFieldName(t::Type, ::Nothing)
  if !haskey(_fieldNames, t)
    _fieldNames[t] = String[]
  end
  counter = length(_fieldNames[t]) + 1
  name = ""
  while true
    name = "$(string(t))$(counter)"
    if !(name in _fieldNames[t])
      break
    end
    counter += 1
  end
  push!(_fieldNames[t], name)
  return name
end

Base.getindex(field::AbstractField,x,y,z) = field[SA[x,y,z]]

function toDict(field::AbstractField)
  params = Dict{String,Any}()
  params["center"] = field.c.t
  params["basis"] = vec(SMatrix(field.c.R))
  return params
end

function AbstractField(params::Dict)
  if params["type"] == "ComposedField"
    return ComposedField(params)
  elseif params["type"] == "CircularCoil"
    return CircularCoil(params)
  elseif params["type"] == "RectangularCoil"
    return RectangularCoil(params)
  elseif params["type"] == "HomogenousField"
    return HomogenousField(params)
  elseif params["type"] == "GradientField"
    return GradientField(params)
  elseif params["type"] == "PermanentMagnetCuboid"
    return PermanentMagnetCuboid(params)
  elseif params["type"] == "PermanentMagnetSphere"
    return PermanentMagnetSphere(params)
  elseif params["type"] == "PermanentMagnetCylinder"
    return PermanentMagnetCylinder(params)
  elseif params["type"] == "PermanentMagnetMesh"
    return PermanentMagnetMesh(params)
  elseif params["type"] == "SoftIronCuboid"
    return SoftIronCuboid(params)
  elseif params["type"] == "Magnetometer"
    return Magnetometer(params)
  else
    error(" $(params["type"]) not yet implemented!")
  end
end

"""
    fieldJacobian(field, pos) -> SMatrix{3,3}

Spatial derivative of the field, `J[i, j] = ∂B_i/∂x_j` at `pos` [T/m], by forward-mode
automatic differentiation.
"""
fieldJacobian(field::AbstractField, pos::AbstractVector) =
  ForwardDiff.jacobian(p -> SVector{3}(field[p]), SVector{3}(pos[1], pos[2], pos[3]))

"""
    gradient(field, pos) -> [∂Bx/∂x, ∂By/∂y, ∂Bz/∂z]

Diagonal of [`fieldJacobian`](@ref).
"""
gradient(field::AbstractField, pos::AbstractVector) = Vector(diag(fieldJacobian(field, pos)))

# Analytical fields (closed-form expressions, no discretization)
export AbstractAnalyticalField
abstract type AbstractAnalyticalField <: AbstractField end

# Analytical fields have no spatial extent; return a degenerate (zero-size)
# bounding box centered at the field's coordinate-system origin.
BoundingBox(f::AbstractAnalyticalField) = BoundingBox(@SVector(zeros(3)), f.c.t)

include("GradientField.jl")
include("HomogenousField.jl")
include("ComposedField.jl")
include("magnetFormulas.jl")
include("PermanentMagnets.jl")
include("MeshMagnet.jl")
include("SoftIron.jl")
