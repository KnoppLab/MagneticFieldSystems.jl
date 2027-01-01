export StraightWireSegmentZ, sensitivity

using CoordinateTransformations


"""
    StraightWireSegmentZ

Represents a straight wire segment aligned along the Z-axis. 

# Fields
- `L::AbstractFloat`: The half-length of the wire segment along the Z-axis.

This struct is used to model a straight wire segment for magnetic field calculations.
"""
struct StraightWireSegmentZ{T<:AbstractFloat}
    L::T
end


function sensitivity(wire::StraightWireSegmentZ{T}, r::Cylindrical{T, A}) where {T, A}
    theta_vecor = SVector{3, T}(-sin(r.θ), cos(r.θ), 0.0)
    return - 1e-7 * ((r.z - wire.L)/sqrt(r.r^2 + (r.z - wire.L)^2) - (r.z + wire.L)/sqrt(r.r^2 + (r.z + wire.L)^2)) / r.r .* theta_vecor
end


function sensitivity(wire::StraightWireSegmentZ{T}, r::SVector{3, T}) where {T <: AbstractFloat}
    return sensitivity(wire, CylindricalFromCartesian()(r))
end
