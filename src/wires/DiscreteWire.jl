export Wire, DiscreteWire, wireLength


"""
    DiscreteWire{T<:AbstractFloat}

Represents a discretized wire as an array of points (`positions`) and their corresponding directions (`paths`). 
This structure serves as an approximation for an arbitrarily shaped wire. As the level of discretization 
increases, the representation becomes more accurate.

# Fields
- `positions::Array{T,2}`: A 2D array representing the positions of the discrete points along the wire.
- `paths::Array{T,2}`: A 2D array representing the directions or paths associated with each point.

This is useful for modeling and simulating wires with complex geometries. The type parameter `T` allows 
for flexibility in the precision of the floating-point representation.
"""
struct DiscreteWire{T<:AbstractFloat}
    positions::Array{T, 2}
    paths::Array{T, 2}
end

function Base.:(==)(a::DiscreteWire{T}, b::DiscreteWire{T}) where {T}
    return a.positions == b.positions && a.paths == b.paths
end

function DiscreteWire(points::AbstractVector{<:SVector{3, T}}, paths::AbstractVector{<:SVector{3, T}}) where {T <: AbstractFloat}
    positions = hcat(points...)
    directions = hcat(paths...)
    return DiscreteWire{T}(positions, directions)
end


const Wire = DiscreteWire


function wireLength(w::Wire)
    sum = 0.0
    for l=1:size(w.positions,2)
        posDiff = w.positions[:,l] - w.paths[:,l]
        sum += norm(posDiff)
    end
    return sum
end


function sensitivity(wire::DiscreteWire{T}, r::SVector{3, T}) where {T <: AbstractFloat}
    rx, ry, rz = r[1], r[2], r[3]
    pos_mat = wire.positions
    path_mat = wire.paths
    N = size(pos_mat, 2)
    Bx = zero(T)
    By = zero(T)
    Bz = zero(T)
    @inbounds @simd for l in 1:N
        dx = rx - pos_mat[1, l]
        dy = ry - pos_mat[2, l]
        dz = rz - pos_mat[3, l]
        r2 = dx * dx + dy * dy + dz * dz
        inv_r3 = one(T) / (r2 * sqrt(r2))
        dlx = path_mat[1, l]
        dly = path_mat[2, l]
        dlz = path_mat[3, l]
        Bx += (dly * dz - dlz * dy) * inv_r3
        By += (dlz * dx - dlx * dz) * inv_r3
        Bz += (dlx * dy - dly * dx) * inv_r3
    end
    factor = T(1e-7)
    return SVector{3, T}(Bx * factor, By * factor, Bz * factor)
end
