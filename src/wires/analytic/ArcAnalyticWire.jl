export ArcAnalyticWire


struct ArcAnalyticWire{T <: AbstractFloat} <: AbstractAnalyticWire
    # public
    c::CoordinateSystem
    rho::T
    theta_start::T
    theta_end::T
    current::T
    # private
    length::T
end


function ArcAnalyticWire(c::CoordinateSystem, rho::T, theta_start::T, theta_end::T, current::T=one(T)) where {T <: AbstractFloat}
    if rho <= 0.0
        throw(DomainError("Radius of curvature must be positive."))
    end

    if theta_start == theta_end
        throw(DomainError("Start and end angles cannot be the same."))
    end

    length = rho * abs(theta_end - theta_start)
    return ArcAnalyticWire{T}(c, rho, theta_start, theta_end, current, length)
end


function theta(wire::ArcAnalyticWire{T}, t) where T <: AbstractFloat
    return wire.theta_start + t * (wire.theta_end - wire.theta_start)
end


function pos(wire::ArcAnalyticWire{T}, t::T) where T <: AbstractFloat
    check_t(t)
    r = [wire.rho*cos(theta(wire, t)), wire.rho*sin(theta(wire, t)), 0.0]
    return wire.c(r)
end


function tangent(wire::ArcAnalyticWire{T}, t::T) where T <: AbstractFloat
    check_t(t)
    d = [wire.rho * -sin(theta(wire, t)), wire.rho * cos(theta(wire, t)), 0.0]
    return wire.c.R * d
end


function sensitivity(wire::ArcAnalyticWire, r::SVector{3})
    r_local = inv(wire.c)(r)
    S = sensitivity(ArcWireSegment(wire.rho, wire.theta_start, wire.theta_end), r_local)
    return wire.current * wire.c.R * S
end
