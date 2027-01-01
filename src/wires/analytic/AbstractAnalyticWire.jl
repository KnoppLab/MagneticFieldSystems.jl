export AbstractAnalyticWire, discretize

"""
    AbstractAnalyticWire

An abstract type that represents an analytic wire, where the wire's geometry is defined as a function of a real parameter `t` within the interval `[0, 1]`. 
    Subtypes should implement the `pos` and `tangent` functions to define the wire's position and tangent vector, respectively.
"""
abstract type AbstractAnalyticWire end


"""
    discretize(wire::T, n::Int) where T <: AbstractAnalyticWire

Discretizes an analytic wire into a series of discrete segments.

# Arguments
- `wire::T`: An instance of a type that is a subtype of `AbstractAnalyticWire`.
- `n::Int`: The number of segments to divide the wire into.

# Returns
A `DiscreteWire` object containing:
- The starting points of each segment.
- The vectors representing the segments.

The function computes `n` segments by evaluating the analytic representation of the wire at `n+1` evenly spaced points along its parameter range `[0, 1]`.
"""
function discretize(wire::T, n::Int) where T <: AbstractAnalyticWire
    points = [pos(wire, t) for t in LinRange(0, 1, n+1)]
    return DiscreteWire(
        points[1:end-1],
        points[2:end] .- points[1:end-1],
    )
end
