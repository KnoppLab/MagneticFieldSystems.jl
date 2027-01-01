module MagneticFieldSystems

using Reexport
@reexport using StaticArrays
using TOML
using LinearAlgebra, Statistics
using FileIO
using HDF5
using Colors
using Interpolations
import ForwardDiff

export μ₀

const μ₀ = 4π*1e-7

function __init__()
  #detect_toml(io) = endswith(io.name,".toml>")
  #add_format(format"TOML", detect_toml,[".toml"], [:TOML])
end

include("CoordinateSystem.jl")
include("BoundingBox.jl")
include("field/AbstractField.jl")
include("wires/wires.jl")
include("coils/coils.jl")
include("Magnetometer.jl")
include("Force.jl")
include("TransferFunction.jl")
include("CurrentSource.jl")
include("Receiver.jl")
include("Feedthrough.jl")
include("MagneticFieldSystem.jl")
include("FieldEvaluation.jl")
include("InductanceEvaluation.jl")

# This is defined in the Makie backend
export viewer
function viewer end
# This is defined in the Makie backend
export plotField!
function plotField! end
export plotFieldOverview!
function plotFieldOverview! end
# This is defined in the GLMakie backend
export display_fig_in_new_window, close!, changeWindowCloseCallback, setWindowIcon
function display_fig_in_new_window end
function close! end
function changeWindowCloseCallback end
function setWindowIcon end



end
