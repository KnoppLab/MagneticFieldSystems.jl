# Common look of all figures of the documentation: white background, recessive axes, one blue
# scale for magnitudes, blue and orange for the two things a figure compares.
using CairoMakie

const BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
const INK, MUTED, GRIDCOLOR = "#191919", "#666666", "#e6e8eb"
const MAGNITUDE = cgrad(["#f4f9ff", "#b7d6f7", "#6aa9ec", "#257de0", "#14519a", "#0a2c57"])

function docsTheme()
  axis = (; xgridcolor = GRIDCOLOR, ygridcolor = GRIDCOLOR, topspinevisible = false, rightspinevisible = false,
          leftspinecolor = MUTED, bottomspinecolor = MUTED, xtickcolor = MUTED, ytickcolor = MUTED,
          xticklabelcolor = MUTED, yticklabelcolor = MUTED, xlabelcolor = INK, ylabelcolor = INK,
          titlecolor = INK, titlefont = :bold, titlealign = :left)
  Theme(; fontsize = 15, backgroundcolor = :white, textcolor = INK, linewidth = 2.5, Axis = axis,
        Colorbar = (; tickcolor = MUTED, ticklabelcolor = MUTED, labelcolor = INK, spinewidth = 0))
end

# The cut of a circular coil around the x axis through the x-y plane: one dot per side, in mm.
function drawCut!(ax, coil)
  x, R = 1e3 * coil.c.t[1], 1e3 * coil.radius
  scatter!(ax, [x, x], [R, -R]; color = ORANGE, markersize = 16, strokecolor = :white, strokewidth = 2)
end
