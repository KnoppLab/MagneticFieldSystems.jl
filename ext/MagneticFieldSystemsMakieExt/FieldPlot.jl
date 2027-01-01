# FieldPlot.jl — 2D/3D `plotField!` helpers and 2D `evaluateField` overload
# Lives in the Makie extension; dispatches on Axis / Axis3.

using LinearAlgebra

# ----------------------------------------------------------------------------
# Internal helpers
# ----------------------------------------------------------------------------

""" Map `component` symbol (:mag, :x, :y, :z) to a scalar slice matrix from a
2D field `B` of shape `(3, nu, nv)` → returns `(nu, nv)`. """
function _scalar_field_2d(B::AbstractArray{<:Real, 3}, component::Symbol)
    if component === :mag
        return @inbounds sqrt.(B[1, :, :].^2 .+ B[2, :, :].^2 .+ B[3, :, :].^2)
    elseif component === :x
        return @inbounds B[1, :, :]
    elseif component === :y
        return @inbounds B[2, :, :]
    elseif component === :z
        return @inbounds B[3, :, :]
    else
        error("component must be one of :mag, :x, :y, :z (got $component)")
    end
end

# Heatmap matrix for a 3D field of shape (3, nx, ny, nz) along a given slice index.
function _scalar_field_slice(B3d::AbstractArray{<:Real, 4}, component::Symbol, axis::Int, idx::Int)
    nx, ny, nz = size(B3d, 2), size(B3d, 3), size(B3d, 4)
    if axis == 1  # YZ slice: matrix (ny, nz)
        return component === :mag ? [sqrt(B3d[1,idx,j,k]^2+B3d[2,idx,j,k]^2+B3d[3,idx,j,k]^2) for j in 1:ny, k in 1:nz] :
               component === :x   ? [B3d[1,idx,j,k] for j in 1:ny, k in 1:nz] :
               component === :y   ? [B3d[2,idx,j,k] for j in 1:ny, k in 1:nz] :
                                    [B3d[3,idx,j,k] for j in 1:ny, k in 1:nz]
    elseif axis == 2  # XZ slice: matrix (nx, nz)
        return component === :mag ? [sqrt(B3d[1,i,idx,k]^2+B3d[2,i,idx,k]^2+B3d[3,i,idx,k]^2) for i in 1:nx, k in 1:nz] :
               component === :x   ? [B3d[1,i,idx,k] for i in 1:nx, k in 1:nz] :
               component === :y   ? [B3d[2,i,idx,k] for i in 1:nx, k in 1:nz] :
                                    [B3d[3,i,idx,k] for i in 1:nx, k in 1:nz]
    else  # axis == 3, XY slice: matrix (nx, ny)
        return component === :mag ? [sqrt(B3d[1,i,j,idx]^2+B3d[2,i,j,idx]^2+B3d[3,i,j,idx]^2) for i in 1:nx, j in 1:ny] :
               component === :x   ? [B3d[1,i,j,idx] for i in 1:nx, j in 1:ny] :
               component === :y   ? [B3d[2,i,j,idx] for i in 1:nx, j in 1:ny] :
                                    [B3d[3,i,j,idx] for i in 1:nx, j in 1:ny]
    end
end

""" Resolve arrow stride: 0 → auto (n÷12, clamped to ≥1). """
_auto_stride(n::Int) = max(1, n ÷ 12)

# ----------------------------------------------------------------------------
# 2D plotField! — heatmap of a planar slice + optional arrows + optional geometry
# ----------------------------------------------------------------------------

"""
    MagneticFieldSystems.plotField!(ax, field, u, v;
        plane=:z, offset=0.0, component=:mag,
        show_arrows=false, arrow_stride=0,
        colorrange=nothing, colormap=nothing,
        show_geometry=false, scale=1.0, kwargs...)

Plot a 2D scalar slice of `field` (an `AbstractField` or `MagneticFieldSystem`)
onto `ax`. The coordinates `u, v` span the chosen `plane` (:x → YZ, :y → XZ,
:z → XY) at the given `offset` along the remaining axis.

Works with both `Axis` (plain 2D heatmap) and `Axis3` (heatmap lifted via
`transformation=(plane, offset)`).

## Keyword arguments
- `component`: `:mag` (default), `:x`, `:y`, `:z` — which B component to display.
- `show_arrows`: overlay in-plane vector arrows (uses `arrows3d!` with `normalize=true`).
- `arrow_stride` (0): subsampling stride for arrows. 0 → auto (`max(1, n÷12)`).
- `colorrange` / `colormap`: pass through to `heatmap!`. Auto-default to
  sequential (`:viridis`, `(0, max)`) for `:mag` and diverging (`:RdBu`,
  `(-max, +max)`) for `:x/:y/:z`.
- `show_geometry`: overlay `plot!(ax, field; scale=scale)`.
"""
function MagneticFieldSystems.plotField!(ax, field, u, v;
                                              plane::Symbol=:z,
                                              offset::Real=0.0,
                                              component::Symbol=:mag,
                                              show_arrows::Bool=false,
                                              arrow_stride::Int=0,
                                              colorrange=nothing,
                                              colormap=nothing,
                                              show_geometry::Bool=false,
                                              scale=1.0,
                                              kwargs...)
    # Evaluate 2D slice: returns Array{Float64, 3} of shape (3, nu, nv)
    # Evaluation always uses the original SI coordinates; `scale` only affects display.
    B2d = MagneticFieldSystems.evaluateField(field, u, v; plane=plane, offset=offset)
    scalar = _scalar_field_2d(B2d, component)

    # Display-scaled coordinates (e.g. m → mm when scale=1000)
    uu = collect(Float64, u) .* scale
    vv = collect(Float64, v) .* scale
    offset_disp = Float64(offset) * scale

    # Auto colormap / colorrange
    cmax = maximum(abs, scalar)
    if cmax == 0.0
        cmax = 1.0
    end
    if colormap === nothing
        colormap = component === :mag ? :viridis : :RdBu
    end
    if colorrange === nothing
        colorrange = component === :mag ? (0.0, cmax) : (-cmax, cmax)
    end

    # Convert user convention (:x→YZ, :y→XZ, :z→XY) to Makie plane symbol
    makie_plane = plane === :x ? :yz : (plane === :y ? :xz : :xy)

    # Heatmap — 2D matrix expected as (nu, nv) indexed by (u, v)
    if ax isa Axis3
        pl = heatmap!(ax, uu, vv, scalar;
                      transformation=(makie_plane, offset_disp),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    else
        # Axis: first heatmap arg is x-axis, second y-axis, matrix indexed [x, y]
        pl = heatmap!(ax, uu, vv, scalar;
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end

    # Optional in-plane vector arrows
    if show_arrows
        su = _auto_stride(length(uu))
        sv = _auto_stride(length(vv))
        iu = collect(firstindex(uu):su:lastindex(uu))
        iv = collect(firstindex(vv):sv:lastindex(vv))
        nu, nv = length(iu), length(iv)

        # pick in-plane components for the arrows depending on plane
        comp_idx = plane === :x ? (2, 3) : (plane === :y ? (1, 3) : (1, 2))

        # Build (u, v) grid of arrow base points and directions
        if ax isa Axis3
            pts = Point3f[]
            vecs = Vec3f[]
            for (jj, iv_idx) in enumerate(iv)
                for (ii, iu_idx) in enumerate(iu)
                    # 3D position depends on the plane (display-scaled)
                    if plane === :x
                        p = Point3f(Float32(offset_disp), Float32(uu[iu_idx]), Float32(vv[iv_idx]))
                    elseif plane === :y
                        p = Point3f(Float32(uu[iu_idx]), Float32(offset_disp), Float32(vv[iv_idx]))
                    else  # :z
                        p = Point3f(Float32(uu[iu_idx]), Float32(vv[iv_idx]), Float32(offset_disp))
                    end
                    push!(pts, p)
                    b = SVector(B2d[1, iu_idx, iv_idx],
                                B2d[2, iu_idx, iv_idx],
                                B2d[3, iu_idx, iv_idx])
                    push!(vecs, Vec3f(Float32(b[1]), Float32(b[2]), Float32(b[3])))
                end
            end
            du = length(uu) > 1 ? (uu[end] - uu[1]) / (length(uu) - 1) : 1.0
            dv = length(vv) > 1 ? (vv[end] - vv[1]) / (length(vv) - 1) : 1.0
            len = Float32(0.8 * min(du, dv))
            arrows3d!(ax, pts, vecs; color=:white, normalize=true,
                      lengthscale=len, visible=true, kwargs...)
        else
            # 2D Axis — use 2D arrows
            pus = [uu[i] for i in iu for j in iv]
            pvs = [vv[j] for i in iu for j in iv]
            vus = [B2d[comp_idx[1], i, j] for i in iu for j in iv]
            vvs = [B2d[comp_idx[2], i, j] for i in iu for j in iv]
            du = length(uu) > 1 ? (uu[end] - uu[1]) / (length(uu) - 1) : 1.0
            dv = length(vv) > 1 ? (vv[end] - vv[1]) / (length(vv) - 1) : 1.0
            len = 0.8 * min(du, dv)
            maxnorm = maximum(sqrt.(vus.^2 .+ vvs.^2))
            if maxnorm == 0
                maxnorm = 1.0
            end
            # Normalize via fixed lengthscale so the plotting scales sensibly
            arrows2d!(ax, pus, pvs, vus, vvs;
                      lengthscale=len / maxnorm, color=:white, kwargs...)
        end
    end

    # Optional overlay of the field generator geometry
    if show_geometry
        plot!(ax, field; scale=scale, kwargs...)
    end

    return pl
end

# ----------------------------------------------------------------------------
# 3D plotField! — slice heatmaps (+ optional arrows + optional geometry)
# ----------------------------------------------------------------------------

"""
    MagneticFieldSystems.plotField!(ax, field, x, y, z;
        component=:mag,
        show_arrows=false, arrow_stride=0,
        visible_slices=(true, true, true),
        slice_indices=:center,
        colorrange=nothing, colormap=nothing,
        show_geometry=false, scale=1.0, kwargs...)

Plot one or more ortho-slices of a 3D field on an `Axis3`. `visible_slices`
controls which slice planes are drawn: `(YZ, XZ, XY)`.

`slice_indices` is either `:center` (index in the middle of each axis) or a
tuple `(ix, iy, iz)` selecting one slice per axis. Only slices whose
`visible_slices` entry is `true` are drawn.
"""
function MagneticFieldSystems.plotField!(ax::Axis3, field, x, y, z;
                                               component::Symbol=:mag,
                                               show_arrows::Bool=false,
                                               arrow_stride::Int=0,
                                               visible_slices::Tuple{Bool,Bool,Bool}=(true, true, true),
                                               slice_indices=:center,
                                               colorrange=nothing,
                                               colormap=nothing,
                                               show_geometry::Bool=false,
                                               scale=1.0,
                                               kwargs...)
    B3d = MagneticFieldSystems.evaluateField(field, x, y, z)
    nx, ny, nz = size(B3d, 2), size(B3d, 3), size(B3d, 4)
    # Display-scaled coordinates (e.g. m → mm when scale=1000)
    xc = collect(Float64, x) .* scale
    yc = collect(Float64, y) .* scale
    zc = collect(Float64, z) .* scale

    # Resolve slice indices
    if slice_indices === :center
        ix = (nx + 1) ÷ 2
        iy = (ny + 1) ÷ 2
        iz = (nz + 1) ÷ 2
    else
        ix, iy, iz = slice_indices
        ix = clamp(ix, 1, nx)
        iy = clamp(iy, 1, ny)
        iz = clamp(iz, 1, nz)
    end

    # Global magnitude for consistent color scaling across all slices
    full_mag = 0.0
    @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
        v = component === :mag  ? sqrt(B3d[1,i,j,k]^2+B3d[2,i,j,k]^2+B3d[3,i,j,k]^2) :
            component === :x   ? B3d[1,i,j,k] :
            component === :y   ? B3d[2,i,j,k] :
                                 B3d[3,i,j,k]
        av = abs(v)
        if av > full_mag
            full_mag = av
        end
    end
    if full_mag == 0.0
        full_mag = 1.0
    end
    if colormap === nothing
        colormap = component === :mag ? :viridis : :RdBu
    end
    if colorrange === nothing
        colorrange = component === :mag ? (0.0, full_mag) : (-full_mag, full_mag)
    end

    pc = nothing  # keep last plot for Colorbar

    if visible_slices[1] && nx > 0  # YZ slice at ix
        mat = _scalar_field_slice(B3d, component, 1, ix)
        pc = heatmap!(ax, yc, zc, mat; transformation=(:yz, xc[ix]),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end
    if visible_slices[2] && ny > 0  # XZ slice at iy
        mat = _scalar_field_slice(B3d, component, 2, iy)
        pc = heatmap!(ax, xc, zc, mat; transformation=(:xz, yc[iy]),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end
    if visible_slices[3] && nz > 0  # XY slice at iz
        mat = _scalar_field_slice(B3d, component, 3, iz)
        pc = heatmap!(ax, xc, yc, mat; transformation=(:xy, zc[iz]),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end

    if show_arrows
        su = _auto_stride(nx)
        sv = _auto_stride(ny)
        sw = _auto_stride(nz)
        iu = collect(firstindex(xc):su:lastindex(xc))
        iv = collect(firstindex(yc):sv:lastindex(yc))
        iw = collect(firstindex(zc):sw:lastindex(zc))
        du = length(xc) > 1 ? (xc[end] - xc[1]) / (length(xc) - 1) : 1.0
        dv = length(yc) > 1 ? (yc[end] - yc[1]) / (length(yc) - 1) : 1.0
        dw = length(zc) > 1 ? (zc[end] - zc[1]) / (length(zc) - 1) : 1.0
        len = Float32(0.8 * min(du, dv, dw))

        pts = Point3f[]
        vecs = Vec3f[]
        for k in iw, j in iv, i in iu
            push!(pts, Point3f(Float32(xc[i]), Float32(yc[j]), Float32(zc[k])))
            push!(vecs, Vec3f(Float32(B3d[1, i, j, k]),
                             Float32(B3d[2, i, j, k]),
                             Float32(B3d[3, i, j, k])))
        end
        arrows3d!(ax, pts, vecs; color=:black, normalize=true,
                  lengthscale=len, visible=true, kwargs...)
    end

    if show_geometry
        plot!(ax, field; scale=scale, kwargs...)
    end

    return pc
end

# ----------------------------------------------------------------------------
# plotFieldOverview! — 3-central-slices overview plot (encapsulated pattern)
# ----------------------------------------------------------------------------

"""
    MagneticFieldSystems.plotFieldOverview!(ax3::Axis3, field;
        bbox=nothing, n=21, component=:mag,
        show_arrows=true, show_geometry=true,
        visible_slices=(true, true, true),
        colorrange=nothing, colormap=nothing,
        scale=1.0, slice_offset=0.5, kwargs...)

Plot an overview of `field` on a 3D `Axis3` by evaluating only the three
central ortho-slices (at the bounding-box center) and rendering each as a
heatmap (with optional in-plane vector arrows) plus optional geometry
overlay. This is the efficient alternative to evaluating a full 3D grid when
only the central slices are needed.

## Arguments
- `ax3`: a Makie `Axis3` to plot into.
- `field`: an `AbstractField` or `MagneticFieldSystem`.

## Keyword arguments
- `bbox`: a `BoundingBox` defining the evaluation region. Defaults to
  `BoundingBox(field)`, i.e. the tight box around the generator. Pass e.g.
  `BoundingBox([0.2, 0.2, 0.2], [0, 0, 0])` for a 20 cm cube centered at the origin.
- `n` (21): number of grid points per in-plane axis for each slice.
- `component` (:mag): `:mag`, `:x`, `:y`, or `:z`.
- `show_arrows` (true): overlay normalized in-plane vector arrows on each slice.
- `show_geometry` (true): overlay the generator geometry via `plot!`.
- `visible_slices` ((true, true, true)): which of the three central slices to
  draw, in order `(YZ, XZ, XY)`. Pass e.g. `(false, false, true)` to show only
  the XY slice.
- `colorrange` / `colormap`: pass through to `heatmap!`. Auto-default to
  sequential (`:viridis`, `(0, max)`) for `:mag` and diverging (`:RdBu`,
  `(-max, +max)`) for `:x/:y/:z`.
- `scale` (1.0): display scale factor (e.g. `1000` for m → mm). Field
  evaluation uses the original SI coordinates; only display is scaled.
- `slice_offset` (0.5): position of the slices within the bounding box, as a
  fraction ∈ [0, 1]. `0.5` → center (default).

Returns the last heatmap plot (useful as `Colorbar` source).
"""
function MagneticFieldSystems.plotFieldOverview!(ax3::Axis3, field;
                                                       bbox::Union{Nothing,BoundingBox}=nothing,
                                                       n::Int=21,
                                                       component::Symbol=:mag,
                                                       show_arrows::Bool=true,
                                                       show_geometry::Bool=true,
                                                       visible_slices::Tuple{Bool,Bool,Bool}=(true, true, true),
                                                       colorrange=nothing,
                                                       colormap=nothing,
                                                       scale=1.0,
                                                       slice_offset::Real=0.5,
                                                       kwargs...)
    # Determine evaluation bounding box
    bb = isnothing(bbox) ? BoundingBox(field) : bbox
    lo = minimum(bb)         # SVector{3,Float64}
    hi = maximum(bb)         # SVector{3,Float64}

    # Slice positions along each axis (offset fraction within the box)
    cx = lo[1] + slice_offset * (hi[1] - lo[1])
    cy = lo[2] + slice_offset * (hi[2] - lo[2])
    cz = lo[3] + slice_offset * (hi[3] - lo[3])

    # In-plane coordinate vectors for each of the three slices
    yz_u = collect(range(lo[2], hi[2]; length=n))   # y (YZ slice)
    yz_v = collect(range(lo[3], hi[3]; length=n))   # z
    xz_u = collect(range(lo[1], hi[1]; length=n))   # x (XZ slice)
    xz_v = collect(range(lo[3], hi[3]; length=n))   # z
    xy_u = collect(range(lo[1], hi[1]; length=n))   # x (XY slice)
    xy_v = collect(range(lo[2], hi[2]; length=n))   # y

    # Evaluate only the visible central slices via the 2D helper.
    B_yz = visible_slices[1] ? MagneticFieldSystems.evaluateField(field, yz_u, yz_v; plane=:x, offset=cx) : nothing
    B_xz = visible_slices[2] ? MagneticFieldSystems.evaluateField(field, xz_u, xz_v; plane=:y, offset=cy) : nothing
    B_xy = visible_slices[3] ? MagneticFieldSystems.evaluateField(field, xy_u, xy_v; plane=:z, offset=cz) : nothing

    # Scalar slices (nu × nv matrices) for visible slices only
    s_yz = visible_slices[1] ? _scalar_field_2d(B_yz, component) : nothing
    s_xz = visible_slices[2] ? _scalar_field_2d(B_xz, component) : nothing
    s_xy = visible_slices[3] ? _scalar_field_2d(B_xy, component) : nothing

    # Global magnitude for consistent color scaling across visible slices
    cmax = 0.0
    visible_slices[1] && (cmax = max(cmax, maximum(abs, s_yz)))
    visible_slices[2] && (cmax = max(cmax, maximum(abs, s_xz)))
    visible_slices[3] && (cmax = max(cmax, maximum(abs, s_xy)))
    if cmax == 0.0
        cmax = 1.0
    end
    if colormap === nothing
        colormap = component === :mag ? :viridis : :RdBu
    end
    if colorrange === nothing
        colorrange = component === :mag ? (0.0, cmax) : (-cmax, cmax)
    end

    # Display-scaled coordinate vectors and offsets
    yz_u_d = yz_u .* scale
    yz_v_d = yz_v .* scale
    xz_u_d = xz_u .* scale
    xz_v_d = xz_v .* scale
    xy_u_d = xy_u .* scale
    xy_v_d = xy_v .* scale
    cx_d = cx * scale
    cy_d = cy * scale
    cz_d = cz * scale

    # Draw the field generator geometry first (so slices/arrows overlay on top)
    if show_geometry
        plot!(ax3, field; scale=scale)
    end

    pc = nothing

    # YZ slice (normal = x) → Makie plane :yz, offset = cx
    if visible_slices[1]
        pc = heatmap!(ax3, yz_u_d, yz_v_d, s_yz; transformation=(:yz, cx_d),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end

    # XZ slice (normal = y) → Makie plane :xz, offset = cy
    if visible_slices[2]
        pc = heatmap!(ax3, xz_u_d, xz_v_d, s_xz; transformation=(:xz, cy_d),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end

    # XY slice (normal = z) → Makie plane :xy, offset = cz
    if visible_slices[3]
        pc = heatmap!(ax3, xy_u_d, xy_v_d, s_xy; transformation=(:xy, cz_d),
                      colorrange=colorrange, colormap=colormap, kwargs...)
    end

    # In-plane vector arrows on each slice
    if show_arrows
        stride = _auto_stride(n)
        idx = collect(1:stride:n)
        d = ((hi[1] - lo[1]) * scale) / max(1, n - 1)
        arr_len = Float32(0.8 * d)

        # Helper: build (pts, vecs) for one slice
        function _arrows_for_slice(B, plane, u_d, v_d, off_d)
            pts = Point3f[]
            dirs = Vec3f[]
            for j in idx, i in idx
                if plane === :yz
                    p = Point3f(Float32(off_d), Float32(u_d[i]), Float32(v_d[j]))
                elseif plane === :xz
                    p = Point3f(Float32(u_d[i]), Float32(off_d), Float32(v_d[j]))
                else  # :xy
                    p = Point3f(Float32(u_d[i]), Float32(v_d[j]), Float32(off_d))
                end
                push!(pts, p)
                push!(dirs, Vec3f(Float32(B[1, i, j]),
                                  Float32(B[2, i, j]),
                                  Float32(B[3, i, j])))
            end
            return pts, dirs
        end

        if visible_slices[1]
            pts_yz, dirs_yz = _arrows_for_slice(B_yz, :yz, yz_u_d, yz_v_d, cx_d)
            arrows3d!(ax3, pts_yz, dirs_yz; color=:white, normalize=true,
                      lengthscale=arr_len, visible=true)
        end

        if visible_slices[2]
            pts_xz, dirs_xz = _arrows_for_slice(B_xz, :xz, xz_u_d, xz_v_d, cy_d)
            arrows3d!(ax3, pts_xz, dirs_xz; color=:white, normalize=true,
                      lengthscale=arr_len, visible=true)
        end

        if visible_slices[3]
            pts_xy, dirs_xy = _arrows_for_slice(B_xy, :xy, xy_u_d, xy_v_d, cz_d)
            arrows3d!(ax3, pts_xy, dirs_xy; color=:white, normalize=true,
                      lengthscale=arr_len, visible=true)
        end
    end

    return pc
end
