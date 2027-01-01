

# Redesigned MagneticFieldViewer for MagneticFieldSystems

function MagneticFieldSystems.viewer(system::MagneticFieldSystem;   
                                          gridSize = (41, 41, 41), 
                                          gridFov = Tuple(system.bbox.sideLengths), 
                                          gridCenter = Tuple(system.bbox.center),
                                          btnShow = (true, true, true))

  fig = Figure(size=(1400, 850), figure_padding=(10, 15, 10, 10), backgroundcolor=:gray96)

  # Limits & 3D Axis
  bbox = system.bbox
  bbmin = minimum(bbox)
  bbmax = maximum(bbox)
  limits = (bbmin[1], bbmax[1], bbmin[2], bbmax[2], bbmin[3], bbmax[3])

  # Main Layout: Compact Left Sidebar | Main 3D Viewport
  mainLayout = GridLayout(fig[1, 1])
  colsize!(mainLayout, 1, Fixed(340))
  colgap!(mainLayout, 15)

  sidebarLayout = GridLayout(mainLayout[1, 1], alignmode=Inside())
  viewLayout = GridLayout(mainLayout[1, 2])

  ax = Axis3(viewLayout[1, 1], xlabel="x / m", ylabel="y / m", zlabel="z / m", limits=limits, aspect=:data)
  cb = Colorbar(viewLayout[1, 2], limits=(0.0, 1.0), label="|B| / T", width=18)
  islider = IntervalSlider(viewLayout[1, 3], range=range(0.0, 1.0, length=200), startvalues=(0.0, 1.0), horizontal=false, width=16)

  colgap!(viewLayout, 8)
  colsize!(viewLayout, 2, Fixed(18))
  colsize!(viewLayout, 3, Fixed(16))

  # Initial Coil & Geometry Plot
  plot!(ax, system.generators)

  # Extract coil objects for inductance analysis & channel presence
  coil_list = AbstractCoil[f for f in system.generators.fields if f isa AbstractCoil]
  has_channels = length(system.source) > 0 && !all(isempty, system.source.connectedCoils)

  # Colors for Sidebar Panels
  α_bg = 0.08
  α_fg = 0.35
  c_base1 = plotcolors(1)
  c_base2 = plotcolors(2)
  c_base3 = plotcolors(3)
  c_base4 = plotcolors(4)
  c_base5 = plotcolors(5)

  bg1 = c_base1 * α_bg + (1 - α_bg) * colorant"white"
  fg1 = c_base1 * α_fg + (1 - α_fg) * colorant"white"
  bg2 = c_base2 * α_bg + (1 - α_bg) * colorant"white"
  fg2 = c_base2 * α_fg + (1 - α_fg) * colorant"white"
  bg3 = c_base3 * α_bg + (1 - α_bg) * colorant"white"
  fg3 = c_base3 * α_fg + (1 - α_fg) * colorant"white"
  bg4 = c_base4 * α_bg + (1 - α_bg) * colorant"white"
  fg4 = c_base4 * α_fg + (1 - α_fg) * colorant"white"
  bg5 = c_base5 * α_bg + (1 - α_bg) * colorant"white"
  fg5 = c_base5 * α_fg + (1 - α_fg) * colorant"white"

  # ==========================================================
  # PANEL 1: Grid & Calculation (Top)
  # ==========================================================
  sidebar_row = 1
  Box(sidebarLayout[sidebar_row, 1], cornerradius=8, color=bg1, strokecolor=fg1, strokewidth=1.5)
  gridCalc = GridLayout(sidebarLayout[sidebar_row, 1], alignmode=Outside(8))

  Label(gridCalc[1, 1:2], "1. Grid & FOV Settings", font=:bold, halign=:left)

  tbGridSize = Textbox(fig, stored_string=join(gridSize, " x "), validator=r"^\s*\d+\s*x\s*\d+\s*x\s*\d+\s*$", placeholder="Nx x Ny x Nz")
  tbGridFov = Textbox(fig, stored_string=join(round.(gridFov, sigdigits=4), " x "), validator=r"^\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*x\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*x\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*$", placeholder="Lx x Ly x Lz (m)")
  tbGridCenter = Textbox(fig, stored_string=join(round.(gridCenter, sigdigits=4), " x "), validator=r"^\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*x\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*x\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?\s*$", placeholder="x0 x y0 x z0 (m)")

  gridCalc[2, 1] = Label(fig, "Grid Size:", halign=:left)
  gridCalc[2, 2] = tbGridSize
  gridCalc[3, 1] = Label(fig, "FOV (m):", halign=:left)
  gridCalc[3, 2] = tbGridFov
  gridCalc[4, 1] = Label(fig, "Center (m):", halign=:left)
  gridCalc[4, 2] = tbGridCenter

  btnCalc_label = has_channels ? "Calculate Field Sensitivities" : "Calculate Field"
  btnCalc = Button(fig, label=btnCalc_label, buttoncolor=plotcolors(1), labelcolor=:white)
  gridCalc[5, 1:2] = btnCalc

  # Progress indicator Label under Calculate Button
  progress_field = Observable(0.0)
  lblProgress1 = Label(gridCalc[6, 1:2], "Ready", fontsize=11, color=plotcolors(1), halign=:center)
  on(progress_field) do val
    if val > 0.0 && val < 1.0
      lblProgress1.text[] = "Progress: $(round(Int, val*100)) %"
    elseif val >= 1.0
      lblProgress1.text[] = "Completed (100 %)"
    else
      lblProgress1.text[] = "Ready"
    end
  end

  if !has_channels
    lblStats = Label(fig, "Field: Not calculated yet", halign=:left, fontsize=11)
    gridCalc[7, 1:2] = lblStats
  end

  rowgap!(gridCalc, 4)

  # ==========================================================
  # PANEL 2: Currents (Instant Real-time Update) - only if channels exist
  # ==========================================================
  tbCurrents = nothing
  if has_channels
    sidebar_row += 1
    Box(sidebarLayout[sidebar_row, 1], cornerradius=8, color=bg2, strokecolor=fg2, strokewidth=1.5)
    gridCurrents = GridLayout(sidebarLayout[sidebar_row, 1], alignmode=Outside(8))

    Label(gridCurrents[1, 1:2], "2. Channel Currents (A)", font=:bold, halign=:left)
    tbCurrents = Textbox(fig, stored_string=join(round.(system.source.currents, sigdigits=4), ", "),
                         validator=r"^\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?(\s*,\s*[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?)*\s*$")
    gridCurrents[2, 1] = Label(fig, "Currents:", halign=:left)
    gridCurrents[2, 2] = tbCurrents

    lblStats = Label(fig, "Field: Not calculated yet", halign=:left, fontsize=11)
    gridCurrents[3, 1:2] = lblStats
    rowgap!(gridCurrents, 4)
  end

  # ==========================================================
  # PANEL 3: Viewing Options
  # ==========================================================
  sidebar_row += 1
  Box(sidebarLayout[sidebar_row, 1], cornerradius=8, color=bg3, strokecolor=fg3, strokewidth=1.5)
  gridViewOpt = GridLayout(sidebarLayout[sidebar_row, 1], alignmode=Outside(8))

  Label(gridViewOpt[1, 1:2], "$(sidebar_row). Viewing Options", font=:bold, halign=:left)

  menuComponent = Menu(fig, options=["|B| (Magnitude)", "Bx", "By", "Bz"], default="|B| (Magnitude)", width=130)#, tellwidth=false)
  togVectors = Toggle(fig, active=false, halign=:right)

  gridViewOpt[2, 1] = Label(fig, "Component:", halign=:left)
  gridViewOpt[2, 2] = menuComponent
  gridViewOpt[3, 1] = Label(fig, "Show Vectors:", halign=:left)
  gridViewOpt[3, 2] = togVectors

  rowgap!(gridViewOpt, 4)

  # ==========================================================
  # PANEL 4: Reactive Slices & Visualization
  # ==========================================================
  sidebar_row += 1
  Box(sidebarLayout[sidebar_row, 1], cornerradius=8, color=bg4, strokecolor=fg4, strokewidth=1.5)
  gridSlices = GridLayout(sidebarLayout[sidebar_row, 1], alignmode=Outside(8))

  Label(gridSlices[1, 1:2], "$(sidebar_row). Slice Explorer", font=:bold, halign=:left)

  togX = Toggle(fig, active=btnShow[1], halign=:right)
  togY = Toggle(fig, active=btnShow[2], halign=:right)
  togZ = Toggle(fig, active=btnShow[3], halign=:right)

  sliderX = Slider(fig, range=1:gridSize[1], startvalue=max(1, gridSize[1] ÷ 2), width=200)
  sliderY = Slider(fig, range=1:gridSize[2], startvalue=max(1, gridSize[2] ÷ 2), width=200)
  sliderZ = Slider(fig, range=1:gridSize[3], startvalue=max(1, gridSize[3] ÷ 2), width=200)

  gridSlices[2, 1] = Label(fig, "Slice X (YZ)", halign=:left)
  gridSlices[2, 2] = togX
  gridSlices[3, 1:2] = sliderX

  gridSlices[4, 1] = Label(fig, "Slice Y (XZ)", halign=:left)
  gridSlices[4, 2] = togY
  gridSlices[5, 1:2] = sliderY

  gridSlices[6, 1] = Label(fig, "Slice Z (XY)", halign=:left)
  gridSlices[6, 2] = togZ
  gridSlices[7, 1:2] = sliderZ

  rowgap!(gridSlices, 4)

  # ==========================================================
  # PANEL 5: Inductance & Coupling Matrix (only if coils exist)
  # ==========================================================
  if !isempty(coil_list)
    sidebar_row += 1
    Box(sidebarLayout[sidebar_row, 1], cornerradius=8, color=bg5, strokecolor=fg5, strokewidth=1.5)
    gridInduct = GridLayout(sidebarLayout[sidebar_row, 1], alignmode=Outside(8))

    Label(gridInduct[1, 1:2], "$(sidebar_row). Inductance & Coupling Matrix", font=:bold, halign=:left)

    btnInduct = Button(fig, label="Compute Inductances (L & M)", buttoncolor=plotcolors(5), labelcolor=:white)
    gridInduct[2, 1:2] = btnInduct

    progress_induct = Observable(0.0)
    lblProgress2 = Label(gridInduct[3, 1:2], "Ready", fontsize=11, color=plotcolors(5), halign=:center)
    on(progress_induct) do val
      if val > 0.0 && val < 1.0
        lblProgress2.text[] = "Progress: $(round(Int, val*100)) %"
      elseif val >= 1.0
        lblProgress2.text[] = "Completed (100 %)"
      else
        lblProgress2.text[] = "Ready"
      end
    end

    lblInductResult = Label(fig, "Inductances: Not computed yet", halign=:left, fontsize=10)
    gridInduct[4, 1:2] = lblInductResult
    rowgap!(gridInduct, 4)
  end

  rowgap!(sidebarLayout, 8)

  # ==========================================================
  # State & Observables
  # ==========================================================
  is_calculating = Observable(false)
  is_calculating_induct = Observable(false)
  current_sensitivities = Ref{Union{Nothing, Array{Float64, 5}}}(nothing)
  
  # Grid range observables
  gx_obs = Observable(range(-0.05, 0.05, length=gridSize[1]))
  gy_obs = Observable(range(-0.05, 0.05, length=gridSize[2]))
  gz_obs = Observable(range(-0.05, 0.05, length=gridSize[3]))

  # 3D Field Observables: full vector field (3, nx, ny, nz) and scalar display field (nx, ny, nz)
  field_B_obs = Observable(zeros(Float64, 3, gridSize[1], gridSize[2], gridSize[3]))
  field_scalar_obs = Observable(zeros(Float64, gridSize[1], gridSize[2], gridSize[3]))

  # Function to recalculate scalar display field from 3D vector field based on selected component
  function update_scalar_display_field()
    B = field_B_obs[]
    nx, ny, nz = size(B, 2), size(B, 3), size(B, 4)
    sel = menuComponent.selection[]
    scalar = zeros(Float64, nx, ny, nz)

    if sel == "Bx"
      @inbounds for iz in 1:nz, iy in 1:ny, ix in 1:nx
        scalar[ix, iy, iz] = B[1, ix, iy, iz]
      end
      cb.label[] = "Bx / T"
    elseif sel == "By"
      @inbounds for iz in 1:nz, iy in 1:ny, ix in 1:nx
        scalar[ix, iy, iz] = B[2, ix, iy, iz]
      end
      cb.label[] = "By / T"
    elseif sel == "Bz"
      @inbounds for iz in 1:nz, iy in 1:ny, ix in 1:nx
        scalar[ix, iy, iz] = B[3, ix, iy, iz]
      end
      cb.label[] = "Bz / T"
    else # "|B| (Magnitude)"
      @inbounds for iz in 1:nz, iy in 1:ny, ix in 1:nx
        scalar[ix, iy, iz] = sqrt(B[1, ix, iy, iz]^2 + B[2, ix, iy, iz]^2 + B[3, ix, iy, iz]^2)
      end
      cb.label[] = "|B| / T"
    end

    field_scalar_obs[] = scalar

    s_min = minimum(scalar)
    s_max = maximum(scalar)
    if s_min ≈ s_max
      s_min = s_min - 1e-6
      s_max = s_max + 1e-6
    end
    islider.range[] = range(s_min, s_max, length=200)
    islider.interval[] = (s_min, s_max)
  end

  on(menuComponent.selection) do _
    update_scalar_display_field()
  end

  # Lifted 2D slice matrices for heatmap (Makie heatmap expects (length(u), length(v)) matrix)
  slice_yz_data = @lift begin
    ix = clamp($(sliderX.value), 1, size($field_scalar_obs, 1))
    $field_scalar_obs[ix, :, :]
  end

  slice_xz_data = @lift begin
    iy = clamp($(sliderY.value), 1, size($field_scalar_obs, 2))
    $field_scalar_obs[:, iy, :]
  end

  slice_xy_data = @lift begin
    iz = clamp($(sliderZ.value), 1, size($field_scalar_obs, 3))
    $field_scalar_obs[:, :, iz]
  end

  # Positions for the heatmaps
  pos_x_val = @lift $(gx_obs)[clamp($(sliderX.value), 1, length($(gx_obs)))]
  pos_y_val = @lift $(gy_obs)[clamp($(sliderY.value), 1, length($(gy_obs)))]
  pos_z_val = @lift $(gz_obs)[clamp($(sliderZ.value), 1, length($(gz_obs)))]

  colorrange_obs = Observable((0.0, 1.0))

  # Heatmap slice plots (initially at start positions)
  hm_yz = heatmap!(ax, gy_obs, gz_obs, slice_yz_data; transformation=(:yz, pos_x_val[]), 
                   colorrange=colorrange_obs, visible=togX.active)
  hm_xz = heatmap!(ax, gx_obs, gz_obs, slice_xz_data; transformation=(:xz, pos_y_val[]), 
                   colorrange=colorrange_obs, visible=togY.active)
  hm_xy = heatmap!(ax, gx_obs, gy_obs, slice_xy_data; transformation=(:xy, pos_z_val[]), 
                   colorrange=colorrange_obs, visible=togZ.active)

  # Lifted points and vector directions for 3D vector arrows on slices
  pts_yz_vec = Observable(Point3f[Point3f(0,0,0)])
  vecs_yz_vec = Observable(Vec3f[Vec3f(0,0,1)])
  pts_xz_vec = Observable(Point3f[Point3f(0,0,0)])
  vecs_xz_vec = Observable(Vec3f[Vec3f(0,0,1)])
  pts_xy_vec = Observable(Point3f[Point3f(0,0,0)])
  vecs_xy_vec = Observable(Vec3f[Vec3f(0,0,1)])

  function update_vector_arrows()
    B = field_B_obs[]
    gx, gy, gz = gx_obs[], gy_obs[], gz_obs[]
    nx, ny, nz = length(gx), length(gy), length(gz)
    (size(B, 2) != nx || size(B, 3) != ny || size(B, 4) != nz) && return

    ix = clamp(sliderX.value[], 1, nx)
    iy = clamp(sliderY.value[], 1, ny)
    iz = clamp(sliderZ.value[], 1, nz)

    vx = gx[ix]
    vy = gy[iy]
    vz = gz[iz]

    # In Makie comprehension [f(y, z) for y in gy, z in gz][:],
    # the 1st dimension (rows) is y (1:ny) and 2nd dimension (cols) is z (1:nz).
    # Linear indexing iterates column-by-column: z varies slowly (outer), y varies quickly (inner).
    # We must match this exact flattening order for B:
    pts_yz_vec[] = Point3f[Point3f(vx, y, z) for y in gy, z in gz][:]
    vecs_yz_vec[] = Vec3f[Vec3f(B[1, ix, j, k], B[2, ix, j, k], B[3, ix, j, k]) for j in 1:ny, k in 1:nz][:]

    pts_xz_vec[] = Point3f[Point3f(x, vy, z) for x in gx, z in gz][:]
    vecs_xz_vec[] = Vec3f[Vec3f(B[1, i, iy, k], B[2, i, iy, k], B[3, i, iy, k]) for i in 1:nx, k in 1:nz][:]

    pts_xy_vec[] = Point3f[Point3f(x, y, vz) for x in gx, y in gy][:]
    vecs_xy_vec[] = Vec3f[Vec3f(B[1, i, j, iz], B[2, i, j, iz], B[3, i, j, iz]) for i in 1:nx, j in 1:ny][:]
  end

  update_vector_arrows()

  onany(sliderX.value, sliderY.value, sliderZ.value) do _...
    update_vector_arrows()
  end

  vec_len_scale = @lift begin
    dx = length($(gx_obs)) > 1 ? step($(gx_obs)) : 0.01
    dy = length($(gy_obs)) > 1 ? step($(gy_obs)) : 0.01
    dz = length($(gz_obs)) > 1 ? step($(gz_obs)) : 0.01
    Float32(0.8 * min(dx, dy, dz))
  end

  vis_yz_vec = @lift $(togX.active) && $(togVectors.active)
  vis_xz_vec = @lift $(togY.active) && $(togVectors.active)
  vis_xy_vec = @lift $(togZ.active) && $(togVectors.active)

  arr_yz = arrows3d!(ax, pts_yz_vec, vecs_yz_vec, color=:white, normalize=true, lengthscale=vec_len_scale, visible=vis_yz_vec)
  arr_xz = arrows3d!(ax, pts_xz_vec, vecs_xz_vec, color=:white, normalize=true, lengthscale=vec_len_scale, visible=vis_xz_vec)
  arr_xy = arrows3d!(ax, pts_xy_vec, vecs_xy_vec, color=:white, normalize=true, lengthscale=vec_len_scale, visible=vis_xy_vec)

  # Re-apply slice plane offset when slider moves
  on(pos_x_val) do vx
    Makie.transform!(hm_yz, (:yz, vx))
  end
  on(pos_y_val) do vy
    Makie.transform!(hm_xz, (:xz, vy))
  end
  on(pos_z_val) do vz
    Makie.transform!(hm_xy, (:xy, vz))
  end

  # Sync IntervalSlider and Colorbar
  on(islider.interval) do (vmin, vmax)
    colorrange_obs[] = (vmin, vmax)
    cb.limits = (vmin, vmax)
  end

  # Function to instantly recompute 3D field from cached sensitivities and currents
  function update_field_from_currents(xr=nothing, yr=nothing, zr=nothing)
    sens = current_sensitivities[]
    isnothing(sens) && return

    currents_vec = try
      parse.(Float64, split(tbCurrents.stored_string[], ","))
    catch
      return
    end

    if length(currents_vec) != length(system.source.currents)
      lblStats.text = "Current count mismatch (expected $(length(system.source.currents)))"
      return
    end

    system.source.currents .= currents_vec
    nx, ny, nz = size(sens, 3), size(sens, 4), size(sens, 5)
    B = Array{Float64, 4}(undef, 3, nx, ny, nz)
    evaluateFieldFromSensitivities!(B, sens, currents_vec)

    B_norm = zeros(Float64, nx, ny, nz)
    @inbounds for iz in 1:nz, iy in 1:ny, ix in 1:nx
      B_norm[ix, iy, iz] = sqrt(B[1, ix, iy, iz]^2 + B[2, ix, iy, iz]^2 + B[3, ix, iy, iz]^2)
    end

    b_max = maximum(B_norm)
    b_min = minimum(B_norm)
    inhom = b_max > 0 ? (b_max - b_min) / b_max * 100 : 0.0

    field_B_obs[] = B
    update_scalar_display_field()

    if !isnothing(xr) && !isnothing(yr) && !isnothing(zr)
      gx_obs[] = xr
      gy_obs[] = yr
      gz_obs[] = zr
    end

    update_vector_arrows()
    lblStats.text[] = "Max |B|: $(round(b_max, sigdigits=4)) T | Inhom: $(round(inhom, digits=2)) %"
  end

  # Instant reaction on current string change
  if has_channels && !isnothing(tbCurrents)
    on(tbCurrents.stored_string) do _
      update_field_from_currents()
    end
  end

  # ==========================================================
  # ASYNC CALCULATION TRIGGER: FIELD SENSITIVITIES
  # ==========================================================
  on(btnCalc.clicks) do _
    if is_calculating[]
      return
    end

    # Parse parameters
    gs = parse.(Int, split(tbGridSize.stored_string[], "x"))
    gf = parse.(Float64, split(tbGridFov.stored_string[], "x"))
    gc = parse.(Float64, split(tbGridCenter.stored_string[], "x"))

    Δ = gf ./ max.(gs .- 1, 1)
    Δ[isinf.(Δ) .|| isnan.(Δ)] .= 0.0
    minFov = gc .- gf ./ 2 .+ Δ ./ 2
    maxFov = gc .+ gf ./ 2 .- Δ ./ 2

    x_range = range(minFov[1], maxFov[1], length=gs[1])
    y_range = range(minFov[2], maxFov[2], length=gs[2])
    z_range = range(minFov[3], maxFov[3], length=gs[3])

    sliderX.range[] = 1:gs[1]
    sliderY.range[] = 1:gs[2]
    sliderZ.range[] = 1:gs[3]

    is_calculating[] = true
    progress_field[] = 0.0
    btnCalc.label = "Calculating..."
    btnCalc.buttoncolor = :orange

    Threads.@spawn begin
      try
        has_channels = length(system.source) > 0 && !all(isempty, system.source.connectedCoils)

        if has_channels
          sens = evaluateSensitivities(system.source, x_range, y_range, z_range; 
                                       progress_callback = (p -> progress_field[] = p))
          current_sensitivities[] = sens

          update_field_from_currents(x_range, y_range, z_range)
        else
          # Direct 3D field evaluation for permanent magnets / iron cuboids
          B = Array{Float64, 4}(undef, 3, gs[1], gs[2], gs[3])
          evaluateField!(B, system.generators, x_range, y_range, z_range; 
                         progress_callback = (p -> progress_field[] = p))

          B_norm = zeros(Float64, gs[1], gs[2], gs[3])
          @inbounds for iz in 1:gs[3], iy in 1:gs[2], ix in 1:gs[1]
            B_norm[ix, iy, iz] = sqrt(B[1, ix, iy, iz]^2 + B[2, ix, iy, iz]^2 + B[3, ix, iy, iz]^2)
          end

          b_max = maximum(B_norm)
          b_min = minimum(B_norm)
          inhom = b_max > 0 ? (b_max - b_min) / b_max * 100 : 0.0

          field_B_obs[] = B
          update_scalar_display_field()
          gx_obs[] = x_range
          gy_obs[] = y_range
          gz_obs[] = z_range
          update_vector_arrows()
          lblStats.text[] = "Max |B|: $(round(b_max, sigdigits=4)) T | Inhom: $(round(inhom, digits=2)) %"
        end
        progress_field[] = 1.0
      catch e
        @error "Error evaluating sensitivities/field" exception=e
      finally
        is_calculating[] = false
        btnCalc.label = btnCalc_label
        btnCalc.buttoncolor = plotcolors(1)
      end
    end
  end

  # ==========================================================
  # ASYNC CALCULATION TRIGGER: INDUCTANCE & COUPLING MATRIX (only if coils exist)
  # ==========================================================
  if !isempty(coil_list) && @isdefined(btnInduct)
    on(btnInduct.clicks) do _
      if is_calculating_induct[]
        return
      end

      is_calculating_induct[] = true
      progress_induct[] = 0.0
      btnInduct.label = "Computing Inductances..."
      btnInduct.buttoncolor = :orange

      Threads.@spawn begin
        try
          M = evaluateInductanceMatrix(coil_list; progress_callback = (p -> progress_induct[] = p))
          progress_induct[] = 1.0

          # Clean structured display (Monospace Table)
          N = length(coil_list)
          lines = String[]
          push!(lines, "Self-Inductances (L):")
          for i in 1:N
            L_val = M[i, i]
            str = L_val >= 1e-3 ? @sprintf("%.3f mH", L_val*1e3) : @sprintf("%.3f µH", L_val*1e6)
            push!(lines, "  L$i = $str")
          end

          if N > 1
            push!(lines, "\nCoupling Matrix (k_ij):")
            header = "      " * join([@sprintf("%6s", "C$j") for j in 1:N], "")
            push!(lines, header)
            for i in 1:N
              row_str = @sprintf("C%-2d:  ", i)
              for j in 1:N
                if i == j
                  row_str *= "  1.00"
                else
                  k_val = M[i, j] / sqrt(max(M[i, i] * M[j, j], 1e-18))
                  if abs(k_val) < 1e-3
                    row_str *= "     0"
                  else
                    row_str *= @sprintf("%6.2f", k_val)
                  end
                end
              end
              push!(lines, row_str)
            end
          end

          lblInductResult.text[] = join(lines, "\n")
          @info "Inductance Matrix M (H):" M
        catch e
          @error "Error computing inductances" exception=e
          lblInductResult.text[] = "Error computing inductances (see log)"
        finally
          is_calculating_induct[] = false
          btnInduct.label = "Compute Inductances (L & M)"
          btnInduct.buttoncolor = plotcolors(4)
        end
      end
    end
  end

  # Display
  if isdefined(Main, :GLMakie)
    display_fig_in_new_window(fig; title="Magnetic Field Viewer")
  else
    display(fig)
  end

  return fig
end
