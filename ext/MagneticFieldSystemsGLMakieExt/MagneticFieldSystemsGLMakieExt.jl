module MagneticFieldSystemsGLMakieExt

using MagneticFieldSystems, GLMakie

function MagneticFieldSystems.display_fig_in_new_window(fig::Figure; title="Viewer")
  GLMakie.activate!(;title)
  display(GLMakie.Screen(), fig)
end

function MagneticFieldSystems.close!(fig::Figure)
  if !isempty(fig.scene.current_screens)
    GLMakie.destroy!(fig.scene.current_screens[1])
  end
  return
end

function MagneticFieldSystems.changeWindowCloseCallback(window::GLMakie.GLFW.Window, callback)
  GLMakie.GLFW.SetWindowCloseCallback(window, callback)
end

function MagneticFieldSystems.setWindowIcon(fig::Figure, icon)
  GLMakie.GLFW.SetWindowIcon(
    fig.scene.current_screens[1].glscreen,
    reinterpret(NTuple{4, UInt8}, icon))
    @info "Set window icon for figure: $(fig.scene.current_screens[1].glscreen)"
  return
end

end