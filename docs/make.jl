using Documenter, DocumenterVitepress, Literate, MagneticFieldSystems

const REPO = "github.com/KnoppLab/MagneticFieldSystems.jl"
const SRC = joinpath(@__DIR__, "src")

for example in ("helmholtz", "fieldfreepoint", "decoupling", "halbach", "ironplate", "hiddenmagnet")
  Literate.markdown(joinpath(@__DIR__, "examples", "$example.jl"), joinpath(SRC, "generated"))
end

makedocs(;
  modules = [MagneticFieldSystems],
  sitename = "MagneticFieldSystems.jl",
  authors = "Tobias Knopp and contributors",
  repo = Documenter.Remotes.GitHub("KnoppLab", "MagneticFieldSystems.jl"),
  checkdocs = :none,
  format = DocumenterVitepress.MarkdownVitepress(; repo = REPO, devbranch = "main", devurl = "dev"),
  pages = [
    "Home" => "index.md",
    "Concepts" => "concepts.md",
    "Examples" => [
      "A uniform field from two loops" => "generated/helmholtz.md",
      "Steering a field-free point" => "generated/fieldfreepoint.md",
      "Two coils that do not see each other" => "generated/decoupling.md",
      "A strong field without current" => "generated/halbach.md",
      "A magnet on an iron plate" => "generated/ironplate.md",
      "Where is the magnet?" => "generated/hiddenmagnet.md",
    ],
    "Related software" => "related.md",
    "Reference" => "reference.md",
  ],
)

DocumenterVitepress.deploydocs(; repo = REPO, devbranch = "main", push_preview = true)
