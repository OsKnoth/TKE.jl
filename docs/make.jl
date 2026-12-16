using Documenter
using TKE

makedocs(;
    sitename = "TKE.jl",
    repo = Remotes.GitHub("OsKnoth", "TKE.jl"),
    modules = [TKE],
    format = Documenter.HTML(; prettyurls = get(ENV, "CI", nothing) == "true",
                             mathengine = Documenter.MathJax3(), size_threshold = 400_000),
    pages = ["Home" => "index.md",
             "Model and energetics" => "theory.md",
             "GABLS1 results" => "gabls1.md",
             "Compressible and moist z column" => "zcolumn.md",
             "Outlook" => "proposals.md",
             "API" => "api.md"],
    warnonly = [:missing_docs],
)

get(ENV, "CI", nothing) == "true" && deploydocs(; repo = "github.com/OsKnoth/TKE.jl.git", devbranch = "main")
