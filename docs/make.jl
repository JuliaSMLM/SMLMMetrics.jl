using SMLMMetrics, Documenter

makedocs(;
    modules = [SMLMMetrics],
    checkdocs = :public,
    # The QA test group runs docstring examples.
    doctest = false,
    build = get(ENV, "SMLMMETRICS_DOCS_BUILD", "build"),
    sitename = "SMLMMetrics.jl",
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaSMLM.github.io/SMLMMetrics.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "API" => "api.md",
    ],
)

if get(ENV, "GITHUB_ACTIONS", "false") == "true"
    deploydocs(; repo = "github.com/JuliaSMLM/SMLMMetrics.jl", devbranch = "main")
end
