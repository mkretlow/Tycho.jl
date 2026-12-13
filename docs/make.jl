# Build the manual:   julia --project=docs docs/make.jl
# (first time: julia --project=docs -e 'using Pkg; Pkg.instantiate()')
# The examples are not run here: their pages show the stored output of the last run
# (examples/output/<name>/output.txt); the figures are copied to docs/src/assets/figures/<name>/.
# Run an example with `julia --project=examples examples/<name>.jl` to refresh its output.
using Documenter, DocumenterCitations, Tycho

const ROOT = dirname(@__DIR__)
for name in readdir(joinpath(ROOT, "examples", "output"))
    src = joinpath(ROOT, "examples", "output", name)
    isdir(src) || continue
    dst = mkpath(joinpath(@__DIR__, "src", "assets", "figures", name))
    for f in readdir(src)
        endswith(f, ".png") && cp(joinpath(src, f), joinpath(dst, f); force=true)
    end
end
example_output(name) = read(joinpath(ROOT, "examples", "output", name, "output.txt"), String)
example_source(name) = read(joinpath(ROOT, "examples", name * ".jl"), String)

# example pages: template docs/src/examples/<name>.md.in with the placeholders {{OUTPUT}}, {{SOURCE}}
for f in readdir(joinpath(@__DIR__, "src", "examples"))
    endswith(f, ".md.in") || continue
    name = replace(f, ".md.in" => "")
    txt = read(joinpath(@__DIR__, "src", "examples", f), String)
    txt = replace(txt, "{{OUTPUT}}" => example_output(name), "{{SOURCE}}" => example_source(name))
    write(joinpath(@__DIR__, "src", "examples", name * ".md"), txt)
end

const BIB = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:authoryear)

makedocs(; sitename="Tycho.jl", modules=[Tycho], authors="Mike Kretlow",
         format=Documenter.HTML(; prettyurls=get(ENV, "CI", "false") == "true", edit_link="main", size_threshold=nothing,
                                 assets=["assets/citations.css"]),
         pages=["Home" => "index.md",
                "Gaia catalogue and epochs" => "catalogue.md",
                "Measuring positions" => "measurement.md",
                "Matching to Gaia" => "matching.md",
                "Plate reduction" => "plate.md",
                "Timing" => "timing.md",
                "ADES output" => "ades.md",
                "Blind solving" => "blind.md",
                "Examples" => ["Synthetic frame, end to end" => "examples/synthetic_frame.md"],
                "Validation on real data" => "validation.md",
                "API" => "api.md",
                "References" => "references.md"],
         plugins=[BIB], checkdocs=:exports, warnonly=[:missing_docs])

deploydocs(; repo="github.com/mkretlow/Tycho.jl.git", devbranch="main", push_preview=false)
