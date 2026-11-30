# ADES output for Tycho.jl through ADES.jl (loaded with `using ADES`).
module TychoADESExt

using Tycho
using ADES

_context(ctx::ADES.ObsContext) = ctx
function _context(ctx)
    secs = ADES.ContextSection[]
    for (name, entries) in ctx
        if entries isa AbstractString
            push!(secs, ADES.ContextSection(String(name), entries))
        else
            push!(secs, ADES.ContextSection(String(name), [String(k) => String(v) for (k, v) in entries]))
        end
    end
    ADES.ObsContext(secs)
end

function Tycho.ades_data(records::AbstractVector{Tycho.AstrometryRecord}; context)
    obs = [ADES.Observation(:optical, Dict{Symbol,String}(r.fields)) for r in records]
    ADES.ADESData(_context(context), obs)
end

function Tycho.write_astrometry(path::AbstractString, records::AbstractVector{Tycho.AstrometryRecord};
                                context, format::Symbol=:auto, validate::Bool=true)
    fmt = format
    if fmt === :auto
        ext = lowercase(splitext(path)[2])
        fmt = ext == ".psv" ? :psv : ext == ".xml" ? :xml : ext in (".obs", ".mpc", ".txt") ? :mpc80 :
              throw(ArgumentError("cannot infer the format from \"$ext\"; give format=:psv, :xml or :mpc80"))
    end
    data = Tycho.ades_data(records; context)
    problems = validate ? ADES.validate(data) : String[]
    isempty(problems) || @warn "ADES validation: $(length(problems)) problem(s)" problems
    if fmt === :psv
        ADES.write_psv(path, data)
    elseif fmt === :xml
        ADES.write_xml(path, data)
    elseif fmt === :mpc80
        ADES.write_mpc80(path, data)
    else
        throw(ArgumentError("unknown format $fmt (use :psv, :xml or :mpc80)"))
    end
    problems
end

__init__() = (Tycho._ADES_EXT[] = true)

end
