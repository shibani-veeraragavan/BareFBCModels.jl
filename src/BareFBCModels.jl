"""
    BareFBCModels

A minimal, flat-vector model type for AbstractFBCModels.jl.

    using AbstractFBCModels, BareFBCModels, MAT
    m = AbstractFBCModels.load(BareModel, "humanGEM.mat")

or  similarly,

    using AbstractFBCModels, BareFBCModels, JSON3
    m = AbstractFBCModels.load(BareModel, "reconX.json")
"""
module BareFBCModels

import AbstractFBCModels as AB
using SparseArrays

export BareModel

"""
    BareModel

Flat model: parallel vectors indexed by reaction/metabolite position, plus a
sparse stoichiometric matrix (metabolites × reactions). Field names mirror the
AbstractFBCModels accessor names.
"""
Base.@kwdef struct BareModel <: AB.AbstractFBCModel
    reactions::Vector{String}
    metabolites::Vector{String}
    genes::Vector{String}
    stoichiometry::SparseMatrixCSC{Float64,Int}
    bounds::Tuple{Vector{Float64},Vector{Float64}}
    objective::SparseVector{Float64,Int}
    reaction_gene_association::Vector{String} = fill("", length(reactions))  # raw rules, e.g. "(A and B) or C"
    reaction_gene_association_dnf::Union{Nothing,Vector{Vector{Vector{String}}}} = nothing  # optional precomputed
    reaction_names::Vector{String} = fill("", length(reactions))
    reaction_subsystems::Vector{Vector{String}} = [String[] for _ in reactions]
    metabolite_names::Vector{String} = fill("", length(metabolites))
    reaction_index::Dict{String,Int} = Dict(r => i for (i, r) in enumerate(reactions))
    metabolite_index::Dict{String,Int} = Dict(x => i for (i, x) in enumerate(metabolites))
end

function Base.show(io::IO, ::MIME"text/plain", m::BareModel)
    print(io, "BareModel with ", length(m.reactions), " reactions, ",
          length(m.metabolites), " metabolites, ", length(m.genes), " genes.")
end

# ---------------------------------------------------------------------------
# AbstractFBCModels accessors
# ---------------------------------------------------------------------------

AB.reactions(m::BareModel) = m.reactions
AB.metabolites(m::BareModel) = m.metabolites
AB.genes(m::BareModel) = m.genes
AB.stoichiometry(m::BareModel) = m.stoichiometry
AB.bounds(m::BareModel) = m.bounds
AB.objective(m::BareModel) = m.objective

function AB.reaction_gene_association_dnf(m::BareModel, rid::String)
    i = get(m.reaction_index, rid, nothing)
    isnothing(i) && return nothing
    dnf = if isnothing(m.reaction_gene_association_dnf)
        parse_gpr(m.reaction_gene_association[i])   # computed on demand
    else
        m.reaction_gene_association_dnf[i]
    end
    isempty(dnf) ? nothing : dnf
end

AB.reaction_gene_products_available(m::BareModel, rid::String, available::Function) =
    AB.reaction_gene_products_available_from_dnf(m, rid, available)

# replaces the BareModels-only reaction_subsystem function
function AB.reaction_subsystem(m::BareModel, rid::String)
    m.reaction_subsystems[m.reaction_index[rid]]   # KeyError for unknown IDs, like CanonicalModel
end

function AB.reaction_stoichiometry(m::BareModel, rid::String)
    i = get(m.reaction_index, rid, nothing)
    isnothing(i) && return nothing
    js, vs = findnz(m.stoichiometry[:, i])
    Dict(m.metabolites[j] => v for (j, v) in zip(js, vs))
end

function AB.reaction_name(m::BareModel, rid::String)
    i = get(m.reaction_index, rid, nothing)
    (isnothing(i) || isempty(m.reaction_names[i])) ? nothing : m.reaction_names[i]
end

function AB.metabolite_name(m::BareModel, mid::String)
    i = get(m.metabolite_index, mid, nothing)
    (isnothing(i) || isempty(m.metabolite_names[i])) ? nothing : m.metabolite_names[i]
end

function AB.reaction_gene_products_available(m::BareModel, rid::String, available::Function)
    dnf = AB.reaction_gene_association_dnf(m, rid)
    isnothing(dnf) && return nothing          # no association recorded (or unknown reaction)
    any(clause -> all(available, clause), dnf)
end

# ---------------------------------------------------------------------------
# GPR parsing
# ---------------------------------------------------------------------------

const _AND = ("and", "&", "&&")
const _OR = ("or", "|", "||")
_isand(t::AbstractString) = lowercase(t) in _AND
_isor(t::AbstractString) = lowercase(t) in _OR

function _parse_or(toks, pos)
    dnf = _parse_and(toks, pos)
    while pos[] <= length(toks) && _isor(toks[pos[]])
        pos[] += 1
        append!(dnf, _parse_and(toks, pos))
    end
    dnf
end

function _parse_and(toks, pos)
    dnf = _parse_atom(toks, pos)
    while pos[] <= length(toks) && _isand(toks[pos[]])
        pos[] += 1
        rhs = _parse_atom(toks, pos)
        dnf = Vector{String}[vcat(a, b) for a in dnf for b in rhs]
    end
    dnf
end

function _parse_atom(toks, pos)
    pos[] <= length(toks) || error("Unexpected end of GPR expression")
    t = toks[pos[]]
    if t == "("
        pos[] += 1
        dnf = _parse_or(toks, pos)
        (pos[] <= length(toks) && toks[pos[]] == ")") ||
            error("Unbalanced parentheses in GPR expression")
        pos[] += 1
        return dnf
    elseif t == ")" || _isand(t) || _isor(t)
        error("Unexpected token '$t' in GPR expression")
    else
        pos[] += 1
        return Vector{String}[[String(t)]]
    end
end

"""
    parse_gpr(s) -> Vector{Vector{String}}

Parse a gene-reaction rule like `"(A and B) or C"` into disjunctive normal form
(`[["A","B"],["C"]]`). Handles nested parentheses. Empty string gives `[]`.
"""
function parse_gpr(s::AbstractString)
    toks = String[mm.match for mm in eachmatch(r"[()]|[^\s()]+", s)]
    isempty(toks) && return Vector{String}[]
    pos = Ref(1)
    dnf = _parse_or(toks, pos)
    pos[] > length(toks) ||
        error("Unexpected token '$(toks[pos[]])' in GPR expression: $s")
    unique!(Vector{String}[unique(c) for c in dnf])
end

# ---------------------------------------------------------------------------
# Loading (implemented in ext/MATExt.jl, needs MAT.jl)
# ---------------------------------------------------------------------------

"""
    load_MAT_model(path; key = nothing) -> BareModel

Load a COBRA/RAVEN-style `.mat` model. Requires `using MAT`.
`key` is the name of the top-level struct (default: `"humanGEM"`, or the only
variable in the file).
"""
# load_MAT_model(args...; kwargs...) =
#     error("Loading .mat files requires MAT.jl: run `using MAT` first.")

function AB.load(::Type{BareModel}, path::String)
    ext = lowercase(splitext(path)[2])
    if ext == ".mat"
        load_MAT_model(path)
    elseif ext == ".json"
        load_JSON_model(path)
    else
        error("Unsupported file extension \"$ext\" for $path")
    end
end

# ---------------------------------------------------------------------------
# Conversion from any other AbstractFBCModel (e.g. CanonicalModel)
# ---------------------------------------------------------------------------

Base.convert(::Type{BareModel}, m::BareModel) = m


function Base.convert(::Type{BareModel}, m::AB.AbstractFBCModel)
    rxns = String.(AB.reactions(m))
    mets = String.(AB.metabolites(m))
    lb, ub = AB.bounds(m)

    # optional accessors may be unimplemented for some model types
    maybe(f, id) = try
        f(m, id)
    catch e
        e isa MethodError ? nothing : rethrow()
    end

    BareModel(
        reactions = rxns,
        metabolites = mets,
        genes = String.(AB.genes(m)),
        stoichiometry = SparseMatrixCSC{Float64,Int}(sparse(AB.stoichiometry(m))),
        bounds = (Vector{Float64}(lb), Vector{Float64}(ub)),
        objective = sparse(Float64.(AB.objective(m))),
        reaction_gene_association_dnf = Vector{Vector{String}}[
            something(maybe(AB.reaction_gene_association_dnf, r), Vector{String}[])
            for r in rxns
        ],
        reaction_names = String[something(maybe(AB.reaction_name, r), "") for r in rxns],
        metabolite_names = String[something(maybe(AB.metabolite_name, x), "") for x in mets]
    )
end

end # module
