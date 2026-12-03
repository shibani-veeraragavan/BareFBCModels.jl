module MATExt

using BareFBCModels
using MAT
using SparseArrays

# MATLAB cells/char arrays come back in several shapes; normalise defensively.
_str(x::AbstractString) = String(x)
_str(x::AbstractArray) = isempty(x) ? "" : _str(first(x))
_str(::Any) = ""

_num(x::Real) = Float64(x)
_num(x::AbstractArray) = isempty(x) ? NaN : _num(first(x))
_num(::Any) = NaN

_subs(x::AbstractString) = isempty(x) ? String[] : String[String(x)]
_subs(x::AbstractArray) = reduce(vcat, (_subs(e) for e in x); init = String[])
_subs(::Any) = String[]

_vec(x::AbstractArray) = vec(x)
_vec(x) = [x]

_strs(x) = String[_str(e) for e in _vec(x)]
_nums(x) = Float64[_num(e) for e in _vec(x)]

function BareFBCModels.load_MAT_model(path::AbstractString;
                                   key::Union{Nothing,AbstractString} = nothing)
    isfile(path) || error("File not found: $path")
    raw = matread(path)

    d = if key !== nothing
        haskey(raw, key) || error("No variable \"$key\" in $path (found: $(join(keys(raw), ", ")))")
        raw[key]
    elseif haskey(raw, "humanGEM")
        raw["humanGEM"]
    elseif haskey(raw, "ihuman")
        raw["ihuman"]
    elseif length(raw) == 1
        only(values(raw))
    else
        error("Several top-level variables in $path ($(join(keys(raw), ", "))); pass `key=\"...\"`.")
    end

    for k in ("rxns", "mets", "S", "lb", "ub")
        haskey(d, k) || error("Required field \"$k\" missing from model in $path")
    end

    rxns = _strs(d["rxns"])
    mets = _strs(d["mets"])
    nr, nm = length(rxns), length(mets)

    S = SparseMatrixCSC{Float64,Int}(sparse(d["S"]))
    size(S) == (nm, nr) ||
        error("S is $(size(S)) but there are $nm metabolites and $nr reactions")

    lb = _nums(d["lb"])
    ub = _nums(d["ub"])
    (length(lb) == nr && length(ub) == nr) || error("lb/ub length does not match number of reactions")

    c = haskey(d, "c") ? _nums(d["c"]) : zeros(nr)
    length(c) == nr || error("c length does not match number of reactions")

    opt_strs(k, n) = haskey(d, k) ? _strs(d[k]) : fill("", n)

    gprs = opt_strs("grRules", nr)
    subs = haskey(d, "subSystems") ? Vector{String}[_subs(e) for e in _vec(d["subSystems"])] :
           [String[] for _ in 1:nr]
    charges = haskey(d, "metCharges") ? _nums(d["metCharges"]) : fill(NaN, nm)

    BareModel(
        reactions = rxns,
        metabolites = mets,
        genes = haskey(d, "genes") ? _strs(d["genes"]) : String[],
        stoichiometry = S,
        bounds = (lb, ub),
        objective = sparse(c),
        reaction_gene_association = gprs,
        reaction_gene_association_dnf = Vector{Vector{String}}[parse_gpr(g) for g in gprs],
        reaction_names = opt_strs("rxnNames", nr),
        reaction_subsystems = subs,
        metabolite_names = opt_strs("metNames", nm),
        metabolite_formulas = opt_strs("metFormulas", nm),
        metabolite_charges = charges,
        metabolite_inchis = opt_strs("inchis", nm),
    )
end

end # module
