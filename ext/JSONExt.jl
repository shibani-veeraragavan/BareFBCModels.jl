module JSON3Ext

using BareFBCModels
using JSON3
using SparseArrays

_s(x) = x === nothing ? "" : string(x)
_f(x, default) = x === nothing ? default : Float64(x)

function BareFBCModels.load_JSON_model(path::AbstractString)
    isfile(path) || error("File not found: $path")
    model = JSON3.read(read(path, String))

    for k in (:reactions, :metabolites)
        haskey(model, k) || error("Required key \"$k\" missing from $path")
    end
    rxns = model.reactions
    mets = model.metabolites

    rxn_ids = String[_s(r.id) for r in rxns]
    met_ids = String[_s(m.id) for m in mets]
    nr, nm = length(rxn_ids), length(met_ids)

    # sparse stoichiometry (metabolites × reactions)
    met_idx = Dict(id => i for (i, id) in enumerate(met_ids))
    I, J, V = Int[], Int[], Float64[]
    for (j, r) in enumerate(rxns)
        for (k, v) in pairs(r.metabolites)
            id = string(k)
            i = get(met_idx, id, 0)
            i == 0 && error("Reaction $(rxn_ids[j]) references unknown metabolite $id")
            push!(I, i); push!(J, j); push!(V, Float64(v))
        end
    end
    S = sparse(I, J, V, nm, nr)

    lb = Float64[_f(get(r, :lower_bound, nothing), -1000.0) for r in rxns]
    ub = Float64[_f(get(r, :upper_bound, nothing), 1000.0) for r in rxns]
    c  = Float64[_f(get(r, :objective_coefficient, nothing), 0.0) for r in rxns]

    gprs = String[_s(get(r, :gene_reaction_rule, "")) for r in rxns]
    gprs[gprs .== " "] .= ""
    subs = Vector{String}[
        let s = _s(get(r, :subsystem, nothing))
            isempty(s) ? String[] : [s]
        end for r in rxns
    ]

    BareModel(
        reactions = rxn_ids,
        metabolites = met_ids,
        genes = haskey(model, :genes) ? String[_s(g.id) for g in model.genes] : String[],
        stoichiometry = S,
        bounds = (lb, ub),
        objective = sparse(c),
        reaction_gene_association = gprs,
        reaction_gene_association_dnf = Vector{Vector{String}}[parse_gpr(g) for g in gprs],
        reaction_names = String[_s(get(r, :name, "")) for r in rxns],
        reaction_subsystems = subs,
        metabolite_names = String[_s(get(m, :name, "")) for m in mets],
        metabolite_formulas = String[_s(get(m, :formula, "")) for m in mets],
        metabolite_charges = Float64[_f(get(m, :charge, nothing), NaN) for m in mets],
    )
end

end # module
