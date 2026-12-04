using Test
using SparseArrays
using MAT, JSON3
using BareFBCModels
import AbstractFBCModels as A

# toy model: -> A -> B ->
function toy()
    BareModel(
        reactions = ["R1", "R2", "R3"],
        metabolites = ["A", "B"],
        genes = ["g1", "g2", "g3", "g4"],
        stoichiometry = sparse([1.0 -1.0 0.0; 0.0 1.0 -1.0]),
        bounds = ([0.0, 0.0, 0.0], [10.0, 1000.0, 1000.0]),
        objective = sparse([0.0, 0.0, 1.0]),
        reaction_gene_association = ["", "g1 and g2", "g3 or g4"], 
        reaction_gene_association_dnf = [Vector{String}[], [["g1", "g2"]], [["g3"], ["g4"]]],
        reaction_names = ["uptake", "convert", "secrete"],
        reaction_subsystems = [["Exchange"], ["Core"], ["Exchange"]],
        metabolite_names = ["glucose", "thing"])
end

@testset "parse_gpr" begin
    @test BareFBCModels.parse_gpr("") == Vector{String}[]
    @test BareFBCModels.parse_gpr("   ") == Vector{String}[]
    @test BareFBCModels.parse_gpr("A") == [["A"]]
    @test BareFBCModels.parse_gpr("A and B") == [["A", "B"]]
    @test BareFBCModels.parse_gpr("A or B") == [["A"], ["B"]]
    @test BareFBCModels.parse_gpr("(A and B) or C") == [["A", "B"], ["C"]]
    @test BareFBCModels.parse_gpr("A and (B or C)") == [["A", "B"], ["A", "C"]]
    @test BareFBCModels.parse_gpr("(A or B) and (C or D)") ==
          [["A", "C"], ["A", "D"], ["B", "C"], ["B", "D"]]
    @test BareFBCModels.parse_gpr("A and A") == [["A"]]
    @test_throws ErrorException BareFBCModels.parse_gpr("(A and B")
    @test_throws ErrorException BareFBCModels.parse_gpr("A and")
    @test_throws ErrorException BareFBCModels.parse_gpr("A B")
end

@testset "accessors" begin
    m = toy()
    @test A.reactions(m) == ["R1", "R2", "R3"]
    @test A.metabolites(m) == ["A", "B"]
    @test A.genes(m) == ["g1", "g2", "g3", "g4"]
    @test size(A.stoichiometry(m)) == (2, 3)
    @test A.bounds(m)[2][1] == 10.0
    @test A.objective(m)[3] == 1.0

    @test isnothing(A.reaction_gene_association_dnf(m, "R1"))
    @test A.reaction_gene_association_dnf(m, "R2") == [["g1", "g2"]]
    @test A.reaction_gene_association_dnf(m, "R3") == [["g3"], ["g4"]]
    @test isnothing(A.reaction_gene_association_dnf(m, "nope"))

    @test A.reaction_stoichiometry(m, "R2") == Dict("A" => -1.0, "B" => 1.0)
    @test A.reaction_name(m, "R2") == "convert"
    @test A.metabolite_name(m, "A") == "glucose"
    @test isnothing(A.metabolite_formula(m, "A"))
    @test isnothing(A.metabolite_charge(m, "B"))

    @test convert(BareModel, m) === m
end

@testset "MAT round trip" begin
    mktempdir() do dir
        path = joinpath(dir, "toy.mat")
        matwrite(path, Dict("toy" => Dict(
            "rxns" => Any["R1", "R2", "R3"],
            "mets" => Any["A", "B"],
            "genes" => Any["g1", "g2", "g3", "g4"],
            "S" => sparse([1.0 -1.0 0.0; 0.0 1.0 -1.0]),
            "lb" => [0.0, 0.0, 0.0],
            "ub" => [10.0, 1000.0, 1000.0],
            "c" => [0.0, 0.0, 1.0],
            "grRules" => Any["", "g1 and g2", "g3 or g4"],
            "rxnNames" => Any["uptake", "convert", "secrete"],
            "subSystems" => Any[Any["Exchange"], Any["Core"], Any["Exchange"]],
            "metNames" => Any["glucose", "thing"],
            "metFormulas" => Any["C6H12O6", "R"],
            "metCharges" => [0.0, NaN],
            "inchis" => Any["InChI=1S/test", ""],
        )))

        m = A.load(BareModel, path)
        ref = toy()
        @test m.reactions == ref.reactions
        @test m.metabolites == ref.metabolites
        @test m.genes == ref.genes
        @test m.stoichiometry == ref.stoichiometry
        @test m.bounds == ref.bounds
        @test m.objective == ref.objective
        @test m.reaction_gene_association == ["", "g1 and g2", "g3 or g4"]
        @test m.reaction_gene_association_dnf(m, "R3") == [["g3"], ["g4"]]
        @test isnothing(A.metabolite_formula(m, "A"))
        @test isnothing(A.metabolite_charge(m, "B"))
        @test BareFBCModels.load_MAT_model(path; key = "toy").reactions == ref.reactions
        @test_throws ErrorException BareFBCModels.load_MAT_model(path; key = "wrong")
        @test_throws ErrorException BareFBCModels.load_MAT_model(joinpath(dir, "missing.mat"))
    end
end

@testset "JSON round trip" begin
    mktempdir() do dir
        path = joinpath(dir, "toy.json")
        write(path, """
        {"id": "toy",
         "metabolites": [
           {"id": "A", "name": "glucose", "formula": "C6H12O6", "charge": 0},
           {"id": "B", "name": "thing", "formula": null, "charge": null}],
         "reactions": [
           {"id": "R1", "name": "uptake", "metabolites": {"A": 1.0},
            "lower_bound": 0.0, "upper_bound": 10.0, "gene_reaction_rule": " ",
            "subsystem": "Exchange"},
           {"id": "R2", "name": "convert", "metabolites": {"A": -1.0, "B": 1.0},
            "lower_bound": 0.0, "upper_bound": 1000.0, "gene_reaction_rule": "g1 and g2"},
           {"id": "R3", "name": "secrete", "metabolites": {"B": -1.0},
            "lower_bound": 0.0, "upper_bound": 1000.0, "gene_reaction_rule": "g3 or g4",
            "objective_coefficient": 1.0}],
         "genes": [{"id": "g1"}, {"id": "g2"}, {"id": "g3"}, {"id": "g4"}]}
        """)

        m = A.load(BareModel, path)
        @test A.reactions(m) == ["R1", "R2", "R3"]
        @test A.stoichiometry(m) == sparse([1.0 -1.0 0.0; 0.0 1.0 -1.0])
        @test A.bounds(m)[2] == [10.0, 1000.0, 1000.0]
        @test A.objective(m)[3] == 1.0
        @test isnothing(A.reaction_gene_association_dnf(m, "R1"))
        @test m.reaction_gene_association == ["", "g1 and g2", "g3 or g4"]
        @test m.reaction_gene_association_dnf(m, "R3") == [["g3"], ["g4"]]
        @test isnothing(A.metabolite_formula(m, "A"))
        @test isnothing(A.metabolite_charge(m, "B"))
        @test BareFBCModels.load_JSON_model(path; key = "toy").reactions == ref.reactions
        @test_throws ErrorException BareFBCModels.load_JSON_model(path; key = "wrong")
        @test_throws ErrorException BareFBCModels.load_JSON_model(joinpath(dir, "missing.json"))
    end
end
