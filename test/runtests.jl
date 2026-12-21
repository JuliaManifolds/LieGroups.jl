#!/usr/bin/env julia --optimize=0
#
#

using LieGroups, Pkg, Test

function include_test(path)
    @info "Testing $path"
    return @time include(path)  # show basic timing, (this prints a newline at end)
end

@testset "LieGroups.jl" begin
    @testset "Lie Group Interface" begin
        include_test("test_interface.jl")
    end
    @testset "Generic Group Operations" begin
        include_test("operations/test_addition_operation.jl")
        include_test("operations/test_multiplication_operation.jl")
    end
    @testset "Generic Group Actions" begin
        include_test("actions/test_action_interface.jl")
        include_test("actions/test_addition_action.jl")
        include_test("actions/test_operation_action.jl")
        include_test("actions/test_multiplication_action.jl")
        include_test("actions/test_rotation_around_axis_action.jl")
        include_test("actions/test_columnwise_action.jl")
        include_test("actions/test_rowwise_action.jl")
    end
    @testset "Lie Groups" begin
        @testset "Meta Lie Groups" begin
            include_test("groups/test_metric_group.jl")
            include_test("groups/test_power_group.jl")
            include_test("groups/test_product_group.jl")
            include_test("groups/test_semidirect_product_group.jl")
        end
        include_test("groups/test_general_linear_group.jl")
        include_test("groups/test_heisenberg_group.jl")
        include_test("groups/test_orthogonal_group.jl")
        include_test("groups/test_unitary_group.jl")
        include_test("groups/test_special_linear_group.jl")
        include_test("groups/test_special_orthogonal_group.jl")
        include_test("groups/test_special_euclidean_group.jl")
        include_test("groups/test_special_galilean_group.jl")
        include_test("groups/test_special_unitary_group.jl")
        include_test("groups/test_symplectic_group.jl")
        include_test("groups/test_translation_group.jl")
        include_test("groups/test_circle_group.jl")
        include_test("groups/test_validation_group.jl")
    end
    include("test_utils.jl")
    include("test_aqua.jl")
    # On CI, JET runs in its own job. It comes last, since it switches the active environment.
    # When running the tests locally the following still activates the env and runs JET,
    # on released Julia versions from 1.12 on, where JET.jl accepts the module of an extension.
    if get(ENV, "CI", "false") != "true" && VERSION >= v"1.12" && isempty(VERSION.prerelease)
        @testset "JET.jl in its own environment" begin
            Pkg.activate(joinpath(@__DIR__, "jet"))
            Pkg.instantiate()
            include_test("jet/runtests.jl")
        end
    end
end
