using LieGroups, Random, Test, StaticArrays
using ManifoldsBase: is_flat

@testset "Translation group" begin
    G = TranslationGroup(3)
    g1, g2, g3 = [1.0, 0.0, 0.0], [0.0, 3.0, 0.0], [1.1, 1.2, 3.3]
    X1, X2, X3 = [0.0, 1.0, 0.0], [2.0, 0.0, 0.0], [0.1, 0.2, 0.3]
    properties = Dict(
        :Name => "The Translation group",
        :Points => [g1, g2, g3],
        :Vectors => [X1, X2, X3],
        :Rng => Random.MersenneTwister(),
        :Functions => [
            adjoint,
            compose, conjugate,
            diff_conjugate, diff_inv, diff_left_compose, diff_right_compose,
            exp,
            hat,
            identity_element, injectivity_radius, inner, inv, inv_left_compose, inv_right_compose, is_flat, is_identity,
            jacobian_conjugate, jacobian_exp,
            lie_bracket, log,
            pull_back_tangent, push_forward_tangent,
            rand,
            show,
            vee,
        ],
    )
    expectations = Dict(
        :repr => "TranslationGroup(3; field=ℝ)",
        :diff_inv => -X1,
        :diff_left_compose => X1,
        :diff_right_compose => X1,
        # exp is the identity map, so it is injective everywhere
        :injectivity_radius => Inf,
        # Euclidean space is flat
        :is_flat => true,
        # flat and Abelian: the Jacobian of exp is the identity
        :jacobian_exp => [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
        :lie_bracket => zero(X1),
    )
    LieGroups.Test.test_lie_group(G, properties, expectations)
    # the in-place variant with the default basis; the group is Abelian, so the Jacobian is the identity
    @test jacobian_exp!(G, zeros(3, 3), X3) == [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    @test identity_element(G, Vector{Float32}) isa Vector{Float32}

    properties2 = Dict(
        :AlgebraVectors => [X1, X2, X3],
        :Functions =>
            [apply, diff_apply, diff_group_apply, base_lie_group, base_manifold, show],
        :GroupPoints => [g1, g2, g3],
        :ManifoldPoints => [g1, g2, g3],
        :TangentVectors => [X1, X2, X3],
        :Name => "",
    )
    expectations2 = Dict(:manifold => G, :group => G, :repr => "")
    @testset "Translation group operation action" begin
        # A first group action Test
        @test apply(GroupOperationAction(G, InverseRightGroupOperationAction()), g1, g2) == g2 - g1
        @testset "Differential at two symbolic identities" begin
            e = Identity(G)
            X = Float32[1, -2, 3]
            A = GroupOperationAction(G, InverseRightGroupOperationAction())
            Y = diff_group_apply(A, e, e, X)
            @test Y == -X
            @test eltype(Y) == Float32
        end
        for t in [
                RightGroupOperationAction(),
                LeftGroupOperationAction(),
                InverseLeftGroupOperationAction(),
                InverseRightGroupOperationAction(),
            ]
            A = GroupOperationAction(G, t)
            properties2[:Name] = "with $A"
            properties2[:Aliased] = false # + does not work aliased, hence apply! does not, here, either.
            expectations2[:repr] = "GroupOperationAction($G, $t)"
            LieGroups.Test.test_group_action(A, properties2, expectations2)
        end
    end

    @testset "StaticArrays" begin
        @test identity_element(G, SVector{3, Float64}) === zero(SVector{3, Float64})
        @test identity_element(G, MVector{3, Float64}) isa MVector{3, Float64}
        @test identity_element(G, MVector{3, Float64}) == zero(MVector{3, Float64})
    end
    @testset "In-place variants with the result sharing memory with an input" begin
        k = copy(g2)
        @test conjugate!(G, k, g1, k) == g2
        k = copy(g1)
        @test conjugate!(G, k, k, g2) == g2
        k = copy(g2)
        @test inv_left_compose!(G, k, g1, k) == g2 - g1
        k = copy(g2)
        @test inv_right_compose!(G, k, k, g1) == g2 - g1
    end
    @testset "field parameter" begin
        @test repr(TranslationGroup(2, 3; parameter = :field)) ==
            "TranslationGroup(2, 3; field=ℝ, parameter=:field)"
    end
end
