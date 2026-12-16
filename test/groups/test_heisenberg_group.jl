using LieGroups, Random, Test
using ManifoldsBase: ℂ

@testset "Heisenberg group" begin
    G = HeisenbergGroup(1)
    g1 = [1.0 2.0 3.0; 0.0 1.0 -1.0; 0.0 0.0 1.0]
    g2 = [1.0 4.0 -3.0; 0.0 1.0 3.0; 0.0 0.0 1.0]
    g3 = [1.0 -2.0 1.0; 0.0 1.0 1.1; 0.0 0.0 1.0]

    X1 = [0.0 2.0 3.0; 0.0 0.0 -1.0; 0.0 0.0 0.0]
    X2 = [0.0 4.0 -3.0; 0.0 0.0 3.0; 0.0 0.0 0.0]
    X3 = [0.0 -2.0 1.0; 0.0 0.0 1.1; 0.0 0.0 0.0]

    properties = Dict(
        :Name => "Heisenberg group",
        :Points => [g1, g2, g3],
        :Vectors => [X1, X2, X3],
        :Rng => Random.MersenneTwister(),
        :Functions => [
            adjoint,
            compose,
            conjugate,
            diff_conjugate,
            diff_inv,
            diff_left_compose,
            diff_right_compose,
            exp,
            hat,
            injectivity_radius,
            inv,
            inv_left_compose,
            inv_right_compose,
            is_identity,
            lie_bracket,
            log,
            rand,
            show,
            vee,
        ],
    )
    expectations = Dict(
        :repr => "HeisenbergGroup(1)",
        :lie_bracket => X1 * X2 - X2 * X1,
        :injectivity_radius => Inf,
    )
    LieGroups.Test.test_lie_group(G, properties, expectations)

    @test is_point(G, Identity(G); error = :error)
    @test_throws DomainError is_point(G, Identity(AdditionGroupOperation()); error = :error)

    @testset "In-place variants with the result sharing memory with an input" begin
        Y = copy(X1)
        @test exp!(G, Y, Y) ≈ exp(X1)
        Y = copy(X1)
        @test exp!(G, Y, g1, Y) ≈ g1 * exp(X1)
        h = copy(g1)
        @test log!(G, h, h) ≈ log(g1)
        h = copy(g1)
        @test log!(G, h, h, g2) ≈ log(g1 \ g2)
        h = copy(g2)
        @test log!(G, h, g1, h) ≈ log(g1 \ g2)
    end

    @testset "Identity as a point argument" begin
        # exp_e(X) = exp_G(X), log_e(h) = log_G(h) and log_g(e) = log_G(g^{-1})
        e = Identity(G)
        @test exp(G, e, X1) ≈ exp(X1)
        @test exp!(G, similar(X1), e, X1) ≈ exp(X1)
        @test log!(G, similar(X1), e, g1) ≈ log(g1)
        @test log!(G, similar(X1), g1, e) ≈ log(inv(g1))
    end

    @testset "field parameter" begin
        G = HeisenbergGroup(1; parameter = :field)
        @test repr(G) == "HeisenbergGroup(1; parameter=:field)"
        properties[:Name] = "Heisenberg group with parameter = :field"
        expectations[:repr] = "HeisenbergGroup(1; parameter=:field)"
        LieGroups.Test.test_lie_group(G, properties, expectations)
    end
end
