using LieGroups, Random, Test

using ManifoldsBase: ℂ, ParallelTransport, vector_transport_to, vector_transport_to!

@testset "General Linear" begin
    @testset "GL(2)" begin
        G = GeneralLinearGroup(2)
        g1, g2, g3 = [2.0 0.0; 0.0 1.0], [1.0 0.5; 0.5 1.0], [1.0 2.0; 3.0 4.0]
        X1, X2, X3 = [-1.0 0.0; 0.0 0.0], [0.0 0.5; 0.5 0.0], [1.0 2.0; 3.0 4.0]
        properties = Dict(
            :Name => "The general linear group",
            :Points => [g1, g2, g3],
            :Vectors => [X1, X2, X3],
            :Rng => Random.MersenneTwister(),
            :Functions => [
                compose,
                conjugate,
                diff_conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                exp,
                # hat, # requires a fix in Manifolds.jl to have an ONB on invertible matrices
                inv,
                inv_left_compose,
                inv_right_compose,
                inner,
                is_identity,
                lie_bracket,
                log,
                norm,
                rand,
                show,
                #vee, # requires a fix in Manifolds.jl to have an ONB on invertible matrices
            ],
        )
        expectations = Dict(
            :repr => "GeneralLinearGroup(2; field=ℝ)", :lie_bracket => X1 * X2 - X2 * X1
        )
        LieGroups.Test.test_lie_group(G, properties, expectations)

        @test is_point(G, Identity(G); error = :error)
        vtm = BaseManifoldVectorTransportMethod(ParallelTransport())
        # flat base manifold: push forward at g1, keep the matrix, pull back at g2
        @test vector_transport_to(G, g1, X2, g2, vtm) ≈ g2 \ (g1 * X2)
        Y = zero(X2)
        @test vector_transport_to!(G, Y, g1, X2, g2, vtm) ≈ g2 \ (g1 * X2)
        @test_throws DomainError is_point(
            G, Identity(AdditionGroupOperation()); error = :error
        )
        @test_throws MethodError jacobian_exp(G, X1)
        # a complex matrix is no point of the real GL(2), as is_point on InvertibleMatrices(2) says
        @test !is_point(G, ComplexF64[1 0; 0 1im])
        @test repr(GeneralLinearGroup(2; parameter = :field)) ==
            "GeneralLinearGroup(2; field=ℝ, parameter=:field)"
    end

    @testset "GL(1, 𝔽) special cases" begin
        @testset "real" begin
            G = GeneralLinearGroup(1)
            e = Identity(G)
            p = 3.0 * ones(1, 1)
            X = 1.0 * ones(1, 1)
            @test exp(G, p, X) ≈ p * exp(X)
            q = exp(G, p, X)
            Y = log(G, p, q)
            @test Y ≈ X
            @test exp(G, X) ≈ exp(X)
            @test log(G, exp(X)) ≈ X
            @test log(G, e) == zeros(1, 1) # Matrix to matrix
        end
        @testset "complex" begin
            G = GeneralLinearGroup(1; field = ℂ)
            @test GeneralLinearGroup(1, ℂ) == G
            e = Identity(G)
            p = (1 + im) * ones(1, 1)
            X = (1 - im) * ones(1, 1)
            @test exp(G, p, X) ≈ p * exp(X)
            q = exp(G, p, X)
            Y = log(G, p, q)
            @test Y ≈ X
            @test exp(G, X) ≈ exp(X)
            @test log(G, exp(X)) ≈ X
            @test log(G, e) == zeros(ComplexF64, 1, 1)
        end
    end
end
