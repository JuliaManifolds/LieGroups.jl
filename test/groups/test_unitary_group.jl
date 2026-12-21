using LieGroups, ManifoldsBase, Quaternions, Random, Test
using ManifoldsBase: ℝ, ℂ, ℍ

@testset "Unitary Group" begin
    @testset "Complex Unitary group" begin
        G = UnitaryGroup(2)
        g1 = 1 / sqrt(2) * ComplexF64[1.0 1.0; -1.0 1.0]
        g3 = ComplexF64[-1.0 0.0; 0.0 1.0] #one with determinant -1
        X1 = [0.0 1.0im; 1.0im 0.0]
        X2 = ComplexF64[0.0 1.0; -1.0 0.0]
        X3 = ComplexF64[0.0 -0.5; 0.5 0.0]
        properties = Dict(
            :Name => "The unitary group",
            :Points => [g1, g3],
            :Vectors => [X1, X2, X3],
            :Rng => Random.MersenneTwister(),
            :Functions => [
                adjoint,
                compose,
                conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                exp,
                hat,
                identity_element,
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
        expectations = Dict(:repr => "UnitaryGroup(2)", :atol => 1.0e-14)
        LieGroups.Test.test_lie_group(G, properties, expectations)
        G2 = UnitaryGroup(2; parameter = :field)
        expectations2 = Dict(:repr => "UnitaryGroup(2; parameter=:field)", :atol => 1.0e-14)
        LieGroups.Test.test_lie_group(G2, properties, expectations2)
        rm = BaseManifoldRetraction(ExponentialRetraction())
        @test isapprox(G, retract(G, g1, X3, rm), exp(G, g1, X3))
    end
    @testset "Quaternion Unitary group (Numbers)" begin
        G = UnitaryGroup(1, ℍ)
        g1 = quat(1.0)
        g2 = quat(0.0, 1.0, 0.0, 0.0)
        g3 = quat(0.0, 0.0, 1.0, 0.0)
        properties = Dict(
            :Name => "The quaternion unitary group",
            # the first point is not the identity
            :Points => [g2, g3, g1],
            :Vectors => [quat(0.0, 0.3, -0.2, 0.1), quat(0.0)],
            :Mutating => false,
            :Rng => Random.MersenneTwister(),
            :Functions => [compose, inv, exp, log, rand, show],
        )
        expectations = Dict(:repr => "UnitaryGroup(1, ℍ)", :atols => Dict(exp => 1.0e-15))
        LieGroups.Test.test_lie_group(G, properties, expectations)
        G2 = UnitaryGroup(1, ℍ; parameter = :field)

        expectations2 = Dict(:repr => "UnitaryGroup(1, ℍ; parameter=:field)")
        LieGroups.Test.test_lie_group(
            G2,
            Dict(:Name => "The quaternion unitary group", :Functions => [show]),
            expectations2,
        )
        @test identity_element(G, QuaternionF64) == Quaternions.quat(1.0)
        # numbers in, numbers out: each result is the entry of the 1×1 matrix form
        X, Y = quat(0.0, 0.3, -0.2, 0.1), quat(0.0, -0.1, 0.4, 0.2)
        # a number has no size to check
        @test ManifoldsBase.check_size(G, g1) === nothing
        @test ManifoldsBase.check_size(G, g1, X) === nothing
        m(q) = fill(q, 1, 1)
        @test inv_left_compose(G, g2, g3) == inv_left_compose(G, m(g2), m(g3))[1]
        @test inv_right_compose(G, g2, g3) == inv_right_compose(G, m(g2), m(g3))[1]
        @test adjoint(G, g2, X) == adjoint(G, m(g2), m(X))[1]
        @test diff_conjugate(G, g2, g3, X) == diff_conjugate(G, m(g2), m(g3), m(X))[1]
        @test diff_left_compose(G, g2, g3, X) == diff_left_compose(G, m(g2), m(g3), m(X))[1]
        @test diff_right_compose(G, g2, g3, X) == diff_right_compose(G, m(g2), m(g3), m(X))[1]
        @test lie_bracket(LieAlgebra(G), X, Y) == lie_bracket(LieAlgebra(G), m(X), m(Y))[1]
    end
    @testset "Quaternion Unitary group (1x1 matrices)" begin
        G = UnitaryGroup(1, ℍ)
        g1 = fill(quat(1.0), 1, 1)
        g2 = fill(quat(0.0, 1.0, 0.0, 0.0), 1, 1)
        g3 = fill(quat(0.0, 0.0, 1.0, 0.0), 1, 1)
        X1 = fill(quat(0.0), 1, 1)
        X2 = fill(quat(0.0, 0.3, -0.2, 0.1), 1, 1)
        properties = Dict(
            :Name => "The quaternion unitary group",
            # the first point is not the identity
            :Points => [g2, g3, g1],
            :Vectors => [X2, X1],
            :Rng => Random.MersenneTwister(),
            :Functions => [compose, inv, exp, log, rand, show],
        )
        expectations = Dict(:repr => "UnitaryGroup(1, ℍ)")
        LieGroups.Test.test_lie_group(G, properties, expectations)
        G2 = UnitaryGroup(1, ℍ; parameter = :field)

        expectations2 = Dict(:repr => "UnitaryGroup(1, ℍ; parameter=:field)")
        LieGroups.Test.test_lie_group(
            G2,
            Dict(:Name => "The quaternion unitary group", :Functions => [show]),
            expectations2,
        )

        @test identity_element(G) isa Matrix{QuaternionF64}
    end
end
