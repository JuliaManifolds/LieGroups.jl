using LieGroups, Random, Test, ManifoldsBase
using StaticArrays
using LinearAlgebra: I

@testset "Special Orthogonal Group" begin
    G = SpecialOrthogonalGroup(2)
    g1 = 1 / sqrt(2) * [1.0 1.0; -1.0 1.0]
    g2 = [0.0 -1.0; 1.0 0.0]
    g3 = [1.0 0.0; 0.0 1.0]
    X1, X2, X3 = [0.0 0.1; -0.1 0.0], [0.0 -0.2; 0.2 0.0], [0.0 0.0; 0.0 0.0]
    properties = Dict(
        :Name => "The special orthogonal group SO(2)",
        :Points => [g1, g2, g3],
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
            inner,
            inv,
            inv_left_compose,
            inv_right_compose,
            is_identity,
            lie_bracket,
            log,
            push_forward_tangent,
            pull_back_tangent,
            rand,
            show,
            vee,
        ],
    )
    expectations = Dict(
        :repr => "SpecialOrthogonalGroup(2)", :lie_bracket => zero(X1), :atol => 1.0e-10
    )
    Gf = SpecialOrthogonalGroup(2; parameter = :field)
    expectations_f = merge(expectations, Dict(:repr => "SpecialOrthogonalGroup(2; parameter=:field)"))
    LieGroups.Test.test_lie_group(Gf, properties, expectations_f)
    push!(properties[:Functions], jacobian_exp)
    LieGroups.Test.test_lie_group(G, properties, expectations)
    #
    #
    # SO(3)
    H = SpecialOrthogonalGroup(3)
    h1 = LieGroups.Test.rotation_matrix(3, 2, 1, π / 4)
    h2 = LieGroups.Test.rotation_matrix(3, 2, 1, π / 8) * LieGroups.Test.rotation_matrix(3, 3, 1, π / 4)
    h3 = LieGroups.Test.rotation_matrix(3, 3, 1, π / 4) * LieGroups.Test.rotation_matrix(3, 3, 2, π / 8)
    Y1 = [0.0 0.1 0.0; -0.1 0.0 0.0; 0.0 0.0 0.0]
    Y2 = [0.0 0.0 -0.2; 0.0 0.0 0.0; 0.2 0.0 0.0]
    Y3 = [0.0 0.3 0.0; -0.3 0.0 0.4; 0.0 -0.4 0.0]
    # Test only specialized functions here
    properties2 = Dict(
        :Name => "The special orthogonal group SO(3) – specialized functions",
        :Points => [h1, h2, h3],
        :Vectors => [Y1, Y2, Y3],
        :Functions => [exp, hat, log, show, vee],
    )
    expectations2 = Dict(:repr => "SpecialOrthogonalGroup(3)", :atols => Dict(exp => 1.0e-14))
    Hf = SpecialOrthogonalGroup(3; parameter = :field)
    expectations2_f = merge(expectations2, Dict(:repr => "SpecialOrthogonalGroup(3; parameter=:field)"))
    LieGroups.Test.test_lie_group(Hf, properties2, expectations2_f)
    # in the basis of hat, the adjoint of a rotation is the rotation itself
    @test jacobian_conjugate(H, h1, Identity(H); X = zero(Y1)) ≈ h1
    push!(properties2[:Functions], jacobian_exp)
    LieGroups.Test.test_lie_group(H, properties2, expectations2)
    @testset "Identity as an argument of the allocating functions" begin
        e = Identity(H)
        @test exp(H, e, Y3) ≈ exp(H, Y3)
        @test log(H, e, h2) ≈ log(H, h2)
        @test log(H, h2, e) ≈ log(H, h2')
        @test adjoint(H, e, Y3) ≈ Y3
        @test conjugate(H, h2, e) ≈ I
        @test diff_conjugate(H, h2, e, Y3) ≈ h2 * Y3 * h2'
        @test diff_inv(H, e, Y3) ≈ -Y3
        @test diff_left_compose(H, h2, e, Y3) ≈ Y3
        @test diff_right_compose(H, h2, e, Y3) ≈ Y3
        @test inv_left_compose(H, h2, e) ≈ h2'
        @test inv_right_compose(H, e, h2) ≈ h2'
        @test jacobian_conjugate(H, e, h2) ≈ I
    end
    Y_s = [0.0 0.0 0.0; 0.0 0.0 -1.0e-8; 0.0 1.0e-8 0.0]
    @test isapprox(jacobian_exp(H, Y_s), I - Y_s / 2 + Y_s^2 / 6; atol = 1.0e-15)
    Y_m = [0.0 0.0 0.0; 0.0 0.0 -2.0e-4; 0.0 2.0e-4 0.0]
    @test isapprox(jacobian_exp(H, Y_m), I - Y_m / 2 + Y_m^2 / 6 - Y_m^3 / 24; atol = 1.0e-15)
    Y_b = big.(Y3)
    θ_b = sqrt(Y_b[3, 2]^2 + Y_b[1, 3]^2 + Y_b[2, 1]^2)
    g_b = I + sin(θ_b) / θ_b * Y_b + (1 - cos(θ_b)) / θ_b^2 * Y_b^2
    @test isapprox(exp(H, Y_b), g_b; atol = 1.0e-60)
    Y_t = [0.0 0.0 0.0; 0.0 0.0 -1.0e-170; 0.0 1.0e-170 0.0]
    @test exp(H, Y_t) == I + Y_t
    # the in-place exponential may overwrite its argument
    Y = copy(Y3)
    @test exp!(H, Y, Y) ≈ exp(Y3)
    # One special case – maybe add to test suite?
    # Hit cosθ = -1
    e = Identity(H)
    @test is_vector(H, e, Y1, true; error = :error)
    g_e = [1.0 0.0 0.0; 0.0 -1.0 0.0; 0.0 0.0 -1.0]
    X_e = [0.0 0.0 0.0; 0.0 0.0 -π; 0.0 π 0.0]
    @test get_vector(H, e, [0.1, 0.2, 0.3], DefaultLieAlgebraOrthogonalBasis()) ==
        [0.0 -0.3 0.2; 0.3 0.0 -0.1; -0.2 0.1 0.0]
    @test isapprox(LieAlgebra(H), log(H, g_e), X_e)
    @test isapprox(H, exp(H, X_e), g_e)
    Y = zero(Y1)
    @test log!(H, Y, h1, h2) === Y
    @test isapprox(LieAlgebra(H), Y, log(H, h1' * h2))
    # angles just below π about both orientations of the axis
    for s in (1, -1)
        θ = s * (π - 1.0e-4)
        g_θ = [cos(θ) -sin(θ) 0.0; sin(θ) cos(θ) 0.0; 0.0 0.0 1.0]
        @test isapprox(LieAlgebra(H), log(H, g_θ), [0.0 -θ 0.0; θ 0.0 0.0; 0.0 0.0 0.0])
    end
    #
    #
    # SO(4)
    J = SpecialOrthogonalGroup(4)
    j1 = LieGroups.Test.rotation_matrix(4, 3, 1, π / 4)
    j2 = LieGroups.Test.rotation_matrix(4, 4, 1, π / 8) * LieGroups.Test.rotation_matrix(4, 3, 2, π / 4)
    j3 = LieGroups.Test.rotation_matrix(4, 4, 1, π / 4) * LieGroups.Test.rotation_matrix(4, 4, 2, π / 8)
    Z1 = [0.0 0.1 0.0 0.0; -0.1 0.0 0.0 0.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
    Z2 = [0.0 0.0 0.2 0.0; 0.0 0.0 0.0 0.0; -0.2 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
    Z3 = [0.0 0.1 0.0 0.3; -0.1 0.0 -0.4 0.0; 0.0 0.4 0.0 0.0; -0.3 0.0 0.0 0.0]
    # Test only specialized functions here
    properties3 = Dict(
        :Name => "The special orthogonal group SO(4) – specialized functions",
        :Points => [j1, j2, j3],
        :Vectors => [Z1, Z2, Z3],
        :Functions => [exp, hat, log, show, vee],
    )
    expectations3 = Dict(:repr => "SpecialOrthogonalGroup(4)", :atols => Dict(exp => 1.0e-14))
    LieGroups.Test.test_lie_group(J, properties3, expectations3)
    @testset "𝔰𝔬(4) edge cases" begin
        𝔧 = LieAlgebra(J)
        X = zero_vector(𝔧)
        d = vee(𝔧, X)
        p = exp(J, X)
        for c in LieGroups.Test.𝔰𝔬4_edges_cases_explog
            @testset "$c on $J" begin
                hat!(𝔧, X, c)
                vee!(𝔧, d, X)
                @test isapprox(c, d)
                l = exp(X)
                exp!(J, p, X)
                @test l ≈ p
                p2 = exp(J, log(J, p))
                @test isapprox(J, p, p2; atol = 1.0e-6)
            end
        end
        # an angle just below π in both orientations, in a coordinate plane and in another plane
        Qp = LieGroups.Test.rotation_matrix(4, 3, 1, π / 5) * LieGroups.Test.rotation_matrix(4, 4, 2, π / 7)
        for θ in (π - 1.0e-9, -(π - 1.0e-9)), Q in (I, Qp)
            Xθ = Q * [0.0 -θ 0.0 0.0; θ 0.0 0.0 0.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0] * Q'
            @test isapprox(log(J, Q * LieGroups.Test.rotation_matrix(4, 2, 1, θ) * Q'), Xθ; atol = 1.0e-12)
        end
    end
    @testset "is_point on a Lie algebra: the positional Boolean and values of other types" begin
        𝔥 = LieAlgebra(SpecialOrthogonalGroup(3))
        Xn = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 1.0] # not skew-symmetric
        # the positional Boolean is the shorthand of ManifoldsBase for error = :error
        @test_throws DomainError is_point(𝔥, Xn, true)
        # coordinates are no element of 𝔰𝔬(3), as is_point on the group reports for points
        @test !is_point(𝔥, [1.0, 2.0, 3.0])
        @test_throws DomainError is_point(𝔥, [1.0, 2.0, 3.0]; error = :error)
        @test is_point(𝔥, hat(𝔥, [1.0, 2.0, 3.0]); error = :error)
    end

    @testset "StaticArrays.jl specializations" begin
        G = SpecialOrthogonalGroup(3)
        g1 = SMatrix{3, 3}(LieGroups.Test.rotation_matrix(3, 2, 1, π / 8) * LieGroups.Test.rotation_matrix(3, 3, 1, π / 4))
        g2 = SMatrix{3, 3}(LieGroups.Test.rotation_matrix(3, 3, 1, π / 4) * LieGroups.Test.rotation_matrix(3, 3, 2, π / 8))
        X = log(G, g1, g2)
        @test X isa SMatrix{3, 3, Float64, 9}
        @test X ≈ log(G.manifold, g1, g2)
    end
    @testset "Lie algebra elements with complex entries" begin
        # skew-Hermitian, so in the Lie algebra of U(3), but not real, so not in the one of SO(3)
        Xu = [0.1im 1.0 0.0; -1.0 0.1im 0.0; 0.0 0.0 0.1im]
        @test !is_point(LieAlgebra(SpecialOrthogonalGroup(3)), Xu)
        @test is_point(LieAlgebra(UnitaryGroup(3)), Xu)
    end

    @testset "Retraction and vector transport passthrough" begin
        G = SpecialOrthogonalGroup(2)
        M = base_manifold(G)
        𝔤 = LieAlgebra(G)
        g = 1 / sqrt(2) * [1.0 1.0; -1.0 1.0]
        h = [0.0 -1.0; 1.0 0.0]
        X = [0.0 -0.23; 0.23 0.0]
        drm = BaseManifoldRetraction(default_retraction_method(M))
        dirm = BaseManifoldInverseRetraction(default_inverse_retraction_method(M))
        dvm = BaseManifoldVectorTransportMethod(default_vector_transport_method(M))
        k = retract(G, g, X, drm)
        @test is_point(G, k; error = :error)
        k2 = similar(k)
        retract!(G, k2, g, X, drm)
        @test isapprox(G, k, k2)
        # the default retraction of the rotations is the exponential map
        @test isapprox(G, k, exp(G, g, X))

        Y = inverse_retract(G, g, k, dirm)
        @test is_point(𝔤, Y; error = :error)
        @test isapprox(𝔤, X, Y)
        Y2 = similar(Y)
        inverse_retract!(G, Y2, g, k, dirm)
        @test isapprox(𝔤, Y, Y2)

        Z = vector_transport_to(G, g, X, h, dvm)
        @test is_point(𝔤, Z; error = :error)
        # SO(2) is Abelian, so the parallel transport keeps the Lie algebra element
        @test isapprox(𝔤, Z, X)

        Z2 = similar(Z)
        vector_transport_to!(G, Z2, g, X, h, dvm)
        @test isapprox(G, g, Z2, Z)
    end
end
