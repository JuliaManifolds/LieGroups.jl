using LieGroups, Test, ManifoldsBase, Random, LinearAlgebra

@testset "Generic power Lie group" begin
    M = LieGroups.Test.DummyManifold()
    op = LieGroups.Test.DummyOperation()
    G = LieGroup(M, op)
    pG = G^2
    # a tuple of sizes gives the power Lie group, as M^(2, 3) gives the power manifold
    @test G^(2, 3) == PowerLieGroup(G, 2, 3)

    properties1 = Dict(:Name => "The generic Power Manifold", :Functions => [show])
    expectations1 = Dict(
        :repr => "PowerLieGroup(LieGroup(LieGroups.Test.DummyManifold(), LieGroups.Test.DummyOperation()), 2)",
    )
    LieGroups.Test.test_lie_group(pG, properties1, expectations1)

    # Explicit one to test element-wise methods
    pG2 = PowerLieGroup(TranslationGroup(2), NestedPowerRepresentation(), 2)
    g, h = [[1.0, 0.0], [0.0, 3.0]], [[0.0, 1.0], [2.0, 0.0]]
    X, Y = [[0.0, 0.1], [0.2, 0.0]], [[0.1, 0.2], [0.0, 0.3]]
    @testset "Coordinate promotion preserves nested storage" begin
        c = BigFloat[1, 2, 3, 4]
        Z = get_vector(pG2, g, c, DefaultLieAlgebraOrthogonalBasis())
        @test Z isa Vector{Vector{BigFloat}}
        @test Z == [c[1:2], c[3:4]]
    end
    @testset "convenience access" begin
        @test g[pG2, 1] === g[1]
    end
    @testset "show names parameter=:type" begin
        pG3 = PowerLieGroup(TranslationGroup(2), 2; parameter = :type)
        @test repr(pG3) == "PowerLieGroup(TranslationGroup(2; field=ℝ), 2; parameter=:type)"
    end

    properties2 = Dict(
        :Name => "The generic nested Power Manifold",
        :Points => [g, h],
        :Vectors => [X, Y],
        :Rng => Random.MersenneTwister(),
        :Functions => [
            adjoint,
            compose, conjugate,
            diff_conjugate, diff_inv, diff_left_compose, diff_right_compose,
            exp,
            hat,
            inv, inv_left_compose, inv_right_compose, is_identity,
            jacobian_exp,
            lie_bracket, log,
            rand,
            show,
            vee,
        ],
    )
    expectations2 = Dict(
        :repr => "PowerLieGroup(TranslationGroup(2; field=ℝ), NestedPowerRepresentation(), 2)",
        # TranslationGroup(2)² is flat and Abelian, so the Jacobian of exp is the identity
        :jacobian_exp => Matrix{Float64}(LinearAlgebra.I, 4, 4),
    )
    LieGroups.Test.test_lie_group(pG2, properties2, expectations2)
    @testset "At the identity each factor receives its identity" begin
        PP = PowerLieGroup(PowerLieGroup(TranslationGroup(2), NestedPowerRepresentation(), 2), NestedPowerRepresentation(), 2)
        hh = [[[1.0, 0.0], [0.0, 3.0]], [[0.0, 1.0], [2.0, 0.0]]]
        XX = [[[0.0, 0.1], [0.2, 0.0]], [[0.1, 0.2], [0.0, 0.3]]]
        # on a translation group both differentials are the identity map
        Z = [[zeros(2), zeros(2)], [zeros(2), zeros(2)]]
        @test diff_left_compose!(PP, Z, Identity(PP), hh, XX) == XX
        Z = [[zeros(2), zeros(2)], [zeros(2), zeros(2)]]
        @test diff_right_compose!(PP, Z, Identity(PP), hh, XX) == XX
    end
    @testset "Identity in the element-wise in-place functions" begin
        # the identity of a translation group is zero: c_e(h) = h, c_g(e) = e, exp_e(X) = X, log_e(h) = h, dρ_e = id
        e = Identity(pG2)
        @test conjugate!(pG2, zero.(g), e, h) == h
        @test conjugate!(pG2, copy.(g), g, e) == zero.(g)
        @test exp!(pG2, zero.(g), e, X) == X
        @test log!(pG2, zero.(X), e, h) == h
        @test diff_left_compose!(pG2, zero.(X), g, e, X) == X
    end
    @testset "jacobian_exp is block-diagonal for components" begin
        B = DefaultLieAlgebraOrthogonalBasis()
        Gp = PowerLieGroup(SpecialOrthogonalGroup(3), NestedPowerRepresentation(), 2)
        𝔤p = LieAlgebra(Gp)
        Xcc = [0.3, -0.2, 0.5, 0.7, -0.4, 0.6]
        Xt = hat(𝔤p, Xcc)
        Jp = jacobian_exp(Gp, Xt)
        @test size(Jp) == (6, 6)
        # off-diagonal blocks
        @test iszero(Jp[1:3, 4:6])
        @test iszero(Jp[4:6, 1:3])
        # diagonal blocks equal the base group's own jacobian_exp
        G1 = SpecialOrthogonalGroup(3)
        @test isapprox(Jp[1:3, 1:3], jacobian_exp(G1, hat(LieAlgebra(G1), Xcc[1:3])))
        @test isapprox(Jp[4:6, 4:6], jacobian_exp(G1, hat(LieAlgebra(G1), Xcc[4:6])))
        Jp2 = copy(Jp)
        jacobian_exp!(Gp, Jp2, Xt, B)
        @test isapprox(Jp, Jp2)
    end
    @testset "is_flat and injectivity_radius from the factor" begin
        # flat exactly when the factor is: SE(2) is flat, SE(3) is not
        @test is_flat(SpecialEuclideanGroup(2)^3)
        @test !is_flat(PowerLieGroup(SpecialEuclideanGroup(3), NestedPowerRepresentation(), 2))
        # the exponential of the Heisenberg group is a diffeomorphism
        @test injectivity_radius(HeisenbergGroup(1)^2) == Inf
    end
    @testset "push forward and pull back per component" begin
        # GL(2) represents tangent vectors at g as gX
        Gq = PowerLieGroup(GeneralLinearGroup(2), NestedPowerRepresentation(), 2)
        gq = [[2.0 1.0; 0.0 1.0], [1.0 0.0; 1.0 3.0]]
        Xq = [[0.1 -0.3; 0.2 0.4], [0.0 0.5; -0.2 0.1]]
        Vq = [gq[1] * Xq[1], gq[2] * Xq[2]]
        @test push_forward_tangent(Gq, gq, Xq) ≈ Vq
        @test pull_back_tangent(Gq, gq, Vq) ≈ Xq
        # in the default array representation, SO(3) keeps tangent vectors in its Lie algebra
        Pa = SpecialOrthogonalGroup(3)^2
        ga = cat([0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]; dims = 3)
        Xa = cat([0.0 -0.3 0.2; 0.3 0.0 -0.1; -0.2 0.1 0.0], zeros(3, 3); dims = 3)
        @test push_forward_tangent!(Pa, zeros(3, 3, 2), ga, Xa) == Xa
        @test pull_back_tangent!(Pa, zeros(3, 3, 2), ga, Xa) == Xa
    end
    @testset "Element-wise functions read one factor at a time" begin
        H = SpecialOrthogonalGroup(3)
        PH = H^2
        r1 = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0] # rotation by π/2 around the z-axis
        r2 = [1.0 0.0 0.0; 0.0 0.0 -1.0; 0.0 1.0 0.0] # rotation by π/2 around the x-axis
        ga, ha = cat(r1, r2; dims = 3), cat(r2, r1; dims = 3)
        Xa = cat([0.0 -π / 2 0.0; π / 2 0.0 0.0; 0.0 0.0 0.0], [0.0 0.0 0.0; 0.0 0.0 -π / 2; 0.0 π / 2 0.0]; dims = 3)
        @test isapprox(compose(PH, ga, ha), cat(r1 * r2, r2 * r1; dims = 3))
        @test isapprox(inv(PH, ga), cat(transpose(r1), transpose(r2); dims = 3))
        @test isapprox(identity_element(PH), cat(Matrix{Float64}(I, 3, 3), Matrix{Float64}(I, 3, 3); dims = 3))
        @test isapprox(log(PH, ga), Xa)
        @test isapprox(exp(PH, Xa), ga)
        @test is_vector(PH, ga, Xa)
        # the size checks of the group itself, which is_point and is_vector do not pass through
        @test ManifoldsBase.check_size(PH, ga) === nothing
        @test ManifoldsBase.check_size(PH, ga, Xa) === nothing
        # a factor without a representation size, with affine matrices as points
        PSE = PowerLieGroup(SpecialEuclideanGroup(2), NestedPowerRepresentation(), 2)
        m1 = [0.0 -1.0 1.0; 1.0 0.0 0.0; 0.0 0.0 1.0] # rotation by π/2, translation by (1, 0)
        m2 = [1.0 0.0 0.0; 0.0 1.0 2.0; 0.0 0.0 1.0] # translation by (0, 2)
        @test isapprox(compose(PSE, [m1, m2], [m2, m1]), [m1 * m2, m2 * m1])
    end
    @testset "Special cases with identity" begin
        e = Identity(pG)
        @test ManifoldsBase.check_size(pG, e) == nothing
        eF = Identity(AdditionGroupOperation())
        @test ManifoldsBase.check_size(pG, eF) isa DomainError
    end
    @testset "hat and vee use the Lie algebra basis of the factor" begin
        H = SpecialLinearGroup(2)
        PH = PowerLieGroup(H, NestedPowerRepresentation(), 2)
        𝔥, 𝔭 = LieAlgebra(H), LieAlgebra(PH)
        c = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
        Xs = [hat(𝔥, c[1:3]), hat(𝔥, c[4:6])]
        @test all(isapprox.(hat(𝔭, c), Xs))
        Zs = [zeros(2, 2), zeros(2, 2)]
        hat!(𝔭, Zs, c)
        @test all(isapprox.(Zs, Xs))
        @test isapprox(vee(𝔭, Xs), c)
    end
end
