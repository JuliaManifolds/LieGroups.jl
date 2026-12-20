using LieGroups, Test, ManifoldsBase, Random, RecursiveArrayTools, LinearAlgebra

@testset "Generic product Lie group" begin
    G = TranslationGroup(2) × TranslationGroup(2)
    g, h = ArrayPartition([1.0, 0.0], [0.0, 3.0]), ArrayPartition([0.0, 1.0], [2.0, 0.0])
    X, Y = ArrayPartition([0.0, 0.1], [0.2, 0.0]), ArrayPartition([0.1, 0.2], [0.0, 0.3])

    properties = Dict(
        :Name => "The Product Manifold",
        :Rng => Random.MersenneTwister(),
        :Points => [g, h],
        :Vectors => [X, Y],
        :Functions => [
            compose,
            conjugate,
            diff_conjugate,
            diff_inv,
            diff_left_compose,
            diff_right_compose,
            exp,
            hat,
            inv,
            inv_left_compose,
            inv_right_compose,
            is_identity,
            jacobian_exp,
            lie_bracket,
            log,
            rand,
            show,
            vee,
        ],
    )
    @test LieGroups.submanifold_components(G, Identity(G)) === (Identity{AdditionGroupOperation}(), Identity{AdditionGroupOperation}())
    @test (@inferred identity_element(G, typeof(g))) == ArrayPartition([0.0, 0.0], [0.0, 0.0])
    expectations = Dict(
        :repr => "ProductLieGroup(TranslationGroup(2; field=ℝ), TranslationGroup(2; field=ℝ))",
        # both factors are flat and Abelian, so the Jacobian of exp is the identity
        :jacobian_exp => Matrix{Float64}(LinearAlgebra.I, 4, 4),
    )
    LieGroups.Test.test_lie_group(G, properties, expectations)
    @testset "Identity in the in-place functions" begin
        # the identity of a translation group is zero: c_e(h) = h, c_g(e) = e, exp_e(X) = X, log_e(h) = h
        e = Identity(G)
        @test conjugate!(G, zero(g), e, h) == h
        @test conjugate!(G, copy(g), g, e) == zero(g)
        @test exp!(G, zero(g), e, X) == X
        @test log!(G, zero(X), e, h) == h
    end
    @testset "jacobian_exp is block-diagonal over the factors" begin
        B = DefaultLieAlgebraOrthogonalBasis()
        # a product with curvature: SO(3) × SE(2) (right variant)
        Gc = SpecialOrthogonalGroup(3) × SpecialEuclideanGroup(2; variant = :right)
        𝔤c = LieAlgebra(Gc)
        Xcc = [0.3, -0.2, 0.5, 0.7, -0.4, 0.6]
        Xt = hat(𝔤c, Xcc)
        Jc = jacobian_exp(Gc, Xt)
        @test size(Jc) == (6, 6)
        # off-diagonal coupling blocks vanish
        @test iszero(Jc[1:3, 4:6])
        @test iszero(Jc[4:6, 1:3])
        # diagonal blocks equal each factor's own jacobian_exp
        Gc1 = SpecialOrthogonalGroup(3)
        Xc1 = hat(LieAlgebra(Gc1), Xcc[1:3])
        @test isapprox(Jc[1:3, 1:3], jacobian_exp(Gc1, Xc1))
        Gc2 = SpecialEuclideanGroup(2; variant = :right)
        Xc2 = hat(LieAlgebra(Gc2), Xcc[4:6])
        @test isapprox(Jc[4:6, 4:6], jacobian_exp(Gc2, Xc2))
        # mutating matches allocating
        Jc2 = copy(Jc)
        jacobian_exp!(Gc, Jc2, Xt, B)
        @test isapprox(Jc, Jc2)
    end
    @testset "is_flat and injectivity_radius from the factors" begin
        # flat exactly when every factor is: SE(2) is flat, SE(3) is not
        @test is_flat(SpecialEuclideanGroup(2) × SpecialEuclideanGroup(2))
        @test !is_flat(SpecialEuclideanGroup(2) × SpecialEuclideanGroup(3))
        # the exponential of each Heisenberg group is a diffeomorphism
        @test injectivity_radius(HeisenbergGroup(1) × HeisenbergGroup(2)) == Inf
    end
    @testset "show of a nested product" begin
        H = ProductLieGroup(TranslationGroup(2), SpecialOrthogonalGroup(2) × TranslationGroup(3))
        @test repr(H) == "ProductLieGroup(TranslationGroup(2; field=ℝ), ProductLieGroup(SpecialOrthogonalGroup(2), TranslationGroup(3; field=ℝ)))"
    end
    @testset "push forward and pull back per component" begin
        # SO(2) keeps tangent vectors in its Lie algebra, GL(2) represents them at g as gX
        Gm = SpecialOrthogonalGroup(2) × GeneralLinearGroup(2)
        gm = ArrayPartition([0.0 -1.0; 1.0 0.0], [2.0 1.0; 0.0 1.0])
        Xm = ArrayPartition([0.0 -0.3; 0.3 0.0], [0.1 -0.3; 0.2 0.4])
        Vm = ArrayPartition([0.0 -0.3; 0.3 0.0], [2.0 1.0; 0.0 1.0] * [0.1 -0.3; 0.2 0.4])
        @test push_forward_tangent(Gm, gm, Xm) ≈ Vm
        @test pull_back_tangent(Gm, gm, Vm) ≈ Xm
    end
    @testset "A small additional size check" begin
        @test ManifoldsBase.check_size(G, Identity(G)) === nothing
        @test ManifoldsBase.check_size(G, Identity(G), X) === nothing
        @test ManifoldsBase.check_size(G, Identity(MatrixMultiplicationGroupOperation())) isa DomainError
        # the size and point checks of the group itself, which is_point does not pass through
        @test ManifoldsBase.check_size(G, g) === nothing
        @test ManifoldsBase.check_size(G, g, X) === nothing
        @test ManifoldsBase.check_point(G, g) === nothing
    end
    @testset "The product constructor is inferred" begin
        @test manifold_dimension(@inferred ProductLieGroup(TranslationGroup(3), TranslationGroup(1))) == 4
    end
    @testset "Product Operation generators" begin
        G = LieGroups.Test.DummyLieGroup()
        G2 = G × G
        @test ProductLieGroup(G2) === G2 #Product groups are not “wrapped twice”
        op = LieGroups.Test.DummyOperation()
        op2 = LieGroups.Test.DummySecondOperation()
        O1 = op × op2
        O2 = op2 × op
        @test (O1 × op) == (op × O2)
        @test (O1 × O2) == (op × op2 × op2 × op)
        @test O1[1] == op
        @test O1[2] == op2
        @test O1[:] == (op, op2)
        @test O1[:] == LieGroups.submanifold_components(G2, O1)
    end
    @testset "× splats" begin
        G = LieGroups.Test.DummyLieGroup()
        G2 = G × G
        G3 = G × G × G
        H = G × G × G × G
        # one or two products in cross -> splat.
        @test G3 × G == H
        @test G × G3 == H
        @test G2 × G2 == H
        # Check constructor for more than 2 Lie groups
        @test ProductLieGroup(G, G, G, G) == H
    end
    @testset "hat keeps the number types of the factors and of the coordinates" begin
        𝔥 = LieAlgebra(CircleGroup() × TranslationGroup(2))
        @test is_point(𝔥, hat(𝔥, [0.1, 0.2, 0.3]))
        𝔨 = LieAlgebra(SpecialOrthogonalGroup(2) × TranslationGroup(2))
        @test eltype(hat(𝔨, big.([0.1, 0.2, 0.3]))) == BigFloat
    end
end
