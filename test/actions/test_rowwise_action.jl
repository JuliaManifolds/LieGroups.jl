using LieGroups, Test
using Manifolds: Euclidean, ℂ

@testset "Rowwise Actions" begin
    G = SpecialOrthogonalGroup(3)
    M = Euclidean(3, 3)
    cga = RowwiseGroupAction(LeftMultiplicationGroupAction())
    a = GroupAction(cga, G, M)
    s = 1 / sqrt(2)
    g = [1.0 0.0 0.0; 0.0 s -s; 0.0 s s]
    p = [1.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 2.0]
    gp = p * transpose(g)
    @test apply(a, g, p) ≈ gp
    q = similar(p)
    apply!(a, q, g, p)
    @test q ≈ gp
    X = [0.0 -3.0 2.0; 3.0 0.0 -1.0; -2.0 1.0 0.0]
    @test diff_group_apply(a, Identity(G), p, X) ≈ p * transpose(X)
    @test diff_group_apply!(a, q, Identity(G), copyto!(q, p), X) ≈ p * transpose(X)

    radd = GroupAction(RowwiseGroupAction(AdditionGroupAction()), TranslationGroup(2), Euclidean(3, 2))
    @test apply(radd, [1.0, 2.0], [1.0 4.0; 2.0 5.0; 3.0 6.0]) == [2.0 6.0; 3.0 7.0; 4.0 8.0]

    Gu = UnitaryGroup(2)
    au = GroupAction(cga, Gu, Euclidean(3, 2; field = ℂ))
    gu = [0.0 1.0im; 1.0im 0.0]
    pu = [1.0 2.0im; 3.0 4.0; 5.0im 6.0]
    @test apply(au, gu, pu) ≈ pu * transpose(gu)
    @test apply!(au, similar(pu), gu, pu) ≈ apply(au, gu, pu)
end
