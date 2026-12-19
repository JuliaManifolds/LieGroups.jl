using LieGroups, Test
using Manifolds: Euclidean

@testset "Columnwise Actions" begin
    G = SpecialOrthogonalGroup(3)
    M = Euclidean(3, 3)
    cga = ColumnwiseGroupAction(LeftMultiplicationGroupAction())
    a = GroupAction(cga, G, M)
    s = 1 / sqrt(2)
    g = [1.0 0.0 0.0; 0.0 s -s; 0.0 s s]
    p = [1.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 2.0]
    gp = g * p
    @test apply(a, g, p) ≈ gp
    q = similar(p)
    apply!(a, q, g, p)
    @test q ≈ gp
    X = [0.0 -3.0 2.0; 3.0 0.0 -1.0; -2.0 1.0 0.0]
    @test diff_group_apply(a, Identity(G), p, X) ≈ X * p
    cadd = GroupAction(ColumnwiseGroupAction(AdditionGroupAction()), TranslationGroup(3), Euclidean(3, 2))
    @test apply(cadd, [1.0, 2.0, 3.0], [1.0 4.0; 2.0 5.0; 3.0 6.0]) == [2.0 5.0; 4.0 7.0; 6.0 9.0]
end
