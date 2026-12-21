using JET, LieGroups, Test
# JET analyses an extension only when it is given the module of that extension:
# load every package LieGroups has an extension for (`Test` is loaded already)
using RecursiveArrayTools

@testset "JET.jl" begin
    # only on released Julia versions, JET follows the compiler closely
    if isempty(VERSION.prerelease)
        JET.test_package(LieGroups; target_modules = (LieGroups,))
        for name in (:LieGroupsRecursiveArrayToolsExt, :LieGroupsTestExt)
            ext = Base.get_extension(LieGroups, name)
            JET.test_package(ext; target_modules = (ext,))
        end
    end
end
