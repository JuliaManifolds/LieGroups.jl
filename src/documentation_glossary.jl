#
# Lie groups Glossary
# ===
#
# This file collects
# * LaTeX snippets
# * math formulae
# * Variable names
# * links
# * notes
#
# to keep naming, notation, and formatting in a unified way

# generate Glossary for LieGroups.jl
Glossaries.@Glossary()
# Set a glossary for LieGroups.jl
_glossary = Glossaries.Glossary()
# Set this as the current glossary for this module
current_glossary!(_glossary)

# ---
# LaTeX
# Define LaTeX shortcuts
_glossary[:LaTeX] = Glossaries.Glossary()
_glossary_tex_terms = _glossary[:LaTeX]
__tex_formatter = Glossaries.Math()
_tex(args...; kwargs...) = __tex_formatter(_glossary_tex_terms, args...; kwargs...)
# Keep the entries in alphabetical order; letters that differ only in case go lowercase first.
Glossaries.define!(
    _glossary_tex_terms, :aligned, :math,
    (lines...) -> raw"\begin{aligned} " * join(lines, raw"\\ ") * raw"\end{aligned}",
)
Glossaries.define!(_glossary_tex_terms, :big, :math, raw"\big")
Glossaries.define!(_glossary_tex_terms, :Big, :math, raw"\Big")
Glossaries.define!(_glossary_tex_terms, :bigl, :math, raw"\bigl")
Glossaries.define!(_glossary_tex_terms, :Bigl, :math, raw"\Bigl")
Glossaries.define!(_glossary_tex_terms, :bigr, :math, raw"\bigr")
Glossaries.define!(_glossary_tex_terms, :Bigr, :math, raw"\Bigr")
Glossaries.define!(_glossary_tex_terms, :Cal, :math, (letter) -> raw"\mathcal " * "$letter")
Glossaries.define!(_glossary_tex_terms, :cos, :math, raw"\cos")
Glossaries.define!(_glossary_tex_terms, :def, :math, raw"\coloneqq")
Glossaries.define!(_glossary_tex_terms, :exp, :math, raw"\exp")
Glossaries.define!(_glossary_tex_terms, :frac, :math, (a, b) -> raw"\frac" * "{$a}{$b}")
Glossaries.define!(_glossary_tex_terms, :frak, :math, (letter) -> raw"\mathfrak " * "$letter")
Glossaries.define!(_glossary_tex_terms, :l, :math, "") # lazy fallback for sets
Glossaries.define!(_glossary_tex_terms, :log, :math, raw"\log")
Glossaries.define!(
    _glossary_tex_terms, :norm, :math, (term; index = "") -> raw"\lVert" * " $term " * raw"\rVert" * "_{$index}"
)
Glossaries.define!(
    _glossary_tex_terms, :pmatrix, :math,
    (lines...) -> raw"\begin{pmatrix} " * join(lines, raw"\\ ") * raw"\end{pmatrix}",
)
Glossaries.define!(_glossary_tex_terms, :qquad, :math, raw"\qquad")
Glossaries.define!(_glossary_tex_terms, :quad, :math, raw"\quad")
Glossaries.define!(_glossary_tex_terms, :r, :math, "") # lazy fallback for sets
Glossaries.define!(_glossary_tex_terms, :rm, :math, (letter) -> raw"\mathrm" * "{$letter}")
Glossaries.define!(
    _glossary_tex_terms, :Set, :math,
    (content, size = "") ->
    _tex(Symbol("$(size)l")) *
        raw"\{ " *
        "$(content)" *
        _tex(Symbol("$(size)r")) *
        raw" \}",
)
Glossaries.define!(
    _glossary_tex_terms, :SetDef, :math,
    (elem, cond, size = "") ->
    _tex(
        :Set,
        elem * raw"\ " * (isempty(size) ? "" : _tex(Symbol(size))) * raw"|\ " * "$(cond)",
        size,
    ),
)
Glossaries.define!(_glossary_tex_terms, :sin, :math, raw"\sin")
Glossaries.define!(_glossary_tex_terms, :sqrt, :math, (term) -> raw"\sqrt" * "{$term}")
Glossaries.define!(_glossary_tex_terms, :sum, :math, raw"\sum")
Glossaries.define!(_glossary_tex_terms, :text, :math, (text) -> raw"\text" * "{$(text)}")
Glossaries.define!(_glossary_tex_terms, :transp, :math, raw"\mathrm{T}")
Glossaries.define!(_glossary_tex_terms, :vec, :math, (v) -> raw"\mathbf" * "{$v}")

#
# ---
# Links that might be nice to be kept generic
# Collect short forms for links, especially Interdocs ones.
_glossary[:Link] = Glossaries.Glossary()
_glossary_links = _glossary[:Link]
__link_formatter = Glossaries.Plain(:link)
_link(args...; kwargs...) = __link_formatter(_glossary_links, args...; kwargs...)

Glossaries.define!(
    _glossary_links, :AbstractManifold, :link,
    "[`AbstractManifold`](@extref `ManifoldsBase.AbstractManifold`)",
)
Glossaries.define!(
    _glossary_links, :isapprox, :link,
    "[`isapprox`](@extref `Base.isapprox-Tuple{AbstractManifold, Any, Any, Any}`)",
)
Glossaries.define!(
    _glossary_links, :ManifoldsBase, :link,
    "[`ManifoldsBase.jl`](https://juliamanifolds.github.io/ManifoldsBase.jl/)",
)
Glossaries.define!(_glossary_links, :TangentSpace, :link, "[`TangentSpace`](@extref `ManifoldsBase.TangentSpace`)")
Glossaries.define!(
    _glossary_links, :zero_vector, :link,
    "[`zero_vector`](@extref `ManifoldsBase.zero_vector-Tuple{AbstractManifold, Any}`)",
)

#
# ---
# Mathematics and semantic symbols
# :math the symbol,
# :description the description
_glossary[:Math] = Glossaries.Glossary()
_glossary_math_terms = _glossary[:Math]
__math_formatter = Glossaries.Math()
_math(args...; kwargs...) = __math_formatter(_glossary_math_terms, args...; kwargs...)
# Keep the entries in alphabetical order; letters that differ only in case go lowercase first,
# and the entries named by a symbol go last.
Glossaries.define!(_glossary_math_terms, :act, :math, () -> _math(:GroupAction))
Glossaries.define!(_glossary_math_terms, :Ad, :math, () -> _math(:Adjoint))
Glossaries.define!(_glossary_math_terms, :Adjoint, :math, raw"\mathrm{Ad}")
Glossaries.define!(_glossary_math_terms, :Adjoint, :description, "the adjoint operation")
Glossaries.define!(_glossary_math_terms, :d, :math, raw"\mathrm{d}")
Glossaries.define!(_glossary_math_terms, :d, :description, "the Lie algebra derivative operator")
Glossaries.define!(_glossary_math_terms, :D, :math, raw"\mathrm{D}")
Glossaries.define!(_glossary_math_terms, :D, :description, "the derivative operator")
Glossaries.define!(_glossary_math_terms, :e, :math, _tex(:rm, "e"))
Glossaries.define!(_glossary_math_terms, :G, :math, (; G = "G") -> _math(:LieGroup; G = G))
Glossaries.define!(_glossary_math_terms, :GroupAction, :math, "⋅")
Glossaries.define!(_glossary_math_terms, :GroupAction, :description, "a Lie Group Action")
Glossaries.define!(_glossary_math_terms, :GroupOp, :math, "∘")
Glossaries.define!(_glossary_math_terms, :GroupOp, :description, "the Lie Group operation")
Glossaries.define!(_glossary_math_terms, :i, :math, _tex(:rm, "i"))
Glossaries.define!(_glossary_math_terms, :LieAlgebra, :math, (; g = "g") -> _tex(:frak, g))
Glossaries.define!(_glossary_math_terms, :LieAlgebra, :description, "the Lie algebra")
Glossaries.define!(_glossary_math_terms, :LieGroup, :math, (; G = "G") -> _tex(:Cal, G))
Glossaries.define!(_glossary_math_terms, :LieGroup, :description, "the Lie Group")
Glossaries.define!(_glossary_math_terms, :M, :math, (; M = "M") -> _math(:Manifold; M = M))
Glossaries.define!(_glossary_math_terms, :Manifold, :math, (; M = "M") -> _tex(:Cal, M))
Glossaries.define!(_glossary_math_terms, :Manifold, :description, "the Riemannian manifold")
Glossaries.define!(_glossary_math_terms, :mapsto, :math, raw"\mapsto")
Glossaries.define!(_glossary_math_terms, :O, :math, _tex(:rm, "O"))
Glossaries.define!(_glossary_math_terms, :O, :description, "the orthogonal group")
Glossaries.define!(_glossary_math_terms, :rightarrow, :math, raw"\rightarrow")
Glossaries.define!(_glossary_math_terms, :se, :math, _tex(:frak, "se"))
Glossaries.define!(_glossary_math_terms, :se, :description, "the Lie algebra of the special Euclidean group")
Glossaries.define!(_glossary_math_terms, :SE, :math, _tex(:rm, "SE"))
Glossaries.define!(_glossary_math_terms, :SE, :description, "the special Euclidean group")
Glossaries.define!(_glossary_math_terms, :sl, :math, _tex(:frak, "sl"))
Glossaries.define!(_glossary_math_terms, :sl, :description, "the Lie algebra of the special linear group")
Glossaries.define!(_glossary_math_terms, :SL, :math, _tex(:rm, "SL"))
Glossaries.define!(_glossary_math_terms, :SL, :description, "the special linear group")
Glossaries.define!(_glossary_math_terms, :so, :math, _tex(:frak, "so"))
Glossaries.define!(_glossary_math_terms, :so, :description, "the Lie algebra of the special orthogonal group")
Glossaries.define!(_glossary_math_terms, :SO, :math, _tex(:rm, "SO"))
Glossaries.define!(_glossary_math_terms, :SO, :description, "the special orthogonal group")
Glossaries.define!(_glossary_math_terms, :sp, :math, _tex(:frak, "sp"))
Glossaries.define!(_glossary_math_terms, :sp, :description, "the Lie algebra of the real symplectic group")
Glossaries.define!(_glossary_math_terms, :Sp, :math, _tex(:rm, "Sp"))
Glossaries.define!(_glossary_math_terms, :Sp, :description, "the real symplectic group")
Glossaries.define!(_glossary_math_terms, :SU, :math, _tex(:rm, "SU"))
Glossaries.define!(_glossary_math_terms, :SU, :description, "the special unitary group")
Glossaries.define!(_glossary_math_terms, :t, :math, _tex(:frak, "t"))
Glossaries.define!(_glossary_math_terms, :t, :description, "the Lie algebra of the translation group")
Glossaries.define!(_glossary_math_terms, :T, :math, _tex(:Cal, "T"))
Glossaries.define!(_glossary_math_terms, :T, :description, "the translation group")
Glossaries.define!(_glossary_math_terms, :u, :math, _tex(:frak, "u"))
Glossaries.define!(_glossary_math_terms, :u, :description, "the Lie Algebra of the unitary group")
Glossaries.define!(_glossary_math_terms, :U, :math, _tex(:rm, "U"))
Glossaries.define!(_glossary_math_terms, :U, :description, "the unitary group")
Glossaries.define!(_glossary_math_terms, :∘, :math, () -> _math(:GroupOp))
Glossaries.define!(_glossary_math_terms, :⋅, :math, () -> _math(:GroupAction))
Glossaries.define!(_glossary_math_terms, :𝔤, :math, (; g = "g") -> _math(:LieAlgebra; g = g))

#
# ---
# Notes
_glossary[:Note] = Glossaries.Glossary()
_glossary_notes = _glossary[:Note]
__note_formatter = Glossaries.Plain(:note)
_note(args...; kwargs...) = __note_formatter(_glossary_notes, args...; kwargs...)

Glossaries.define!(
    _glossary_notes, :LeftInverseActionIsRight, :note,
    """
    ```math
    τ_g(τ_h(p))
    = σ_{g^{-1}}(σ_{h^{-1}}(p))
    = σ_{g^{-1}h^{-1}}(p)
    = σ_{(hg)^{-1}}(p)
    = τ_{hg}(p).
    ```
    """,
)

Glossaries.define!(
    _glossary_notes, :RightInverseActionIsLeft, :note,
    """
    ```math
    σ_g(σ_h(p))
    = τ_{g^{-1}}(τ_{h^{-1}}(p))
    = τ_{h^{-1}g^{-1}}(p)
    = τ_{(gh)^{-1}}(p)
    = σ_{gh}(p).
    ```
    """,
)
