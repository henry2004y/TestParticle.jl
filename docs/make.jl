using Documenter, DocumenterVitepress
using TestParticle
using SHA: sha256, bytes2hex

using Literate

DocMeta.setdocmeta!(
    TestParticle,
    :DocTestSetup,
    :(using TestParticle, BorisPushers, OrdinaryDiffEqVerner, StaticArrays);
    recursive = true,
)

const DOCTEST_ONLY = "doctest" in ARGS

const EXAMPLES_DIR = joinpath(@__DIR__, "examples")
const OUTPUT_DIR = joinpath(@__DIR__, "src")

if !DOCTEST_ONLY
    mkpath(OUTPUT_DIR)
    for category in ("drifts", "analytic", "applications", "features")
        mkpath(joinpath(OUTPUT_DIR, category))
    end

    cp(joinpath(EXAMPLES_DIR, "overview.md"), joinpath(OUTPUT_DIR, "overview.md"); force = true)
end

# Define orders manually
drifts_order = [
    "demo_ExB_drift.jl",
    "demo_curvature_gradient_B.jl",
    "demo_magnetic_drift.jl",
    "demo_drift_relation.jl",
    "demo_gravity_drift.jl",
    "demo_polarization_drift.jl",
    "demo_FLR.jl",
]

analytic_order = [
    "demo_Buniform_Ezero.jl",
    "demo_electron_proton.jl",
    "demo_currentsheet.jl",
    "demo_magneticmirror.jl",
    "demo_magneticbottle.jl",
    "demo_adiabatic_periods.jl",
    "demo_adiabatic_acceleration.jl",
    "demo_proton_dipole.jl",
    "demo_earth_gravity.jl",
    "demo_analytic_magnetosphere.jl",
    "demo_relativity_comparison.jl",
    "demo_tokamak_coil.jl",
    "demo_tokamak_profile.jl",
    "demo_spherical.jl",
    "demo_x_line.jl",
    "demo_zpinch.jl",
]

applications_order = [
    "demo_shock.jl",
    "demo_shock_drift.jl",
    "demo_shock_phase_space.jl",
    "demo_steady_phase_space.jl",
    "demo_fermi_foreshock.jl",
    "demo_compound_foreshock.jl",
    "demo_pseudoheating.jl",
    "demo_cosmicray.jl",
    "demo_gcr_cavity.jl",
    "demo_radiation.jl",
    "demo_mercury_radiation_belt.jl",
    "demo_gravitational_chaos.jl",
    "demo_batsrus_3dstructured.md",
]

features_order = [
    "demo_boris.jl",
    "demo_energy_conservation.jl",
    "demo_canonical.jl",
    "demo_accuracy.jl",
    "demo_adaptive_accuracy.jl",
    "demo_performance.jl",
    "demo_parallel_threads.md",
    "demo_parallel_distributed.md",
    "demo_interpolation.md",
    "demo_coevolution.jl",
    "demo_dimensionless.jl",
    "demo_unitful.md",
    "demo_ensemble.jl",
    "demo_distributions.jl",
    "demo_extrasaving.jl",
    "demo_flux.jl",
    "demo_gc.jl",
    "demo_hybrid.jl",
    "demo_neutral_collisions.jl",
    "demo_gpu.md",
    "demo_array.md",
    "demo_diskarray.jl",
    "demo_fieldlines.jl",
    "demo_current_loop.jl",
    "demo_store_ensemble.jl",
]

const FORCE_REBUILD = get(ENV, "DOCS_FORCE_REBUILD", "false") == "true"

if !DOCTEST_ONLY
    include(joinpath(@__DIR__, "wasm", "build_all.jl"))
    WasmDemos.build_all_wasm(
        joinpath(OUTPUT_DIR, "wasm_dist");
        force = FORCE_REBUILD,
    )
end

const EXAMPLES_CACHE_VERSION = "v2-code-fold"

function escape_html_text(s::AbstractString)
    return replace(
        s,
        '&' => "&amp;",
        '<' => "&lt;",
        '>' => "&gt;",
        '"' => "&quot;",
    )
end

"""
    fold_preprocess(content::String)

Convert `#!fold [label]` / `#!endfold` comment markers in Literate example scripts
into HTML sentinel comments wrapped in `@raw html` blocks so `fold_postprocess`
can wrap the rendered code blocks in collapsible `<details class="code-fold">` tags.
"""
function fold_preprocess(content::String)
    text = replace(content, "\r\n" => "\n")
    out = String[]
    in_fold = false

    for (lineno, line) in enumerate(split(text, '\n'; keepempty = true))
        m = match(r"^[ \t]*#!fold(?:\s+(.*?))?[ \t]*$", line)
        if m !== nothing
            in_fold && error("Nested `#!fold` marker at line $lineno")
            in_fold = true
            raw_label = m.captures[1]
            label = (raw_label === nothing || isempty(strip(raw_label))) ?
                "Show code" : strip(raw_label)
            push!(out, "")
            push!(out, "# ```@raw html")
            push!(out, "# <!--FOLD_START:$(label)-->")
            push!(out, "# ```")
            push!(out, "")
        elseif occursin(r"^[ \t]*#!endfold[ \t]*$", line)
            in_fold || error("Unmatched `#!endfold` marker at line $lineno")
            in_fold = false
            push!(out, "")
            push!(out, "# ```@raw html")
            push!(out, "# <!--FOLD_END-->")
            push!(out, "# ```")
            push!(out, "")
        else
            push!(out, line)
        end
    end

    in_fold && error("Unclosed `#!fold` marker at end of file")
    return join(out, "\n")
end

"""
    fold_postprocess(content::String)

Replace HTML fold sentinels emitted by `fold_preprocess` with Documenter
`@raw html` `<details class="code-fold">` blocks, hoisting any trailing generated
figures or Markdown tables outside `</details>` so visual outputs stay visible.
"""
function fold_postprocess(content::String)
    text = replace(content, "\r\n" => "\n")
    fold_re = r"```@raw html\n<!--FOLD_START:([^\n]*)-->\n```([\s\S]*?)```@raw html\n<!--FOLD_END-->\n```"
    img_re = r"(?:\n|^)(!\[[^\]]*\]\([^)]+\))[ \t]*$"
    tbl_re = r"(?:\n|^)(```@raw html\n<div class=\"markdown\">(?:(?!\n```(?:\n|$))[\s\S])*?</div>\n```)[ \t]*$"

    result = replace(
        text,
        fold_re => function (full)
            m = match(fold_re, full)
            title = escape_html_text(strip(m.captures[1]))
            body = strip(m.captures[2])
            hoisted = String[]

            while true
                mi = match(img_re, body)
                if mi !== nothing
                    pushfirst!(hoisted, mi.captures[1])
                    body = rstrip(body[1:prevind(body, mi.offset)])
                    continue
                end
                mt = match(tbl_re, body)
                if mt !== nothing
                    pushfirst!(hoisted, mt.captures[1])
                    body = rstrip(body[1:prevind(body, mt.offset)])
                    continue
                end
                break
            end

            inner = strip(body)
            parts = String[]
            if !isempty(inner)
                push!(
                    parts,
                    """```@raw html
                    <details class="code-fold">
                    <summary>$(title)</summary>
                    ```

                    $(inner)

                    ```@raw html
                    </details>
                    ```""",
                )
            end
            append!(parts, hoisted)
            return join(parts, "\n\n")
        end,
    )

    if occursin("<!--FOLD_START:", result) || occursin("<!--FOLD_END-->", result)
        error("Unprocessed fold sentinel remained after `fold_postprocess`")
    end
    return result
end

function process_examples(
        subdir::String, order::Vector{String};
        force_rebuild::Bool = FORCE_REBUILD
    )
    pages = String[]
    for filename in order
        src_path = joinpath(EXAMPLES_DIR, subdir, filename)
        out_dir = joinpath(OUTPUT_DIR, subdir)

        if endswith(filename, ".jl")
            name = replace(filename, ".jl" => ".md")
            md_path = joinpath(out_dir, name)
            hash_path = joinpath(out_dir, filename * ".sha256")
            current_hash = bytes2hex(
                sha256(vcat(Vector{UInt8}(EXAMPLES_CACHE_VERSION * "\0"), read(src_path)))
            )

            is_cached = !force_rebuild &&
                isfile(md_path) &&
                isfile(hash_path) &&
                read(hash_path, String) == current_hash

            if !is_cached
                @info "Generating $subdir/$filename"
                Literate.markdown(
                    src_path, out_dir;
                    flavor = Literate.DocumenterFlavor(),
                    preprocess = fold_preprocess,
                    postprocess = fold_postprocess,
                    execute = true,
                    credit = false,
                )
                write(hash_path, current_hash)
            end
            push!(pages, joinpath(subdir, name))
        elseif endswith(filename, ".md")
            cp(src_path, joinpath(out_dir, filename); force = true)
            push!(pages, joinpath(subdir, filename))
        end
    end
    return pages
end

base_pages = [
    "Home" => "index.md",
    "Tutorial" => [
        "Introduction" => "tutorial/introduction.md",
        "Numerical Methods" => "tutorial/numerical_methods.md",
        "Boris Pusher" => "tutorial/boris.md",
        "Guiding Center" => "tutorial/guiding_center.md",
        "Features Walkthrough" => "tutorial/features.md",
    ],
    "Performance" => "performance.md",
    "Python Wrapper" => "python_wrapper.md",
    "API" => "api.md",
    "Visualization" => "visualization.md",
]

pages = if DOCTEST_ONLY
    base_pages
else
    example_pages = [
        "Overview" => "overview.md",
        "Drifts" => process_examples("drifts", drifts_order),
        "Analytic Fields" => process_examples("analytic", analytic_order),
        "Applications" => process_examples("applications", applications_order),
        "Features" => process_examples("features", features_order),
    ]
    insert!(copy(base_pages), 3, "Examples" => example_pages)
end

makedocs(;
    modules = [TestParticle],
    authors = "Hongyang Zhou <hyzhou@umich.edu> and contributors",
    sitename = "TestParticle.jl",
    doctest = DOCTEST_ONLY ? :only : true,
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = "https://github.com/henry2004y/TestParticle.jl",
        devbranch = "master",
        devurl = "dev",
    ),
    pages,
    warnonly = [:missing_docs, :linkcheck],
)

if !DOCTEST_ONLY
    DocumenterVitepress.deploydocs(;
        repo = "github.com/henry2004y/TestParticle.jl",
        target = "build",
        devbranch = "master",
        branch = "gh-pages",
        push_preview = true,
    )
end
