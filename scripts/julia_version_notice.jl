# scripts/julia_version_notice.jl -- the message for users who still run flexOPT with Julia 1.12.
# Included by scripts/install_notebook_kernel.jl, which does not load flexOPT (`using flexOPT` has its own
# warning, in src/flexOPT.jl). Prints nothing with Julia 1.13.

function juliaVersionNotice(version::VersionNumber = VERSION)
    version < v"1.13-" || return false
    @warn """
    flexOPT is moving to Julia 1.13, and Julia $(version.major).$(version.minor) will no longer be supported.
    This version still works for now. To update without touching your present installation:

        julia scripts/update_julia.jl --dry-run     shows the steps
        julia scripts/update_julia.jl               does them, after asking you
    """ _module = nothing _file = nothing _line = nothing
    return true
end
