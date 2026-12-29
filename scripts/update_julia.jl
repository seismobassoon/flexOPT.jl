#!/usr/bin/env julia
#
# scripts/update_julia.jl -- move this copy of flexOPT from Julia 1.12 to Julia 1.13, safely.
#
#   julia scripts/update_julia.jl             explains each step and asks before starting
#   julia scripts/update_julia.jl --dry-run   only shows what would be done
#   julia scripts/update_julia.jl --yes       no question (cluster, batch job)
#   options: --full         run the full control benchmarks instead of the quick ones
#            --kernel       also install the Jupyter kernel for the new version
#            --set-default  also make the new version the default `julia` (never done otherwise)
#
# Runs with any Julia >= 1.10 and needs juliaup (https://github.com/JuliaLang/juliaup).
#
# What makes it safe:
#   * the new Julia is installed beside the old one; the old one and its packages are never removed;
#   * nothing in the repository is modified, and no git command that changes anything is run;
#   * the default `julia` changes only with --set-default, and only after the control benchmarks passed;
#   * it stops at the first step that fails, and then your present installation is as it was.

const TARGET = "1.13"
const ROOT = normpath(joinpath(@__DIR__, ".."))
const KNOWN = ["--dry-run", "--yes", "--full", "--kernel", "--set-default"]

function stop(message)
    println(stderr, "\nSTOPPED: ", message)
    println(stderr, "Your present Julia, its packages and your files have not been changed.")
    exit(1)
end

let unknown = setdiff(ARGS, KNOWN)
    isempty(unknown) || stop("unknown option $(join(unknown, ", ")); choose among $(join(KNOWN, ", "))")
end
const DRY, YES = "--dry-run" in ARGS, "--yes" in ARGS

# The child Julia must not inherit the project or the load path of the present one.
clean(cmd) = addenv(cmd, "JULIA_PROJECT" => nothing, "JULIA_LOAD_PATH" => nothing)
newJulia(args::Cmd) = clean(`julia +$TARGET --startup-file=no --project=$ROOT $args`)
succeeds(cmd) = try success(pipeline(cmd; stdout = devnull, stderr = devnull)) catch; false end

function manifestFile()
    for name in ("Manifest-v$TARGET.toml", "Manifest.toml")
        path = joinpath(ROOT, name)
        isfile(path) && return path
    end
    stop("no Manifest for Julia $TARGET in $ROOT. Update your clone first (git pull).")
end
manifest = manifestFile()
recorded = match(r"julia_version\s*=\s*\"(\d+\.\d+)", read(manifest, String))
(recorded !== nothing && recorded[1] == TARGET) ||
    stop("$(basename(manifest)) is not written for Julia $TARGET. Update your clone first (git pull).")

Sys.which("juliaup") === nothing &&
    stop("juliaup was not found. Install it from https://github.com/JuliaLang/juliaup, open a new terminal, and start again.")

level = "--full" in ARGS ? "full" : "quick"
steps = Tuple{String,Cmd}[]
succeeds(clean(`julia +$TARGET --version`)) ||
    push!(steps, ("Install Julia $TARGET beside your present version", `juliaup add $TARGET`))
push!(steps, ("Install the package versions recorded in $(basename(manifest)) and compile them (about 20 minutes)",
              newJulia(`-e "using Pkg; Pkg.instantiate()"`)))
push!(steps, ("Check the results with the control benchmarks ($level level)",
              newJulia(`$(joinpath(ROOT, "test", "runtests.jl")) $level`)))
"--kernel" in ARGS && push!(steps, ("Install the Jupyter kernel for Julia $TARGET",
              newJulia(`$(joinpath(ROOT, "scripts", "install_notebook_kernel.jl"))`)))
"--set-default" in ARGS && push!(steps, ("Make Julia $TARGET the default `julia`", `juliaup default $TARGET`))

println("flexOPT: update from Julia $(VERSION.major).$(VERSION.minor) to Julia $TARGET")
println("Folder: ", ROOT, "\n")
for (i, (title, cmd)) in enumerate(steps)
    println("  $i. $title\n       ", join(cmd.exec, " "))
end
println("\nYour present Julia and its packages stay installed. About 6 GB of free disk space are needed.")

DRY && (println("\nDry run: nothing was done."); exit(0))
if !YES
    stdin isa Base.TTY || stop("no terminal to ask for your agreement; add --yes in a batch job.")
    print("\nStart? [y/N] ")
    lowercase(strip(readline())) in ("y", "yes", "o", "oui") || stop("you did not confirm.")
end

before = read(manifest)
for (i, (title, cmd)) in enumerate(steps)
    println("\n=== $i/$(length(steps)) $title"); flush(stdout)
    # Without a screen (cluster) GLMakie and GMT do not compile. flexOPT does not need them, and the
    # benchmarks decide, so a compilation error is reported but only the benchmarks can stop the update.
    ok = try success(pipeline(cmd; stdin = stdin, stdout = stdout, stderr = stderr)) catch err; println(stderr, err); false end
    if !ok && occursin("Pkg.instantiate", join(cmd.exec, " "))
        println("Some packages did not compile. If they are plotting packages on a machine without a screen, this is normal.")
        continue
    end
    ok || stop("step $i failed ($title).\n" *
               "Go on working with your present version, and please send the output above to\n" *
               "https://github.com/seismobassoon/flexOPT.jl/issues")
end
read(manifest) == before || println("\nNote: $(basename(manifest)) was modified during the update; `git diff` shows how.")

println("""

DONE: flexOPT gives the expected results with Julia $TARGET.
Use it with      julia +$TARGET --project=. ...
$("--set-default" in ARGS ? "Go back with     juliaup default $(VERSION.major).$(VERSION.minor)" :
  "Make it the default, when you are ready, with     juliaup default $TARGET")""")
