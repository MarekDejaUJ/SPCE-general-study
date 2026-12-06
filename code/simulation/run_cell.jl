include(joinpath(@__DIR__, "harness.jl"))
using LinearAlgebra
BLAS.set_num_threads(1)

function parse_args(args)
    o = Dict{String,String}()
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") || error("unexpected argument $a")
        if a == "--list"
            o["list"] = "true"; i += 1
        else
            i < length(args) || error("missing value for $a")
            o[a[3:end]] = args[i+1]; i += 2
        end
    end
    return o
end

function main(args)
    o = parse_args(args)
    gname = get(o, "grid", "smoke")
    g = grid(gname)
    if haskey(o, "list")
        for (k, c) in enumerate(g)
            println(@sprintf("%4d  %-48s K=%d", k, c.id, c.K))
        end
        return
    end
    B = parse(Int, get(o, "B", "999"))
    chunk = parse(Int, get(o, "chunk", "10"))
    part, nparts = haskey(o, "part") ? parse.(Int, split(o["part"], "/")) : (1, 1)
    sel = get(o, "cells", get(o, "cell", "all"))
    cells = if sel == "all"
        g
    elseif occursin(":", sel)
        p = parse.(Int, split(sel, ":")); g[p[1]:p[2]]
    elseif all(isdigit, sel)
        [g[parse(Int, sel)]]
    else
        filter(c -> c.id == sel, g)
    end
    isempty(cells) && error("no cell selected")
    work = Tuple{Cell,Int,Int}[]
    for c in sort(cells; by=c -> (-c.n1 * (1 + c.ratio), c.id))
        reps = haskey(o, "reps") ? (let p = split(o["reps"], ":"); parse(Int, p[1]):parse(Int, p[2]) end) : (1:c.K)
        for s in first(reps):chunk:last(reps)
            push!(work, (c, s, min(s + chunk - 1, last(reps))))
        end
    end
    for (k, (cell, s, e)) in enumerate(work)
        (k - 1) % nparts == part - 1 || continue
        dir = joinpath(o["out"], cell.id)
        mkpath(dir)
        f = joinpath(dir, @sprintf("reps_%05d_%05d.csv", s, e))
        isfile(f) && continue
        plan = gname == "planning"
        rows = plan ? reduce(vcat, [run_planning_rep(cell, r; B=B) for r in s:e]) :
                      [run_rep(cell, r; B=B) for r in s:e]
        tmp = f * ".tmp" * string(part)
        open(tmp, "w") do io
            println(io, join(plan ? PLAN_HEADER : HEADER, ","))
            for row in rows
                println(io, join(fmt.(row), ","))
            end
        end
        mv(tmp, f; force=true)
        println(@sprintf("%s reps %d-%d done", cell.id, s, e))
        flush(stdout)
    end
end

main(ARGS)
