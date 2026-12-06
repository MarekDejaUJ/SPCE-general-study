using SyntheticPermutationTests, SHA, Random, Statistics, DelimitedFiles, Printf

const ROOT = length(ARGS) > 0 ? ARGS[1] : "."
const PANEL = length(ARGS) > 1 ? ARGS[2] : joinpath(ROOT, "results", "panel.csv")
const OUT = length(ARGS) > 2 ? ARGS[3] : joinpath(ROOT, "results")

token = "71a8cdb94b12463e"
seed = "SPCEgenapp1.0|stream=$(token)|an=main"

raw, hdr = readdlm(PANEL, ','; header=true)
hdr = vec(String.(strip.(hdr, '"')))
state = Int.(raw[:, 1])
Z = Vector{Bool}(raw[:, 2] .== 1)
Y = Float64.(raw[:, 3:end])
years = parse.(Int, replace.(hdr[3:end], "y" => ""))
T_pre = count(<=(2013), years)
cfg(post) = SPCEConfig(T_pre=T_pre, B=9999, alpha=0.05, leads=3, demean=true,
                       common_labels=true, falsification=true, maxit=20000,
                       kkt_tol=1e-8, cap=0.10, post=post)

r = spce(Y, Z; cfg=cfg(collect(T_pre+1:size(Y, 2))), seed=seed)

function did_ri(Y, Z, T_pre, seed; B=9999)
    d = vec(mean(Y[:, T_pre+1:end]; dims=2)) .- vec(mean(Y[:, 1:T_pre]; dims=2))
    est(z) = mean(d[z]) - mean(d[.!z])
    e0 = est(Z)
    rng = Xoshiro(SyntheticPermutationTests.seed64(seed * "|an=did"))
    tol = 1e-12 * (1 + abs(e0))
    hits = 0
    for _ in 1:B
        z = falses(length(Z)); z[randperm(rng, length(Z))[1:count(Z)]] .= true
        abs(est(z)) >= abs(e0) - tol && (hits += 1)
    end
    return (est=e0, p=(1 + hits) / (B + 1))
end
did = did_ri(Y, Z, T_pre, seed)

f(x) = x isa AbstractFloat ? (isnan(x) ? "NaN" : @sprintf("%.6g", x)) : string(x)
rows = Any[["rule", "estimate", "estimate_lo", "estimate_hi", "p", "ci_lo", "ci_hi", "check_p", "reject"]]
for (name, x, chk) in (("matched", r.matched, r.check_matched.p),
                       ("differenced", r.differenced, r.check_differenced.p),
                       ("early", r.early, r.check_early.p))
    push!(rows, Any[name, x.estimate, x.estimate, x.estimate, x.p, x.ci_lo, x.ci_hi, chk, x.p <= 0.05])
end
chkC = max(r.check_matched.p, r.check_differenced.p)
chkE = max(r.check_matched.p, r.check_early.p)
push!(rows, Any["combined", NaN, r.combined.estimate_range..., r.combined.p, r.combined.ci_lo, r.combined.ci_hi, chkC, r.combined.p <= 0.05])
push!(rows, Any["combined_early", NaN, r.combined_early.estimate_range..., r.combined_early.p, r.combined_early.ci_lo, r.combined_early.ci_hi, chkE, r.combined_early.p <= 0.05])
push!(rows, Any["calibrated", NaN, NaN, NaN, r.calibrated.p, NaN, NaN, NaN, r.calibrated.reject])
push!(rows, Any["calibrated_early", NaN, NaN, NaN, r.calibrated_early.p, NaN, NaN, NaN, r.calibrated_early.reject])
push!(rows, Any["did_ri", did.est, did.est, did.est, did.p, NaN, NaN, NaN, did.p <= 0.05])
open(joinpath(OUT, "main.csv"), "w") do io
    for row in rows
        println(io, join(f.(row), ","))
    end
end

yrows = Any[["year", "comparison", "estimate", "p", "ci_lo", "ci_hi"]]
for (k, t) in enumerate(T_pre+1:size(Y, 2))
    ry = spce(Y, Z; cfg=cfg([t]), seed=seed * "|year=$(years[t])")
    for (name, x) in (("matched", ry.matched), ("differenced", ry.differenced), ("early", ry.early))
        push!(yrows, Any[years[t], name, x.estimate, x.p, x.ci_lo, x.ci_hi])
    end
end
open(joinpath(OUT, "yearly.csv"), "w") do io
    for row in yrows
        println(io, join(f.(row), ","))
    end
end

open(joinpath(OUT, "run_info.txt"), "w") do io
    println(io, "seed ", seed)
    println(io, "units ", length(Z), " treated ", count(Z), " control ", count(.!Z))
    println(io, "T_pre ", T_pre, " years ", first(years), "-", last(years))
    println(io, "certified ", r.certified, " failed_fits ", r.n_failed)
    println(io, "lambda_M ", r.lambda_M, " lambda_D ", r.lambda_D)
    println(io, "calibrated m_obs ", r.calibrated.m_obs, " calibrated_early m_obs ", r.calibrated_early.m_obs)
    println(io, "julia ", VERSION)
end
