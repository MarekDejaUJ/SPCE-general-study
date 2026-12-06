using SyntheticPermutationTests, Random, Statistics, Distributions, Printf, SHA
const SPT = SyntheticPermutationTests

const STREAM = Ref("f5abf181dfb96162")
const PANEL_STREAM_V11 = "f5abf181dfb96162"

struct Cell
    id::String
    block::Symbol
    rho::Float64
    family::Symbol
    n1::Int
    ratio::Int
    T_pre::Int
    assign::Symbol
    effect::Symbol
    delta::Float64
    K::Int
end

const FAMILIES = (:gaussian, :skewed, :counts, :shares)
const ASSIGNMENTS = (:complete, :block, :cluster, :level, :shock_in, :shock_out, :trend, :unobserved, :level_shock)
const THEORY_ASSIGNMENTS = (:complete, :level, :shock_in, :shock_out, :trend, :level_shock)
const T_POST = 4
const SIGMA = 0.5
const STRENGTH = 1.0
const CLUSTER_SIZE = 5

cellid(b, rho, f, n1, r, tp, a, e, d) = @sprintf("%s_rho%.1f_%s_n%d_r%d_T%d_%s_%s_d%.2f", b, rho, f, n1, r, tp, a, e, d)
mkcell(b, rho, f, n1, r, tp, a, e, d, K) = Cell(cellid(b, rho, f, n1, r, tp, a, e, d), b, rho, f, n1, r, tp, a, e, d, K)
robust(f, n1, tp, a, e, d, K) = mkcell(:robust, 0.5, f, n1, 5, tp, a, e, d, K)
theory(n1, tp, a, K) = mkcell(:theory, 0.0, :gaussian, n1, 5, tp, a, :constant, 0.0, K)

function grid(name::AbstractString)
    cells = Cell[]
    if name == "smoke"
        for f in FAMILIES, a in ASSIGNMENTS
            push!(cells, robust(f, 10, 6, a, :constant, 0.0, 4))
        end
        for a in THEORY_ASSIGNMENTS
            push!(cells, theory(10, 6, a, 4))
        end
        push!(cells, robust(:counts, 30, 6, :level, :constant, 0.25, 4))
        push!(cells, robust(:gaussian, 100, 6, :complete, :constant, 0.0, 2))
    elseif name == "theory"
        for n1 in (10, 30), tp in (6, 12), a in THEORY_ASSIGNMENTS
            push!(cells, theory(n1, tp, a, 1000))
        end
        for a in THEORY_ASSIGNMENTS
            push!(cells, theory(100, 6, a, 1000))
        end
    elseif name == "null1"
        for f in FAMILIES, (n1, tp) in ((10, 6), (10, 12), (30, 6)), a in ASSIGNMENTS
            push!(cells, robust(f, n1, tp, a, :constant, 0.0, 1000))
        end
    elseif name == "null2"
        for f in FAMILIES, a in ASSIGNMENTS
            push!(cells, robust(f, 30, 12, a, :constant, 0.0, 1000))
        end
        for f in FAMILIES, a in ASSIGNMENTS
            push!(cells, robust(f, 100, 6, a, :constant, 0.0, 500))
        end
    elseif name in ("effect1", "effect2")
        for f in (:gaussian, :counts), n1 in (name == "effect1" ? (10, 30) : (100,))
            K = n1 == 100 ? 250 : 500
            for a in (:complete, :level, :shock_in, :trend)
                for d in (0.1, 0.25, 0.5)
                    push!(cells, robust(f, n1, 6, a, :constant, d, K))
                end
                for e in (:heterogeneous, :dynamic)
                    push!(cells, robust(f, n1, 6, a, e, 0.25, K))
                end
            end
            for a in (:block, :cluster, :level_shock), d in (0.1, 0.25, 0.5)
                push!(cells, robust(f, n1, 6, a, :constant, d, K))
            end
        end
    elseif name == "planning"
        for f in (:gaussian, :counts), n1 in (10, 30)
            push!(cells, robust(f, n1, 6, :complete, :constant, 0.0, 100))
        end
    else
        error("unknown grid $name")
    end
    return cells
end

study_config(T_pre; B=999) = SPCEConfig(T_pre=T_pre, B=B, alpha=0.05, leads=3, demean=true, nbins=1,
                                        q_support=1.0, falsification=true, maxit=20000,
                                        cap=0.10, common_labels=true)

seedstring(c::Cell, rep::Int) = "SPCEgen1.0|stream=$(STREAM[])|cell=$(c.id)|rep=$(lpad(string(rep), 5, '0'))"

function gumbel_topk(rng, score, k)
    g = score .- log.(-log.(rand(rng, length(score))))
    return sortperm(g; rev=true)[1:k]
end

function assign(rng, c::Cell, v, cluster, half)
    N = length(cluster)
    Z = falses(N)
    if c.assign == :complete
        Z[randperm(rng, N)[1:c.n1]] .= true
    elseif c.assign == :block
        for h in (1, 2)
            u = findall(==(h), half)
            Z[u[randperm(rng, length(u))[1:c.n1 ÷ 2]]] .= true
        end
    elseif c.assign == :cluster
        G = maximum(cluster)
        tc = randperm(rng, G)[1:c.n1 ÷ CLUSTER_SIZE]
        for i in 1:N
            Z[i] = cluster[i] in tc
        end
    else
        Z[gumbel_topk(rng, STRENGTH .* v, c.n1)] .= true
    end
    return Vector{Bool}(Z)
end

logistic(x) = 1 / (1 + exp(-x))
logit(p) = log(p / (1 - p))

function observe(f::Symbol, m::Float64, u1::Float64, u2::Float64)
    if f == :gaussian
        return m
    elseif f == :skewed
        return m + log(quantile(Gamma(2.0, 0.5), u1))
    elseif f == :counts
        u1 < 0.15 && return 0.0
        lam = exp(1.0 + m); size = 2.0
        y = quantile(NegativeBinomial(size, size / (size + lam)), u2)
        return log1p(Float64(y))
    else
        p = logistic(m); phi = 30.0
        y = quantile(Beta(p * phi, (1 - p) * phi), u2)
        return logit(clamp(y, 1e-4, 1 - 1e-4))
    end
end

function simulate(c::Cell, rep::Int)
    s = seedstring(c, rep)
    rng = Xoshiro(SPT.seed64(s))
    N = c.n1 * (1 + c.ratio)
    T = c.T_pre + T_POST
    cluster = [1 + (i - 1) ÷ CLUSTER_SIZE for i in 1:N]
    G = maximum(cluster)
    ce = randn(rng, G)
    nu = randn(rng, N)
    a = c.block == :theory ? nu : 0.5 .* ce[cluster] .+ sqrt(0.75) .* nu
    x = a .+ randn(rng, N)
    half = [xi <= median(x) ? 1 : 2 for xi in x]
    l1 = 0.7 .* randn(rng, N); l2 = randn(rng, N); l3 = randn(rng, N)
    f1 = randn(rng, T)
    f2 = [0.15 * (t - c.T_pre) for t in 1:T]
    f3 = [(t <= c.T_pre || c.block == :theory) ? 0.0 : 0.5 for t in 1:T]
    rho = c.rho
    u = zeros(N, T)
    u[:, 1] = SIGMA .* randn(rng, N)
    for t in 2:T
        u[:, t] = rho .* u[:, t-1] .+ SIGMA * sqrt(1 - rho^2) .* randn(rng, N)
    end
    v = c.assign == :level ? a : c.assign == :shock_in ? u[:, c.T_pre] :
        c.assign == :shock_out ? u[:, 1] : c.assign == :trend ? l2 :
        c.assign == :unobserved ? l3 :
        c.assign == :level_shock ? a .+ u[:, c.T_pre] ./ SIGMA : zeros(N)
    Z = assign(rng, c, v, cluster, half)
    U1 = rand(rng, N, T); U2 = rand(rng, N, T)
    za = (a .- mean(a)) ./ std(a)
    Y0 = zeros(N, T); Y = zeros(N, T)
    tsum = 0.0; tn = 0
    for i in 1:N, t in 1:T
        m = a[i] + l1[i] * f1[t] + l2[i] * f2[t] + l3[i] * f3[t] + u[i, t]
        y0 = observe(c.family, m, U1[i, t], U2[i, t])
        Y0[i, t] = y0
        if Z[i] && t > c.T_pre && c.delta != 0
            q = t - c.T_pre
            tau = c.effect == :constant ? c.delta :
                  c.effect == :heterogeneous ? c.delta * (1 + 0.5 * za[i]) :
                  c.delta * 0.4 * q
            y1 = observe(c.family, m + tau, U1[i, t], U2[i, t])
            Y[i, t] = y1
            tsum += y1 - y0; tn += 1
        else
            Y[i, t] = y0
        end
    end
    truth = tn > 0 ? tsum / tn : 0.0
    design_blocks = c.assign == :block ? half : nothing
    design_clusters = c.assign == :cluster ? cluster : nothing
    return (Y=Y, Z=Z, truth=truth, blocks=design_blocks, clusters=design_clusters, seed=s)
end

function relabel(rng, Z, blocks, clusters)
    N = length(Z)
    out = falses(N)
    if clusters !== nothing
        G = maximum(clusters)
        tc = Set(clusters[i] for i in 1:N if Z[i])
        pick = randperm(rng, G)[1:length(tc)]
        for i in 1:N
            out[i] = clusters[i] in pick
        end
    elseif blocks !== nothing
        for h in unique(blocks)
            u = findall(==(h), blocks)
            k = count(i -> Z[i], u)
            out[u[randperm(rng, length(u))[1:k]]] .= true
        end
    else
        out[randperm(rng, N)[1:count(Z)]] .= true
    end
    return out
end

function did_ri(Y, Z, T_pre, blocks, clusters, seed; B=999)
    d = vec(mean(Y[:, T_pre+1:end]; dims=2)) .- vec(mean(Y[:, 1:T_pre]; dims=2))
    est(z) = mean(d[z]) - mean(d[.!z])
    e0 = est(Z)
    rng = Xoshiro(SPT.seed64(seed * "|an=did"))
    tol = 1e-12 * (1 + abs(e0))
    hits = 0
    for _ in 1:B
        abs(est(relabel(rng, Z, blocks, clusters))) >= abs(e0) - tol && (hits += 1)
    end
    return (est=e0, p=(1 + hits) / (B + 1))
end

const HEADER = ["cell", "rep", "truth", "n1", "N", "certified", "evaluable",
    "est_matched", "p_matched", "lo_matched", "hi_matched",
    "est_differenced", "p_differenced", "lo_differenced", "hi_differenced",
    "p_combined", "reject_combined", "lo_union", "hi_union",
    "p_calibrated", "m_obs", "c_hat", "reject_calibrated",
    "check_matched", "check_differenced", "est_did", "p_did", "seconds",
    "est_early", "p_early", "lo_early", "hi_early",
    "p_combined_early", "reject_combined_early", "lo_union_early", "hi_union_early",
    "p_calibrated_early", "m_obs_early", "c_hat_early", "reject_calibrated_early", "check_early"]

function run_rep(c::Cell, rep::Int; B=999)
    d = simulate(c, rep)
    t0 = time()
    r = spce(d.Y, d.Z; cfg=study_config(c.T_pre; B=B), seed=d.seed * "|an=spce",
             blocks=d.blocks, clusters=d.clusters)
    did = did_ri(d.Y, d.Z, c.T_pre, d.blocks, d.clusters, d.seed; B=B)
    m = r.matched; df = r.differenced; cb = r.combined; cl = r.calibrated
    e = r.early; ce = r.combined_early; le = r.calibrated_early
    ev = r.certified && m.evaluable && df.evaluable && e.evaluable
    return Any[c.id, rep, d.truth, c.n1, length(d.Z), r.certified, ev,
        m.estimate, m.p, m.ci_lo, m.ci_hi, df.estimate, df.p, df.ci_lo, df.ci_hi,
        cb.p, ev && cb.p <= 0.05, cb.ci_lo, cb.ci_hi,
        cl.p, cl.m_obs, cl.c_hat, ev && cl.reject,
        r.check_matched.p, r.check_differenced.p, did.est, did.p, time() - t0,
        e.estimate, e.p, e.ci_lo, e.ci_hi, ce.p, ev && ce.p <= 0.05, ce.ci_lo, ce.ci_hi,
        le.p, le.m_obs, le.c_hat, ev && le.reject, r.check_early.p]
end

fmt(x::Bool) = x ? "1" : "0"
fmt(x::AbstractFloat) = isnan(x) ? "NaN" : string(x)
fmt(x) = string(x)


const PLAN_HEADER = ["cell", "rep", "rule", "delta", "rate", "seconds"]

function run_planning_rep(c::Cell, rep::Int; B=999, draws=100)
    d = simulate(c, rep)
    t0 = time()
    pw = spce_power(d.Y; n1=c.n1, deltas=[0.1, 0.25, 0.5], draws=draws, seed=d.seed * "|an=plan",
                    cfg=study_config(c.T_pre; B=B))
    sec = time() - t0
    rows = Vector{Any}[]
    for r in (:matched, :differenced, :combined, :calibrated, :early, :combined_early, :calibrated_early),
        (j, g) in enumerate(pw.grid)
        push!(rows, Any[c.id, rep, String(r), g, pw.rate[r][j], sec])
    end
    return rows
end
