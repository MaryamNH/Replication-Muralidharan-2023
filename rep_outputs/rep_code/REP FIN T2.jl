using DataFrames
using CSV
using Statistics
using StatsModels
using FixedEffectModels
using ReadStatTables
using StatsBase
using CovarianceMatrices
using PrettyTables
using Printf

project_root = "C:/Users/marya/rep_dev"

dataDir = "$project_root/data"
codeDir = "$project_root/code"
outDir  = "$project_root/rep_outputs/rep_outputs"

surveyDate = "20130826"

function read_dta(path)
    DataFrame(ReadStatTables.readstat(path))
end

df = read_dta("$dataDir/ObsToInclude_nrega.dta")

general = read_dta("$dataDir/$(surveyDate) APREGS Section General.dta")
df = innerjoin(df, general, on = :jcid, makeunique = true)

sectionA = read_dta("$dataDir/$(surveyDate) APREGS Section A.dta")
df = leftjoin(df, sectionA, on = :jcid, makeunique = true)

strat = read_dta("$dataDir/20150421_mandalLevel_stratificationPC.dta")
select!(strat, [:did,:mid,:stratcomponent])
df = leftjoin(df, strat, on = [:did,:mid])

spatial = read_dta("$dataDir/20190615_spatialExposure.dta")
df = leftjoin(df, spatial, on = [:did,:mid,:pid])

sectionC = read_dta("$dataDir/$(surveyDate) APREGS Section C1.dta")
df = leftjoin(df, sectionC, on = [:uniqueID,:memberid], makeunique = true)

rename!(df, Symbol.(names(df)))

# Impute NREGS zeros
mask = ismissing.(df.c6_daysWorkedDuringJune_prorated) .& coalesce.(df.a1_q .== 0, false)
df.c6_daysWorkedDuringJune_prorated[mask] .= 0

# Top censoring variables
df.wage_tp995 = falses(nrow(df))
df.resWage_tp995 = falses(nrow(df))

for g in groupby(df, :treatment)
    idx = parentindices(g)[1]

    p995_w = quantile(skipmissing(g.a1_l_avg_wage_june), 0.995)
    df.wage_tp995[idx] .= coalesce.(g.a1_l_avg_wage_june .> p995_w, false)

    p995_r = quantile(skipmissing(g.a1_m_reservation_wage_june), 0.995)
    df.resWage_tp995[idx] .= coalesce.(g.a1_m_reservation_wage_june .> p995_r, false)
end

df.nregs_restrict = ismissing.(df.a1_k_days_worked_other_june)

# Regression outcomes
outcomes = [
("a1_m_reservation_wage_june","res"),
("a1_l_avg_wage_june","wage"),
#("a1_l_avg_wage_june_weighted","wage_w"),
("a1_allNon_Working","non"),
("c6_daysWorkedDuringJune_prorated","nregs"),
("a1_k_days_worked_other_june","days")
]

radius = 20
frac = Symbol("fraction_treated_$(radius)km")

results = DataFrame(
outcome=String[],
adjTE=Float64[],
se_adjTE=Float64[],
main=Float64[],
se_main=Float64[],
nbhd=Float64[],
se_nbhd=Float64[],
control_mean=Float64[],
r2=Float64[],
obs=Int[]
)

# Estimation loop
for (var,label) in outcomes

    y = Symbol(var)

    if label == "wage"
        sample = df[df.wage_tp995 .== 0, :]
        lag = :a1_l_avg_wage_june_cp5_y0

    elseif label == "res"
        sample = df[df.resWage_tp995 .== 0, :]
        lag = :a1_m_res_wage_june_cp5_y0

    else
        sample = df[df.nregs_restrict .== 0, :]
        lag = :c5_1_daysWorkedDuringJune_y0
    end

    mask =
        .!ismissing.(sample[:, frac]) .&
        .!ismissing.(sample[:, y])

    sample = sample[mask, :]

    control = sample[sample.treatment .== 0, :]

    control_mean =
        sum(skipmissing(control[:, y]) .* control.pweight) /
        sum(control.pweight)

    sample.laggeddepvar = sample[:, lag]

    miss = ismissing.(sample.laggeddepvar)
    sample.bl_mi = miss

    mean_bl = mean(skipmissing(sample.laggeddepvar))
    sample.laggeddepvar[miss] .= mean_bl

    f = Term(y) ~
        Term(frac) +
        Term(:treatment) +
        Term(:stratcomponent) +
        Term(:laggeddepvar) +
        Term(:bl_mi) +
        fe(:did)

    sample.pwgt = sample.pweight

    model = reg(
        sample,
        f,
        Vcov.cluster(:umid),
        weights = :pwgt
    )

    β = coef(model)
    V = vcov(model)
    cn = coefnames(model)

    idxT = findfirst(==("treatment"), cn)
    idxN = findfirst(==(string(frac)), cn)

    βT = β[idxT]
    βN = β[idxN]

    seT = sqrt(V[idxT, idxT])
    seN = sqrt(V[idxN, idxN])

    covTN = V[idxT, idxN]

    adjTE = βT + 0.36 * βN

    seAdj = sqrt(
        seT^2 +
        (0.36^2) * seN^2 +
        2 * 0.36 * covTN
    )

    main_effect = βT
    main_se = seT

    nbhd_effect = 0.36 * βN
    nbhd_se = 0.36 * seN

    # Save results
    push!(results, (
        label,
        adjTE,
        seAdj,
        main_effect,
        main_se,
        nbhd_effect,
        nbhd_se,
        control_mean,
        adjr2(model),
        nrow(sample)
    ))

end

# Exporting results
function stars(est, se)
    z = abs(est / se)
    if z >= 2.576
        return "\\sym{***}"
    elseif z >= 1.96
        return "\\sym{**}"
    elseif z >= 1.645
        return "\\sym{*}"
    else
        return ""
    end
end

function fmt_num(x; digits=1)
    if ismissing(x)
        return ""
    elseif digits == 0
        return @sprintf("%.0f", x)
    else
        fmt = Printf.Format("%." * string(digits) * "f")
        return Printf.format(fmt, x)
    end
end

function fmt_r2(x)
    s = @sprintf("%.3f", x)
    replace(s, r"^0" => "")
end


cols_order = [
    "wage",
    "res",
    "non",
    "nregs",
    "days"
]

col_labels = Dict(
    "wage"  => raw"\makecell{Wage\\realization}",
    "res"   => raw"\makecell{Reservation\\wage}",
    "non"   => raw"\makecell{Days self-employed\\or not working}",
    "nregs" => raw"\makecell{Days worked\\in NREGS}",
    "days"  => raw"\makecell{Days worked\\in private sector}"
)

function getrow_t2(df, nm)
    df[df.outcome .== nm, :]
end

lines = String[]

push!(lines, "{")
push!(lines, raw"\def\sym#1{\ifmmode^{#1}\else\(^{#1}\)\fi}")
push!(lines, raw"\begin{tabular*}{\hsize}{@{\hskip\tabcolsep\extracolsep\fill}l*{5}{c}}")
push!(lines, raw"\toprule")
push!(lines, raw"&\multicolumn{2}{c}{Wage} &\multicolumn{3}{c}{Employment} \\")
push!(lines, raw"\cmidrule(lr){2-3}\cmidrule(lr){4-6}")
push!(lines, raw"&\multicolumn{1}{c}{(1)} &\multicolumn{1}{c}{(2)} &\multicolumn{1}{c}{(3)} &\multicolumn{1}{c}{(4)} &\multicolumn{1}{c}{(5)} \\")
push!(lines, "&" * join([col_labels[x] for x in cols_order], " & ") * raw"\\")
push!(lines, raw"& & & & & \\")
push!(lines, raw"\midrule")

adj_cells = String[]
adj_se_cells = String[]

for nm in cols_order
    r = getrow_t2(results, nm)
    push!(adj_cells, fmt_num(r.adjTE[1]; digits=1) * stars(r.adjTE[1], r.se_adjTE[1]))
    push!(adj_se_cells, "(" * fmt_num(r.se_adjTE[1]; digits=2) * ")")
end

push!(lines, raw"\addlinespace[1ex] Adjusted TE & " * join(adj_cells, " & ") * raw"\\")
push!(lines, " & " * join(adj_se_cells, " & ") * raw"\\")

main_cells = String[]
main_se_cells = String[]

for nm in cols_order
    r = getrow_t2(results, nm)
    push!(main_cells, fmt_num(r.main[1]; digits=1) * stars(r.main[1], r.se_main[1]))
    push!(main_se_cells, "(" * fmt_num(r.se_main[1]; digits=2) * ")")
end

push!(lines, raw"\addlinespace[1ex] \quad Main effect & " * join(main_cells, " & ") * raw"\\")
push!(lines, " & " * join(main_se_cells, " & ") * raw"\\")

nbhd_cells = String[]
nbhd_se_cells = String[]

for nm in cols_order
    r = getrow_t2(results, nm)
    push!(nbhd_cells, fmt_num(r.nbhd[1]; digits=1) * stars(r.nbhd[1], r.se_nbhd[1]))
    push!(nbhd_se_cells, "(" * fmt_num(r.se_nbhd[1]; digits=2) * ")")
end

push!(lines, raw"\addlinespace[1ex] \quad Nbhd effect & " * join(nbhd_cells, " & ") * raw"\\")
push!(lines, " & " * join(nbhd_se_cells, " & ") * raw"\\")

push!(lines, raw"\midrule")

cm_cells = String[]
for nm in cols_order
    r = getrow_t2(results, nm)
    push!(cm_cells, fmt_num(r.control_mean[1]; digits=1))
end
push!(lines, "Control mean & " * join(cm_cells, " & ") * raw"\\")

r2_cells = String[]
for nm in cols_order
    r = getrow_t2(results, nm)
    push!(r2_cells, fmt_r2(r.r2[1]))
end
push!(lines, "Adjusted \\begin{math}R^2\\end{math} & " * join(r2_cells, " & ") * raw"\\")

obs_cells = String[]
for nm in cols_order
    r = getrow_t2(results, nm)
    push!(obs_cells, string(r.obs[1]))
end
push!(lines, "Observations & " * join(obs_cells, " & ") * raw"\\")

push!(lines, raw"\bottomrule")
push!(lines, raw"\end{tabular*}")
push!(lines, "}")

open("$outDir/rep_table2.tex", "w") do io
    write(io, join(lines, "\n"))
end

println("Table II exported.")