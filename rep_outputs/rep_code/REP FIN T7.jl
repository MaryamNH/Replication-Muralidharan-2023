using DataFrames
using CSV
using StatFiles
using Statistics
using StatsBase
using FixedEffectModels
using Printf

project_root = "C:/Users/marya/rep_dev" 

dataDir = "$project_root/data"
codeDir = "$project_root/code"
outDir = "$project_root/rep_outputs/rep_outputs"
spatialDir = "$project_root/data/spatial"

surveyDate = "20130826"

function rowsum_stata(df, vars::Vector{Symbol})
    out = Vector{Union{Missing, Float64}}(undef, nrow(df))
    for i in 1:nrow(df)
        vals = [df[i, v] for v in vars]
        nonmiss = collect(skipmissing(vals))
        out[i] = isempty(nonmiss) ? missing : sum(nonmiss)
    end
    out
end

function topcode_indicator(x, treat)
    out = zeros(Int, length(x))
    for t in unique(skipmissing(treat))
        idx = findall(.!ismissing.(treat) .& (treat .== t))
        vals = collect(skipmissing(x[idx]))
        isempty(vals) && continue
        p = quantile(vals, 0.995)
        for i in idx
            if !ismissing(x[i]) && x[i] > p
                out[i] = 1
            end
        end
    end
    out
end

function weighted_mean_nonmissing(x, w)
    mask = .!ismissing.(x) .& .!ismissing.(w)
    xv = collect(x[mask])
    wv = collect(w[mask])
    isempty(xv) && return missing
    sum(xv .* wv) / sum(wv)
end

function effect_stats(model, data; frac=:fraction_treated_20km)
    cn = coefnames(model)
    β  = coef(model)
    V  = vcov(model)

    iT = findfirst(==("treatment"), cn)
    iN = findfirst(==(string(frac)), cn)

    βT = β[iT]
    βN = β[iN]

    meanN = mean(skipmissing(data[data.treatment .== 1, frac]))

    adj   = βT + βN * meanN
    main  = βT
    nbhd  = βN * meanN

    se_main = sqrt(V[iT, iT])
    se_nbhd = abs(meanN) * sqrt(V[iN, iN])
    se_adj  = sqrt(V[iT,iT] + meanN^2 * V[iN,iN] + 2 * meanN * V[iT,iN])

    return (
        adj = adj,
        se_adj = se_adj,
        main = main,
        se_main = se_main,
        nbhd = nbhd,
        se_nbhd = se_nbhd
    )
end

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

function fmt_num(x; digits=0)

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


# NREGA Data
obs    = DataFrame(load("$dataDir/ObsToInclude_nrega.dta"))
survey = DataFrame(load("$dataDir/$(surveyDate) APREGS Section General.dta"))
strat  = DataFrame(load("$dataDir/20150421_mandalLevel_stratificationPC.dta"))
spat   = DataFrame(load("$dataDir/20190615_spatialExposure.dta"))

rename!(obs, Symbol.(names(obs)))
rename!(survey, Symbol.(names(survey)))
rename!(strat, Symbol.(names(strat)))
rename!(spat, Symbol.(names(spat)))

df = innerjoin(obs, survey, on = :jcid, makeunique = true)
df = innerjoin(df, strat[:, [:did, :mid, :stratcomponent]], on = [:did, :mid])
df = leftjoin(df, spat, on = [:did, :mid, :pid])

df.umid = groupindices(groupby(df, [:did, :mid]))

# Expenditure variables
df.d1d10_produceRawFood_1m = rowsum_stata(df, [:d1_a,:d2_a,:d3_a,:d4_a,:d5_a,:d6_a,:d7_a,:d8_a,:d9_a,:d10_a])

df.d10d20_discretSpending_1a = rowsum_stata(df, [:d11,:d12_temptation,:d13,:d15,:d16,:d17])

df.d10d20_nonDiscretSpending_1a = rowsum_stata(df, [:d14,:d18,:d19])

df.d1d10_produceRawFood_1a = df.d1d10_produceRawFood_1m .* 12

df.d1d19_spending_1a = rowsum_stata(df, [
    :d1d10_produceRawFood_1a,
    :d10d20_discretSpending_1a,
    :d10d20_nonDiscretSpending_1a
])

df.d20d26_necessaryExpenses_1a = rowsum_stata(df, [:d20,:d21,:d22,:d23_durable,:d24_cloth_mh,:d25_cloth_fh,:d26_cloth_roh])

df.spending = rowsum_stata(df, [:d1d19_spending_1a, :d20d26_necessaryExpenses_1a])
df.all_spending = df.spending ./ df.memcount


baseline = DataFrame(load("$dataDir/$(surveyDate) Baseline Section General NREGS.dta"))

rename!(baseline, Symbol.(names(baseline)))

baseline.pweight = 1 ./(baseline.habitationonlyprob .* baseline.jcsampprob)

baseline.d1d10_produceRawFood_1a = rowsum_stata(baseline, [
    :a9_1_rice_y0,:a9_2_wheat_y0,:a9_3,:a9_4,:a9_5,:a9_6,:a9_7,:a9_8,:a9_9,:a9_10
])

baseline.d10d20_discretSpending_1a = rowsum_stata(baseline, [
    :a9_11,:a9_12_temptation_y0,:a9_13,:a9_15,:a9_16,:a9_17
])

baseline.d10d20_nonDiscretSpending_1a = rowsum_stata(baseline, [:a9_14,:a9_18,:a9_19])

baseline.d1d19_spending_1a = rowsum_stata(baseline, [
    :d1d10_produceRawFood_1a,
    :d10d20_discretSpending_1a,
    :d10d20_nonDiscretSpending_1a
])

baseline.d20d26_necessaryExpenses_1a = rowsum_stata(baseline, [
    :a9_20,:a9_21,:a9_22,:a9_23,:a9_24_durable_y0,:a9_25,:a9_26
])

keepvars = [
    :did, :mid, :pid, :pweight, :memcount,
    :d1d19_spending_1a, :d20d26_necessaryExpenses_1a,
    :e13_totsave_y0, :g2_totloanamt_y0, :ownland_y0, :d1d26_annual_consump_y0
]

baseline = baseline[:, intersect(keepvars, Symbol.(names(baseline)))]

rename!(baseline,
    Dict(
        :d1d19_spending_1a => :d1d19_spending_1a_y0,
        :d20d26_necessaryExpenses_1a => :d20d26_necessaryExpenses_1a_y0,
        :memcount => :memcount_y0
    )
)

gpmeans = combine(groupby(baseline, [:did,:mid,:pid])) do g
    DataFrame(
        d1d19_spending_1a_y0 = weighted_mean_nonmissing(g.d1d19_spending_1a_y0, g.pweight),
        d20d26_necessaryExpenses_1a_y0 = weighted_mean_nonmissing(g.d20d26_necessaryExpenses_1a_y0, g.pweight),
        memcount_y0 = weighted_mean_nonmissing(g.memcount_y0, g.pweight),
        e13_totsave_y0 = :e13_totsave_y0 in names(g) ? weighted_mean_nonmissing(g.e13_totsave_y0, g.pweight) : missing,
        g2_totloanamt_y0 = :g2_totloanamt_y0 in names(g) ? weighted_mean_nonmissing(g.g2_totloanamt_y0, g.pweight) : missing,
        ownland_y0 = :ownland_y0 in names(g) ? weighted_mean_nonmissing(g.ownland_y0, g.pweight) : missing,
        d1d26_annual_consump_y0 = :d1d26_annual_consump_y0 in names(g) ? weighted_mean_nonmissing(g.d1d26_annual_consump_y0, g.pweight) : missing
    )
end

df = leftjoin(df, gpmeans, on=[:did,:mid,:pid])

df.spending_y0 = rowsum_stata(df, [:d1d19_spending_1a_y0, :d20d26_necessaryExpenses_1a_y0])
df.all_spending_y0 = df.spending_y0 ./ df.memcount_y0



df.save_tp995 = topcode_indicator(df.e13_totsave, df.treatment)
df.loan_tp995 = topcode_indicator(df.g2_totloanamt, df.treatment)
df.exp_tp995  = topcode_indicator(df.spending, df.treatment)
df.cons_tp995 = topcode_indicator(df.d1d26_annual_consump, df.treatment)


# Regression
function run_reg(data, outcome::Symbol, baseline::Union{Symbol,Nothing}, tpflag::Union{Symbol,Nothing})
    d = tpflag === nothing ? copy(data) : data[data[!, tpflag] .== 0, :]
    d = d[.!ismissing.(d[!, outcome]) .& .!ismissing.(d.fraction_treated_20km), :]

    if baseline !== nothing
        d.laggeddepvar = d[!, baseline]
        d.bl_mi = ismissing.(d.laggeddepvar)

        mbase = mean(skipmissing(d.laggeddepvar))
        d.laggeddepvar[d.bl_mi] .= mbase

        f = Term(outcome) ~
            Term(:fraction_treated_20km) +
            Term(:treatment) +
            Term(:stratcomponent) +
            Term(:laggeddepvar) +
            Term(:bl_mi) +
            fe(:did)
    else
        f = Term(outcome) ~
            Term(:fraction_treated_20km) +
            Term(:treatment) +
            Term(:stratcomponent) +
            fe(:did)
    end

    m = reg(
        d,
        f,
        Vcov.cluster(:umid),
        weights = :pweight
    )

    return m, d
end


# NREGA Survey
res_expen, d_expen = run_reg(df, :spending, :spending_y0, :exp_tp995)
res_sav,   d_sav   = run_reg(df, :e13_totsave, :e14_4_totsave_y0, :save_tp995)
res_loan,  d_loan  = run_reg(df, :g2_totloanamt, :g1_totloanamt_y0, :loan_tp995)
res_land,  d_land  = run_reg(df, :e5_ownland, :e6_ownland_y0, nothing)
# No necesary 
res_cons, d_cons = run_reg(df, :d1d26_annual_consump, :a1a26_annual_consump_y0, :cons_tp995)


# NSS
cross = CSV.read("$spatialDir/20190501_SECC_Census_Crosswalk.csv", DataFrame; delim=';')
rename!(cross, Symbol.(names(cross)))

secc_spat = DataFrame(load("$spatialDir/Spatial Analysis Data/secc_spatialexposure.dta"))
rename!(secc_spat, Symbol.(names(secc_spat)))

if :C_CODE01 in propertynames(cross)
    cross.C_CODE01 = string.(cross.C_CODE01)
elseif :c_code01 in propertynames(cross)
    cross.C_CODE01 = string.(Int.(cross.c_code01))
else
    error("Neither :C_CODE01 nor :c_code01 found in crosswalk file")
end

select!(cross, [:C_CODE01, :districtcode, :tehsilcode, :towncode])

cross = unique(cross, :C_CODE01)

joinvars = intersect([:districtcode, :tehsilcode, :towncode],
                     intersect(propertynames(cross), propertynames(secc_spat)))

println(joinvars)

cross2 = leftjoin(cross, secc_spat, on = joinvars)

# Below and before the Results section is the code using the NSS dataset, that we omitted here, as explained in the paper.
#nss = DataFrame(load("$dataDir/20210401 NSS household consumption.dta"))
#rename!(nss, Symbol.(names(nss)))

# Merge exposure onto NSS
#if :C_CODE01 in names(nss)
#    nss = leftjoin(nss, cross2[:, intersect([:C_CODE01, :fraction_treated_20km, :fraction_treated_20], names(cross2))], on=:C_CODE01)
#end

# Stratification merge if did/mid present
#if (:did in names(nss)) && (:mid in names(nss))
#    nss = leftjoin(nss, strat[:, [:did,:mid,:stratcomponent]], on=[:did,:mid])
#    nss.umid = groupindices(groupby(nss, [:did,:mid]))
#end

# Stata creates annual_exp = mon_expen/100 * 12
#if :mon_expen in names(nss)
#    nss.annual_exp = nss.mon_expen .* 12 ./ 100
#end

#nss_sub = copy(nss)
#if :carded in names(nss_sub)
#    nss_sub = nss_sub[nss_sub.carded .== 1, :]
#end

#nss_sub = nss_sub[.!ismissing.(nss_sub.annual_exp) .& .!ismissing.(nss_sub.fraction_treated_20km), :]

#res_nss = reg(
#    nss_sub,
#    Term(:annual_exp) ~ Term(:fraction_treated_20km) + Term(:treatment) + Term(:stratcomponent) + fe(:did),
#    Vcov.cluster(:umid),
#    weights = :final_weight
#)

# Results
table7 = DataFrame(
    col = String[],
    survey = String[],
    adjTE = Float64[],
    se_adj = Float64[],
    main = Float64[],
    se_main = Float64[],
    nbhd = Float64[],
    se_nbhd = Float64[],
    control_mean = Float64[],
    r2 = Float64[],
    obs = Int[]
)

for (name, surveyname, m, d, y, wcol) in [
    ("Annualized expenditure", "NREGA", res_expen, d_expen, :spending, :pweight),
    ("Total savings", "NREGA", res_sav, d_sav, :e13_totsave, :pweight),
    ("Total loans", "NREGA", res_loan, d_loan, :g2_totloanamt, :pweight),
    ("Owns land", "NREGA", res_land, d_land, :e5_ownland, :pweight)
]
    eff = effect_stats(m, d)
    cm = weighted_mean_nonmissing(d[d.treatment .== 0, y], d[d.treatment .== 0, wcol])

    push!(table7, (
        name,
        surveyname,
        eff.adj,
        eff.se_adj,
        eff.main,
        eff.se_main,
        eff.nbhd,
        eff.se_nbhd,
        cm,
        adjr2(m),
        nobs(m)
    ))
end

# Conley SE
conley_raw = CSV.read("$project_root/exhibits/tables/AdjSavings_Conley.csv", DataFrame)
rename!(conley_raw, Symbol.(names(conley_raw)))

function clean_se(x)
    s = String(x)
    s = replace(s, "=" => "")
    s = replace(s, "\"" => "")
    s = replace(s, "(" => "")
    s = replace(s, ")" => "")
    strip(s) == "" && return missing
    return parse(Float64, strip(s))
end

conley = Dict(
    "Annualized expenditure" => (
        adj  = clean_se(conley_raw[3, Symbol("=\"(4)\"")]),
        main = clean_se(conley_raw[5, Symbol("=\"(4)\"")]),
        nbhd = clean_se(conley_raw[7, Symbol("=\"(4)\"")])
    ),

    "Total savings" => (
        adj  = clean_se(conley_raw[3, Symbol("=\"(1)\"")]),
        main = clean_se(conley_raw[5, Symbol("=\"(1)\"")]),
        nbhd = clean_se(conley_raw[7, Symbol("=\"(1)\"")])
    ),

    "Total loans" => (
        adj  = clean_se(conley_raw[3, Symbol("=\"(2)\"")]),
        main = clean_se(conley_raw[5, Symbol("=\"(2)\"")]),
        nbhd = clean_se(conley_raw[7, Symbol("=\"(2)\"")])
    ),

    "Owns land" => (
        adj  = clean_se(conley_raw[3, Symbol("=\"(3)\"")]),
        main = clean_se(conley_raw[5, Symbol("=\"(3)\"")]),
        nbhd = clean_se(conley_raw[7, Symbol("=\"(3)\"")])
    )
)

println(conley)


# Exporting results
cols_order = [
    "Annualized expenditure",
    "Total savings",
    "Total loans",
    "Owns land"
]

function getrow(df, nm)
    df[df.col .== nm, :]
end

lines = String[]
push!(lines, "{")
push!(lines, raw"\def\sym#1{\ifmmode^{#1}\else\(^{#1}\)\fi}")
push!(lines, raw"\begin{tabular*}{\hsize}{@{\hskip\tabcolsep\extracolsep\fill}l*{5}{c}}")
push!(lines, raw"\toprule")
push!(lines, raw"&\multicolumn{1}{c}{Annualized Expenditure \\ (Rs. per year)}&\multicolumn{1}{c}{Annualized Expenditure \\ (Rs. per year)}&\multicolumn{1}{c}{Total savings \\ (Rs.)}&\multicolumn{1}{c}{Total loans \\ (Rs.)}&\multicolumn{1}{c}{Owns land \\ (\%)}\\")
push!(lines, raw"&\multicolumn{1}{c}{(1)}&\multicolumn{1}{c}{(2)}&\multicolumn{1}{c}{(3)}&\multicolumn{1}{c}{(4)}&\multicolumn{1}{c}{(5)}\\")
push!(lines, raw"\midrule")

adj_cells = String[]
adj_se_cells = String[]
adj_conley_cells = String[]
for nm in cols_order
    r = getrow(table7, nm)
    c = conley[nm]
    push!(adj_cells, fmt_num(r.adjTE[1]) * stars(r.adjTE[1], r.se_adj[1]))
    push!(adj_se_cells, "(" * fmt_num(r.se_adj[1]) * ")")
    push!(adj_conley_cells, ismissing(c.adj) ? "" : "{" * fmt_num(c.adj) * "}")
end
push!(lines, "Adjusted TE (\$\\beta_T+0.36*\\beta_N\$) & " * join(adj_cells, " & ") * raw"\\")
push!(lines, " & " * join(adj_se_cells, " & ") * raw"\\")
push!(lines, " & " * join(adj_conley_cells, " & ") * raw"\\")

main_cells = String[]
main_se_cells = String[]
main_conley_cells = String[]
for nm in cols_order
    r = getrow(table7, nm)
    c = conley[nm]
    push!(main_cells, fmt_num(r.main[1]) * stars(r.main[1], r.se_main[1]))
    push!(main_se_cells, "(" * fmt_num(r.se_main[1]) * ")")
    push!(main_conley_cells, ismissing(c.main) ? "" : "{" * fmt_num(c.main) * "}")
end
push!(lines, "Main effect (\$\\beta_T\$) & " * join(main_cells, " & ") * raw"\\")
push!(lines, " & " * join(main_se_cells, " & ") * raw"\\")
push!(lines, " & " * join(main_conley_cells, " & ") * raw"\\")

nbhd_cells = String[]
nbhd_se_cells = String[]
nbhd_conley_cells = String[]
for nm in cols_order
    r = getrow(table7, nm)
    c = conley[nm]
    push!(nbhd_cells, fmt_num(r.nbhd[1]) * stars(r.nbhd[1], r.se_nbhd[1]))
    push!(nbhd_se_cells, "(" * fmt_num(r.se_nbhd[1]) * ")")
    push!(nbhd_conley_cells, ismissing(c.nbhd) ? "" : "{" * fmt_num(c.nbhd) * "}")
end
push!(lines, "Nbhd effect (\$0.36*\\beta_N\$) & " * join(nbhd_cells, " & ") * raw"\\")
push!(lines, " & " * join(nbhd_se_cells, " & ") * raw"\\")
push!(lines, " & " * join(nbhd_conley_cells, " & ") * raw"\\")

push!(lines, raw"\midrule")

survey_cells = [getrow(table7, nm).survey[1] for nm in cols_order]
push!(lines, "Survey & " * join(survey_cells, " & ") * raw"\\")

cm_cells = [fmt_num(getrow(table7, nm).control_mean[1]; digits=1) for nm in cols_order]
push!(lines, "Control mean & " * join(cm_cells, " & ") * raw"\\")

r2_cells = [fmt_r2(getrow(table7, nm).r2[1]) for nm in cols_order]
push!(lines, "Adjusted \begin{math}R^2\end{math} & " * join(r2_cells, " & ") * raw"\\")

obs_cells = [string(getrow(table7, nm).obs[1]) for nm in cols_order]
push!(lines, "Observations & " * join(obs_cells, " & ") * raw"\\")

push!(lines, raw"\bottomrule")
push!(lines, raw"\end{tabular*}")
push!(lines, "}")

open("$outDir/rep_table7.tex", "w") do io
    write(io, join(lines, "\n"))
end

println("Table VII exported.")