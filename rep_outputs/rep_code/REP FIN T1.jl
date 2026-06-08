using DataFrames
using ReadStatTables
using Statistics
using FixedEffectModels
using CovarianceMatrices
using PrettyTables
using StatsBase
using Printf

project_root = "C:/Users/marya/rep_dev"

dataDir = "$project_root/data"
codeDir = "$project_root/code"
outDir  = "$project_root/rep_outputs/rep_outputs"

function read_dta(path)
    DataFrame(readstat(path))
end

obs = read_dta("$dataDir/ObsToInclude_nrega.dta")
survey = read_dta("$dataDir/20210601 APREGS Section General.dta")
strata = read_dta("$dataDir/20150421_mandalLevel_stratificationPC.dta")
spatial = read_dta("$dataDir/20190615_spatialExposure.dta")

df = innerjoin(obs, survey, on = :jcid, makeunique = true)
df = leftjoin(df, strata[:, [:did,:mid,:stratcomponent]], on = [:did,:mid])
df = leftjoin(df, spatial, on=[:did,:mid,:pid])

unique!(df, :jcid)
sort!(df, :jcid)

df.pweight = Float64.(df.pweight)
 
df.e4_totincome_nobl = df.e4_totincome

df.total_wage_labor =
    df.e4_4_y_nonApregsAgLaborIncome .+
    df.e4_5_y_physicalLaborIncome

df.total_self_emp =
    df.e4_y_land_animalIncome .+
    df.e4_10_y_entrepeneurIncome

df.land_IncomePerAcre =
    df.e4_6_y_ownLandIncome ./ replace(df.e6_7_recode_combined, 0 => missing)

for t in [5,4,3,2,1,0.5]

    v = Symbol("e6_7_land_trunc$(replace(string(t),"."=>""))")

    df[!,v] =
        ifelse.(
            .!ismissing.(df.e6_7_recode_combined) .&
            (df.e6_7_recode_combined .>= t),
            df.e6_7_recode_combined,
            missing
        )

    out = Symbol("land_IncomePerAcre_trunc$(replace(string(t),"."=>""))")

    df[!,out] =
        df.e4_6_y_ownLandIncome ./ df[!,v]

end

function winsor(v,p)

    vals = collect(skipmissing(v))

    lo = quantile(vals,0.0)
    hi = quantile(vals,p)

    clamp.(v,lo,hi)
end


pct = combine(groupby(df, :treatment)) do d
    (p995_income = quantile(skipmissing(d.e4_totincome), 0.995),)
end

df = leftjoin(df, pct, on = :treatment)

df.inc_tp995 =
    coalesce.(df.e4_totincome .> df.p995_income, false)

df.land_IncomePerAcre_win99 =
    winsor(df.land_IncomePerAcre,0.99)

df.land_IncomePerAcre_win95 =
    winsor(df.land_IncomePerAcre,0.95)

#function topcode_indicator(df,var)

 #   pct = combine(groupby(df,:treatment)) do d
  #      (p995 = quantile(skipmissing(d[!,var]),0.995),)
   # end

   # df = leftjoin(df,pct,on=:treatment)

   # map((x,p)-> x>p, df[!,var], df.p995)

#end

df.laggeddepvar = zeros(nrow(df))

function run_reg(df,outcome)

    df2 = df[
    .!df.inc_tp995 .&
    .!ismissing.(df.fraction_treated_20km),
    :
    ]
    
    if outcome == :e4_totincome
    df2[!, :laggeddepvar] = coalesce.(df2.e5_totincome_y0, 0)
    else
    df2[!, :laggeddepvar] .= 0
    end

    f = Term(outcome) ~
    Term(:fraction_treated_20km) +
    Term(:treatment) +
    Term(:stratcomponent) +
    Term(:laggeddepvar) +
    fe(:did)

    reg(
    df2,
    f,
    Vcov.cluster(:umid),
    weights = :pweight
    )
end

function adjusted_te(m)

    cn = coefnames(m)

    iT = findfirst(==("treatment"), cn)
    iN = findfirst(==("fraction_treated_20km"), cn)

    βT = coef(m)[iT]
    βN = coef(m)[iN]

    βT + 0.36 * βN

end

function adjusted_se(m)

    V = vcov(m)

    iT = findfirst(==("treatment"),coefnames(m))
    iN = findfirst(==("fraction_treated_20km"),coefnames(m))

    sqrt(
        V[iT,iT] +
        0.36^2 * V[iN,iN] +
        2*0.36 * V[iT,iN]
    )

end

function main_effect(m)

    coef(m)[findfirst(==("treatment"), coefnames(m))]

end

function nbhd_effect(m)

    0.36 * coef(m)[findfirst(==("fraction_treated_20km"), coefnames(m))]

end

function main_se(m)

    V = vcov(m)
    i = findfirst(==("treatment"),coefnames(m))

    sqrt(V[i,i])

end

function nbhd_se(m)

    V = vcov(m)
    i = findfirst(==("fraction_treated_20km"), coefnames(m))

    0.36 * sqrt(V[i,i])

end

function nbhd_effect(m)

    i = findfirst(==("fraction_treated_20km"),coefnames(m))

    0.36 * coef(m)[i]

end

function control_mean(df, outcome)
    df2 = df[
        (df.treatment .== 0) .&
        .!coalesce.(df.inc_tp995, false) .&
        .!ismissing.(df.fraction_treated_20km),
        :
    ]

    mask = .!ismissing.(df2[!, outcome])
    values = df2[mask, outcome]
    weights = df2[mask, :pweight]

    sum(values .* weights) / sum(weights)
end

outcomes = [
:e4_totincome,
:e4_1_y_apregsincome,
:total_wage_labor,
:total_self_emp,
:e4_y_otherIncome
]

models = Dict()

for o in outcomes
    models[o] = run_reg(df,o)
end

table = DataFrame(
Outcome = String[],
AdjTE = Float64[],
se_adjTE=Float64[],
Main = Float64[],
MainSE = Float64[],
Nbhd = Float64[],
NbhdSE = Float64[],
ControlMean = Float64[],
N = Int[]
)

for o in outcomes

    m = models[o]

    push!(table,(
    string(o),
    adjusted_te(m),
    adjusted_se(m),
    main_effect(m),
    main_se(m),
    nbhd_effect(m),
    nbhd_se(m),
    control_mean(df,o),
    nobs(m)
))
end


# Build table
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

cols_order = [
    "e4_totincome",
    "e4_1_y_apregsincome",
    "total_wage_labor",
    "total_self_emp",
    "e4_y_otherIncome"
]

col_labels = Dict(
    "e4_totincome"           => "Total",
    "e4_1_y_apregsincome"    => "NREGA",
    "total_wage_labor"       => "Wage labor",
    "total_self_emp"         => "Self- employment",
    "e4_y_otherIncome"       => "Misc."
)

baseline_row = Dict(
    "e4_totincome"           => "Yes",
    "e4_1_y_apregsincome"    => "No",
    "total_wage_labor"       => "No",
    "total_self_emp"         => "No",
    "e4_y_otherIncome"       => "No"
)


r2_map = Dict(
    "e4_totincome"        => adjr2(models[:e4_totincome]),
    "e4_1_y_apregsincome" => adjr2(models[:e4_1_y_apregsincome]),
    "total_wage_labor"    => adjr2(models[:total_wage_labor]),
    "total_self_emp"      => adjr2(models[:total_self_emp]),
    "e4_y_otherIncome"    => adjr2(models[:e4_y_otherIncome])
)

function getrow_t1(df, nm)
    df[df.Outcome .== nm, :]
end

lines = String[]

push!(lines, "{")
push!(lines, raw"\def\sym#1{\ifmmode^{#1}\else\(^{#1}\)\fi}")
push!(lines, raw"\begin{tabular*}{\hsize}{@{\hskip\tabcolsep\extracolsep\fill}l*{5}{c}}")
push!(lines, raw"\toprule")
push!(lines, raw"&\multicolumn{1}{c}{(1)}&\multicolumn{1}{c}{(2)}&\multicolumn{1}{c}{(3)}&\multicolumn{1}{c}{(4)}&\multicolumn{1}{c}{(5)}\\")
push!(lines,
    "&" *
    join([col_labels[x] for x in cols_order], " & ") *
    raw"\\"
)
push!(lines, raw"& & & & & \\")
push!(lines, raw"\midrule")

adj_cells = String[]
adj_se_cells = String[]

for nm in cols_order
    r = getrow_t1(table, nm)
    push!(adj_cells, fmt_num(r.AdjTE[1]) * stars(r.AdjTE[1], r.se_adjTE[1]))
    push!(adj_se_cells, "(" * fmt_num(r.se_adjTE[1]) * ")")
end

push!(lines, raw"Adjusted TE & " * join(adj_cells, " & ") * raw"\\")
push!(lines, raw"($\beta_{T}+0.36*\beta_{N}$) & " * join(adj_se_cells, " & ") * raw"\\")
push!(lines, raw"\vspace{2mm} & & & & & \\")

main_cells = String[]
main_se_cells = String[]

for nm in cols_order
    r = getrow_t1(table, nm)
    push!(main_cells, fmt_num(r.Main[1]) * stars(r.Main[1], r.MainSE[1]))
    push!(main_se_cells, "(" * fmt_num(r.MainSE[1]) * ")")
end

push!(lines, raw"Main effect & " * join(main_cells, " & ") * raw"\\")
push!(lines, raw"($\beta_T$) & " * join(main_se_cells, " & ") * raw"\\")
push!(lines, raw"\vspace{2mm} & & & & & \\")

nbhd_cells = String[]
nbhd_se_cells = String[]

for nm in cols_order
    r = getrow_t1(table, nm)
    push!(nbhd_cells, fmt_num(r.Nbhd[1]) * stars(r.Nbhd[1], r.NbhdSE[1]))
    push!(nbhd_se_cells, "(" * fmt_num(r.NbhdSE[1]) * ")")
end

push!(lines, raw"Nbhd effect & " * join(nbhd_cells, " & ") * raw"\\")
push!(lines, raw"($0.36*\beta_N$) & " * join(nbhd_se_cells, " & ") * raw"\\")
push!(lines, raw"& & & & & \\")
push!(lines, raw"\midrule")

push!(lines,
    "Baseline & " *
    join([baseline_row[x] for x in cols_order], " & ") *
    raw"\\"
)

cm_cells = String[]
for nm in cols_order
    r = getrow_t1(table, nm)
    push!(cm_cells, fmt_num(r.ControlMean[1]; digits=1))
end
push!(lines, "Control mean & " * join(cm_cells, " & ") * raw"\\")

r2_cells = [fmt_r2(r2_map[nm]) for nm in cols_order]
push!(lines, "Adjusted \\begin{math}R^2\\end{math} & " * join(r2_cells, " & ") * raw"\\")

obs_cells = String[]
for nm in cols_order
    r = getrow_t1(table, nm)
    push!(obs_cells, string(r.N[1]))
end
push!(lines, "Observations & " * join(obs_cells, " & ") * raw"\\")

push!(lines, raw"\bottomrule")
push!(lines, raw"\end{tabular*}")
push!(lines, "}")

open("$outDir/rep_table1.tex", "w") do io
    write(io, join(lines, "\n"))
end

println("Table I exported.")