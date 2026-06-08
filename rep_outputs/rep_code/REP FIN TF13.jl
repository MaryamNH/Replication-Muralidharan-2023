using DataFrames
using CSV
using StatFiles
using Statistics
using StatsModels
using FixedEffectModels
using CovarianceMatrices
using Printf

project_root = "C:/Users/marya/rep_dev"

dataDir = "$project_root/data"
outDir  = "$project_root/rep_outputs/rep_outputs"

surveyDate = "20130826"


read_dta(path) = DataFrame(load(path))

function weighted_mean_nonmissing(x, w)
    s = 0.0
    sw = 0.0
    for i in eachindex(x)
        if !ismissing(x[i]) && !ismissing(w[i])
            s += Float64(x[i]) * Float64(w[i])
            sw += Float64(w[i])
        end
    end
    sw == 0 ? missing : s / sw
end

function topcode_indicator(x, treat)
    out = falses(length(x))
    for t in unique(skipmissing(treat))
        idx = findall(.!ismissing.(treat) .& (treat .== t))
        vals = collect(skipmissing(x[idx]))
        if !isempty(vals)
            p = quantile(vals, 0.995)
            for i in idx
                if !ismissing(x[i]) && x[i] > p
                    out[i] = true
                end
            end
        end
    end
    out
end

function coef_index(m, nm::String)
    findfirst(==(nm), coefnames(m))
end

coef_by_name(m, nm::String) = coef(m)[coef_index(m, nm)]

function se_by_name(m, nm::String)
    i = coef_index(m, nm)
    sqrt(vcov(m)[i, i])
end

function adj_effects(m)
    βT = coef_by_name(m, "treatment")
    βN = coef_by_name(m, "fraction_treated_20km")
    VT = vcov(m)

    iT = coef_index(m, "treatment")
    iN = coef_index(m, "fraction_treated_20km")

    adj = βT + 0.36 * βN
    se_adj = sqrt(VT[iT, iT] + 0.36^2 * VT[iN, iN] + 2 * 0.36 * VT[iT, iN])

    main = βT
    se_main = sqrt(VT[iT, iT])

    nbhd = 0.36 * βN
    se_nbhd = 0.36 * sqrt(VT[iN, iN])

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
        return Printf.format(Printf.Format("%." * string(digits) * "f"), x)
    end
end

function fmt_r2(x)
    s = @sprintf("%.3f", x)
    replace(s, r"^0" => "")
end

function safe_adjr2(m)
    try
        return adjr2(m)
    catch
        return r2(m)
    end
end

function find_baseline_var(df, candidates::Vector{Symbol})
    for c in candidates
        if c in propertynames(df)
            return c
        end
    end
    error("None of the baseline candidates found: $(candidates)")
end

df = read_dta("$dataDir/ObsToInclude_nrega.dta")
general = read_dta("$dataDir/$(surveyDate) APREGS Section General.dta")
strat = read_dta("$dataDir/20150421_mandalLevel_stratificationPC.dta")
spatial = read_dta("$dataDir/20190615_spatialExposure.dta")

rename!(df, Symbol.(names(df)))
rename!(general, Symbol.(names(general)))
rename!(strat, Symbol.(names(strat)))
rename!(spatial, Symbol.(names(spatial)))

df = innerjoin(df, general, on = :jcid, makeunique = true)
df = leftjoin(df, strat[:, [:did, :mid, :stratcomponent]], on = [:did, :mid])
df = leftjoin(df, spatial, on = [:did, :mid, :pid])

sort!(df, :jcid)
unique!(df, :jcid)

df.pweight = Float64.(df.pweight)
df.umid = groupindices(groupby(df, [:did, :mid]))

df.loan_tp995 = topcode_indicator(df.g2_totloanamt, df.treatment)

loan_specs = [
    ("Total",        :g2_totloanamt,    [:g2_totloanamt_y0, :g1_totloanamt_y0],    "Yes"),
    ("Formal",       :g2_formloanamt,   [:g2_formloanamt_y0, :g1_formloanamt_y0],  "Yes"),
    ("Semi-Formal",  :g2_sformloanamt,  [:g2_sformloanamt_y0, :g1_sformloanamt_y0],"Yes"),
    ("Informal",     :g2_informloanamt, [:g2_informloanamt_y0, :g1_informloanamt_y0],"Yes")
]

function run_loan_reg(data, outcome::Symbol, baseline::Union{Symbol,Nothing}; topcode=true)
    d = copy(data)

    if topcode
        d = d[.!d.loan_tp995, :]
    end

    d = d[.!ismissing.(d[!, outcome]) .& .!ismissing.(d.fraction_treated_20km), :]
    d.pwgt = d.pweight

    if baseline !== nothing
        d.laggeddepvar = d[!, baseline]
        f = @eval @formula($(outcome) ~ treatment + fraction_treated_20km + stratcomponent + laggeddepvar + fe(did))
    else
        f = @eval @formula($(outcome) ~ treatment + fraction_treated_20km + stratcomponent + fe(did))
    end

    m = reg(
        d,
        f,
        Vcov.cluster(:umid),
        weights = :pwgt
    )

    return m, d
end

type_results = DataFrame(
    name = String[],
    baseline_lag = String[],
    adjTE = Float64[],
    se_adjTE = Float64[],
    main = Float64[],
    se_main = Float64[],
    nbhd = Float64[],
    se_nbhd = Float64[],
    control_mean = Float64[],
    r2 = Float64[],
    obs = Int[]
)

models_type = Dict{String,Any}()
samples_type = Dict{String,DataFrame}()

for (name, outcome, bl_candidates, bl_label) in loan_specs
    blvar = find_baseline_var(df, bl_candidates)
    m, d = run_loan_reg(df, outcome, blvar; topcode=true)

    eff = adj_effects(m)
    cm = weighted_mean_nonmissing(d[d.treatment .== 0, outcome], d[d.treatment .== 0, :pwgt])

    push!(type_results, (
        name,
        bl_label,
        eff.adj,
        eff.se_adj,
        eff.main,
        eff.se_main,
        eff.nbhd,
        eff.se_nbhd,
        cm,
        safe_adjr2(m),
        nobs(m)
    ))

    models_type[name] = m
    samples_type[name] = d
end

function clean_loantype(x)
    if ismissing(x)
        return missing
    end
    s = strip(string(x))
    isempty(s) && return missing
    s = first(s, min(2, lastindex(s)))
    s = replace(s, ";" => "")
    try
        return parse(Int, s)
    catch
        return missing
    end
end

function maybe_float(x)
    ismissing(x) && return missing
    s = strip(string(x))
    isempty(s) && return missing
    try
        return parse(Float64, s)
    catch
        return missing
    end
end

function build_loan_purpose_balances(df)
    out = DataFrame(
        uniqueID = df.uniqueID,
        balance_lt_productive = zeros(Float64, nrow(df)),
        balance_lt_shock = zeros(Float64, nrow(df)),
        balance_lt_event = zeros(Float64, nrow(df)),
        balance_lt_durablesRE = zeros(Float64, nrow(df)),
        balance_lt_refi = zeros(Float64, nrow(df))
    )

    productive = Set([1, 2, 3, 15, 16])
    shock      = Set([4, 6, 7, 14])
    event      = Set([9, 10, 11])
    durablesRE = Set([12, 13, 17])
    refi       = Set([5, 8])

    loan_nums = Int[]
    for nm in propertynames(df)
        s = String(nm)
        m = match(r"^g2_(\d+)_a$", s)
        if m !== nothing
            push!(loan_nums, parse(Int, m.captures[1]))
        end
    end
    loan_nums = sort(unique(loan_nums))

    for j in loan_nums
        a = Symbol("g2_$(j)_a")
        c = Symbol("g2_$(j)_c")
        d = Symbol("g2_$(j)_d")

        if !(a in propertynames(df) && c in propertynames(df) && d in propertynames(df))
            continue
        end

        principal = df[!, a]
        loantype  = df[!, c]
        balance   = df[!, d]

        for i in 1:nrow(df)
            p = maybe_float(principal[i])
            lt = clean_loantype(loantype[i])
            b = maybe_float(balance[i])

            if ismissing(p) || p <= 0 || ismissing(lt) || ismissing(b)
                continue
            end

            if lt in productive
                out.balance_lt_productive[i] += b
            elseif lt in shock
                out.balance_lt_shock[i] += b
            elseif lt in event
                out.balance_lt_event[i] += b
            elseif lt in durablesRE
                out.balance_lt_durablesRE[i] += b
            elseif lt in refi
                out.balance_lt_refi[i] += b
            end
        end
    end

    out
end

purpose_df = build_loan_purpose_balances(df)
df = leftjoin(df, purpose_df, on = :uniqueID)

for nm in [:balance_lt_productive, :balance_lt_shock, :balance_lt_event, :balance_lt_durablesRE, :balance_lt_refi]
    df[!, nm] = coalesce.(df[!, nm], 0.0)
end

purpose_specs = [
    ("Productive",                :balance_lt_productive,  "No"),
    ("Smoothing a shock",         :balance_lt_shock,       "No"),
    ("Event",                     :balance_lt_event,       "No"),
    ("Durables or real estate",   :balance_lt_durablesRE,  "No"),
    ("Refinance",                 :balance_lt_refi,        "No")
]

purpose_results = DataFrame(
    name = String[],
    baseline_lag = String[],
    adjTE = Float64[],
    se_adjTE = Float64[],
    main = Float64[],
    se_main = Float64[],
    nbhd = Float64[],
    se_nbhd = Float64[],
    control_mean = Float64[],
    r2 = Float64[],
    obs = Int[]
)

models_purpose = Dict{String,Any}()
samples_purpose = Dict{String,DataFrame}()

for (name, outcome, bl_label) in purpose_specs
    m, d = run_loan_reg(df, outcome, nothing; topcode=false)

    eff = adj_effects(m)
    cm = weighted_mean_nonmissing(d[d.treatment .== 0, outcome], d[d.treatment .== 0, :pwgt])

    push!(purpose_results, (
        name,
        bl_label,
        eff.adj,
        eff.se_adj,
        eff.main,
        eff.se_main,
        eff.nbhd,
        eff.se_nbhd,
        cm,
        safe_adjr2(m),
        nobs(m)
    ))

    models_purpose[name] = m
    samples_purpose[name] = d
end

results = vcat(type_results, purpose_results)


conley = Dict{String,NamedTuple{(:adj, :main, :nbhd),Tuple{Union{Missing,Float64},Union{Missing,Float64},Union{Missing,Float64}}}}()

for nm in results.name
    conley[nm] = (adj = missing, main = missing, nbhd = missing)
end

function clean_conley_cell(x)
    s = String(x)
    s = replace(s, "=" => "")
    s = replace(s, "\"" => "")
    s = replace(s, "(" => "")
    s = replace(s, ")" => "")
    s = strip(s)
    isempty(s) && return missing
    parse(Float64, s)
end

conley_path = "$outDir/AdjLoans_alltypes.csv"
if isfile(conley_path)
    conley_raw = CSV.read(conley_path, DataFrame)
    rename!(conley_raw, Symbol.(names(conley_raw)))

    # Most common imported names from the Stata/Excel output
    rawcols = propertynames(conley_raw)

    if length(rawcols) >= 10
        c2  = rawcols[2]
        c3  = rawcols[3]
        c4  = rawcols[4]
        c5  = rawcols[5]
        c6  = rawcols[6]
        c7  = rawcols[7]
        c8  = rawcols[8]
        c9  = rawcols[9]
        c10 = rawcols[10]

        conley["Total"] = (
            adj = clean_conley_cell(conley_raw[3, c2]),
            main = clean_conley_cell(conley_raw[5, c2]),
            nbhd = clean_conley_cell(conley_raw[7, c2])
        )
        conley["Formal"] = (
            adj = clean_conley_cell(conley_raw[3, c3]),
            main = clean_conley_cell(conley_raw[5, c3]),
            nbhd = clean_conley_cell(conley_raw[7, c3])
        )
        conley["Semi-Formal"] = (
            adj = clean_conley_cell(conley_raw[3, c4]),
            main = clean_conley_cell(conley_raw[5, c4]),
            nbhd = clean_conley_cell(conley_raw[7, c4])
        )
        conley["Informal"] = (
            adj = clean_conley_cell(conley_raw[3, c5]),
            main = clean_conley_cell(conley_raw[5, c5]),
            nbhd = clean_conley_cell(conley_raw[7, c5])
        )
        conley["Productive"] = (
            adj = clean_conley_cell(conley_raw[3, c6]),
            main = clean_conley_cell(conley_raw[5, c6]),
            nbhd = clean_conley_cell(conley_raw[7, c6])
        )
        conley["Smoothing a shock"] = (
            adj = clean_conley_cell(conley_raw[3, c7]),
            main = clean_conley_cell(conley_raw[5, c7]),
            nbhd = clean_conley_cell(conley_raw[7, c7])
        )
        conley["Event"] = (
            adj = clean_conley_cell(conley_raw[3, c8]),
            main = clean_conley_cell(conley_raw[5, c8]),
            nbhd = clean_conley_cell(conley_raw[7, c8])
        )
        conley["Durables or real estate"] = (
            adj = clean_conley_cell(conley_raw[3, c9]),
            main = clean_conley_cell(conley_raw[5, c9]),
            nbhd = clean_conley_cell(conley_raw[7, c9])
        )
        conley["Refinance"] = (
            adj = clean_conley_cell(conley_raw[3, c10]),
            main = clean_conley_cell(conley_raw[5, c10]),
            nbhd = clean_conley_cell(conley_raw[7, c10])
        )
    end
end


col_order = [
    "Total",
    "Formal",
    "Semi-Formal",
    "Informal",
    "Productive",
    "Smoothing a shock",
    "Event",
    "Durables or real estate",
    "Refinance"
]

function getrow(df, nm)
    df[df.name .== nm, :]
end

lines = String[]
push!(lines, "{")
push!(lines, raw"\def\sym#1{\ifmmode^{#1}\else\(^{#1}\)\fi}")
push!(lines, raw"\begin{tabular}{l*{9}{c}}")
push!(lines, raw"\hline\hline")
push!(lines, raw"&\multicolumn{1}{c}{Total}&\multicolumn{3}{c}{By lending type}&\multicolumn{5}{c}{By purpose}\\\cmidrule(lr){2-2}\cmidrule(lr){3-5}\cmidrule(lr){6-10}")
push!(lines, raw"&\multicolumn{1}{c}{(1)}&\multicolumn{1}{c}{(2)}&\multicolumn{1}{c}{(3)}&\multicolumn{1}{c}{(4)}&\multicolumn{1}{c}{(5)}&\multicolumn{1}{c}{(6)}&\multicolumn{1}{c}{(7)}&\multicolumn{1}{c}{(8)}&\multicolumn{1}{c}{(9)}\\")
push!(lines, raw"& & Formal & Semi-Formal & Informal & Productive & \specialCellCenter{Smoothing \\ a shock} & Event & \specialCellCenter{Durables or \\ real estate} & Refinance\\")
push!(lines, raw"& & & & & & & & & \\")
push!(lines, raw"\hline")

# Adjusted TE
adj_cells = String[]
adj_se_cells = String[]
adj_conley_cells = String[]
for nm in col_order
    r = getrow(results, nm)
    c = conley[nm]
    push!(adj_cells, fmt_num(r.adjTE[1]) * stars(r.adjTE[1], r.se_adjTE[1]))
    push!(adj_se_cells, "(" * fmt_num(r.se_adjTE[1]) * ")")
    push!(adj_conley_cells, ismissing(c.adj) ? "" : "{" * fmt_num(c.adj) * "}")
end
push!(lines, "Adjusted TE & " * join(adj_cells, " & ") * raw"\\")
push!(lines, raw"($\beta_{T}+0.36*\beta_{N}$) & " * join(adj_se_cells, " & ") * raw"\\")
push!(lines, raw"\vspace{2mm} & " * join(adj_conley_cells, " & ") * raw"\\")

# Main effect
main_cells = String[]
main_se_cells = String[]
main_conley_cells = String[]
for nm in col_order
    r = getrow(results, nm)
    c = conley[nm]
    push!(main_cells, fmt_num(r.main[1]) * stars(r.main[1], r.se_main[1]))
    push!(main_se_cells, "(" * fmt_num(r.se_main[1]) * ")")
    push!(main_conley_cells, ismissing(c.main) ? "" : "{" * fmt_num(c.main) * "}")
end
push!(lines, raw"\quad Main effect & " * join(main_cells, " & ") * raw"\\")
push!(lines, raw"\quad ($\beta_T$) & " * join(main_se_cells, " & ") * raw"\\")
push!(lines, raw"\vspace{2mm} & " * join(main_conley_cells, " & ") * raw"\\")

# Nbhd effect
nbhd_cells = String[]
nbhd_se_cells = String[]
nbhd_conley_cells = String[]
for nm in col_order
    r = getrow(results, nm)
    c = conley[nm]
    push!(nbhd_cells, fmt_num(r.nbhd[1]) * stars(r.nbhd[1], r.se_nbhd[1]))
    push!(nbhd_se_cells, "(" * fmt_num(r.se_nbhd[1]) * ")")
    push!(nbhd_conley_cells, ismissing(c.nbhd) ? "" : "{" * fmt_num(c.nbhd) * "}")
end
push!(lines, raw"\quad Nbhd effect & " * join(nbhd_cells, " & ") * raw"\\")
push!(lines, raw"\quad($0.36*\beta_N$) & " * join(nbhd_se_cells, " & ") * raw"\\")
push!(lines, " & " * join(nbhd_conley_cells, " & ") * raw"\\")
push!(lines, raw"\hline")

# Baseline lag
push!(lines, "Baseline lag & " * join([getrow(results, nm).baseline_lag[1] for nm in col_order], " & ") * raw"\\")

# Control mean
cm_cells = [fmt_num(getrow(results, nm).control_mean[1]; digits = 1) for nm in col_order]
push!(lines, "Control mean & " * join(cm_cells, " & ") * raw"\\")

# Adjusted R2
r2_cells = [fmt_r2(getrow(results, nm).r2[1]) for nm in col_order]
push!(lines, "Adjusted \\begin{math}R^2\\end{math} & " * join(r2_cells, " & ") * raw"\\")

# Obs
obs_cells = [string(getrow(results, nm).obs[1]) for nm in col_order]
push!(lines, "Observations & " * join(obs_cells, " & ") * raw"\\")

push!(lines, raw"\hline\hline")
push!(lines, raw"\end{tabular}")
push!(lines, "}")

open("$outDir/rep_tablef13.tex", "w") do io
    write(io, join(lines, "\n"))
end

println("Loans table exported to $outDir/rep_tablef13.tex")