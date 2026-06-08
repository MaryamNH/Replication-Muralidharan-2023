using CSV
using DataFrames
using Statistics
using Printf


project_root = "C:/Users/marya/rep_dev"

dataDir = "$project_root/data"
codeDir = "$project_root/code"
outDir = "$project_root/rep_outputs/rep_outputs"


function clean_numeric_col(col)
    vals = replace.(string.(col), r"[^0-9\.\-]" => "")
    out = Vector{Float64}(undef, length(vals))
    for i in eachindex(vals)
        out[i] = isempty(vals[i]) ? NaN : parse(Float64, vals[i])
    end
    out
end

strip_tex_col(col) = replace.(string.(col), r"[^0-9*.sym{}\-]" => "")

secc_lpm = CSV.read(
    "$project_root/exhibits/tables/20210507_secc_income_lpm_same_spec_across_models.tex",
    DataFrame;
    delim = '&',
    skipto = 6,
    header = false
)

# Handle possible extra empty column
if ncol(secc_lpm) == 4
    rename!(secc_lpm, [:V1, :V2, :V3, :V4])
    select!(secc_lpm, [:V2, :V3, :V4])
elseif ncol(secc_lpm) == 3
    rename!(secc_lpm, [:V1, :V2, :V3])
else
    error("Unexpected number of columns in secc_lpm: $(ncol(secc_lpm))")
end

for c in names(secc_lpm)
    secc_lpm[!, c] = clean_numeric_col(secc_lpm[!, c])
end

rename!(secc_lpm, benef)


if Symbol("\\midrule") in propertynames(secc_lpm)
    select!(secc_lpm, Not(Symbol("\\midrule")))
end


function read_survey(file)

    tex = CSV.read(
        file,
        DataFrame;
        delim = '&',
        skipto = 6,
        header = false
    )

    n = ncol(tex)
    if n == 5
        rename!(tex, [:V1, :V2, :V3, :V4, :V5])
    elseif n == 4
        rename!(tex, [:V1, :V2, :V3, :V4])
    else
        error("Unexpected number of columns in $(file): $(n)")
    end

    for c in names(tex)
        tex[!, c] = strip_tex_col(tex[!, c])
    end

    # keep only rows with data in the 3rd bracket column
    tex = filter(:V4 => x -> !ismissing(x) && x != "", tex)

    # keep only the 3 beneficiary columns, drop row-label column and trailing empty column
    tex = tex[:, [:V2, :V3, :V4]]

    num = deepcopy(tex)

    for c in names(num)
        num[!, c] = clean_numeric_col(num[!, c])
    end

    rename!(tex, Symbol.(benef))
    rename!(num, Symbol.(benef))

    return tex, num
end

survey_75_tex, survey_75 = read_survey("$project_root/exhibits/tables/20210524_survey_income_cat_75_pct.tex")
survey_65_tex, survey_65 = read_survey("$project_root/exhibits/tables/20210524_survey_income_cat_65_pct.tex")
survey_55_tex, survey_55 = read_survey("$project_root/exhibits/tables/20210524_survey_income_cat_55_pct.tex")


benef = ["benef_low_bracket", "benef_mid_bracket", "benef_high_bracket"]
nonbenef = ["nonbenef_low_bracket", "nonbenef_mid_bracket", "nonbenef_high_bracket"]


# Crosswalk calculations (correct row-wise version)
survey_order = [
    ("75", survey_75, survey_75_tex),
    ("65", survey_65, survey_65_tex),
    ("55", survey_55, survey_55_tex)
]

crosswalk = DataFrame(
    nonbenef_low_bracket = Float64[],
    nonbenef_mid_bracket = Float64[],
    nonbenef_high_bracket = Float64[]
)

benef_tex_all = DataFrame(
    benef_low_bracket = String[],
    benef_mid_bracket = String[],
    benef_high_bracket = String[]
)

pct_labels = String[]
effect_labels = String[]

for (pct, s_num, s_tex) in survey_order

    push!(crosswalk, (
        2 * (secc_lpm[1, 1] - s_num[1, 1] / 2),
        2 * (secc_lpm[1, 2] - s_num[1, 2] / 2),
        2 * (secc_lpm[1, 3] - s_num[1, 3] / 2)
    ))
    push!(benef_tex_all, (s_tex[1, 1], s_tex[1, 2], s_tex[1, 3]))
    push!(pct_labels, "S = $(pct)%")
    push!(effect_labels, "Adjusted TE")

    push!(crosswalk, (
        sqrt(secc_lpm[2, 1]^2 + s_num[2, 1]^2),
        sqrt(secc_lpm[2, 2]^2 + s_num[2, 2]^2),
        sqrt(secc_lpm[2, 3]^2 + s_num[2, 3]^2)
    ))
    push!(benef_tex_all, (s_tex[2, 1], s_tex[2, 2], s_tex[2, 3]))
    push!(pct_labels, "")
    push!(effect_labels, "")

    push!(crosswalk, (
        2 * (secc_lpm[3, 1] - s_num[3, 1] / 2),
        2 * (secc_lpm[3, 2] - s_num[3, 2] / 2),
        2 * (secc_lpm[3, 3] - s_num[3, 3] / 2)
    ))
    push!(benef_tex_all, (s_tex[3, 1], s_tex[3, 2], s_tex[3, 3]))
    push!(pct_labels, "")
    push!(effect_labels, "Main effect")

    push!(crosswalk, (
        sqrt(secc_lpm[4, 1]^2 + s_num[4, 1]^2),
        sqrt(secc_lpm[4, 2]^2 + s_num[4, 2]^2),
        sqrt(secc_lpm[4, 3]^2 + s_num[4, 3]^2)
    ))
    push!(benef_tex_all, (s_tex[4, 1], s_tex[4, 2], s_tex[4, 3]))
    push!(pct_labels, "")
    push!(effect_labels, "")

    push!(crosswalk, (
        2 * (secc_lpm[5, 1] - s_num[5, 1] / 2),
        2 * (secc_lpm[5, 2] - s_num[5, 2] / 2),
        2 * (secc_lpm[5, 3] - s_num[5, 3] / 2)
    ))
    push!(benef_tex_all, (s_tex[5, 1], s_tex[5, 2], s_tex[5, 3]))
    push!(pct_labels, "")
    push!(effect_labels, "Nbhd effect")

    push!(crosswalk, (
        sqrt(secc_lpm[6, 1]^2 + s_num[6, 1]^2),
        sqrt(secc_lpm[6, 2]^2 + s_num[6, 2]^2),
        sqrt(secc_lpm[6, 3]^2 + s_num[6, 3]^2)
    ))
    push!(benef_tex_all, (s_tex[6, 1], s_tex[6, 2], s_tex[6, 3]))
    push!(pct_labels, "")
    push!(effect_labels, "")
end


# Format non-beneficiary values
for c in nonbenef
    crosswalk[!, c] .= round.(crosswalk[!, c], digits = 3)
    crosswalk[!, c] .= replace.(string.(crosswalk[!, c]), r"^(-)?0\." => s"\1.")
end

for i in 2:2:nrow(crosswalk)
    for c in nonbenef
        crosswalk[i, c] = "(" * string(crosswalk[i, c]) * ")"
    end
end


# Final combined table
full = hcat(
    DataFrame(pct = pct_labels, effect = effect_labels),
    benef_tex_all,
    crosswalk
)


function row_to_tex(row)
    join(string.(collect(row)), " & ") * " \\\\"
end

rows = String[]

for i in 1:nrow(full)

    pct = full.pct[i]
    eff = full.effect[i]

    benef_low  = full.benef_low_bracket[i]
    benef_mid  = full.benef_mid_bracket[i]
    benef_high = full.benef_high_bracket[i]

    non_low  = full.nonbenef_low_bracket[i]
    non_mid  = full.nonbenef_mid_bracket[i]
    non_high = full.nonbenef_high_bracket[i]

    if pct in ["S = 75%", "S = 65%", "S = 55%"]
        push!(rows, "\\midrule")
        push!(rows, row_to_tex((pct, "Adjusted TE", benef_low, benef_mid, benef_high, non_low, non_mid, non_high)))
    else
        if eff == ""
            push!(rows, row_to_tex(("", "", benef_low, benef_mid, benef_high, non_low, non_mid, non_high)))
        elseif eff == "Main effect"
            push!(rows, row_to_tex(("", "Main effect", benef_low, benef_mid, benef_high, non_low, non_mid, non_high)))
        elseif eff == "Nbhd effect"
            push!(rows, row_to_tex(("", "Nbhd effect", benef_low, benef_mid, benef_high, non_low, non_mid, non_high)))
        end
    end
end


rows2 = String[]
panel_counter = 0
i = 1

while i <= length(rows)

    r = rows[i]

    if occursin("S = 75\\%", r) || occursin("S = 65\\%", r) || occursin("S = 55\\%", r)
        panel_counter += 1

        push!(rows2, r)

        adj_se_row = rows[i + 1]
        if panel_counter == 2
            adj_se_row = replace(adj_se_row, "&  &", "& (Preferred) &")
        end
        adj_se_row = replace(adj_se_row, "&  &", "& (\$\\beta_{T}+0.36*\\beta_{N}\$) &")
        push!(rows2, adj_se_row)

        push!(rows2, rows[i + 2])
        main_se_row = rows[i + 3]
        main_se_row = replace(main_se_row, "&  &", "& (\$\\beta_T\$) &")
        push!(rows2, main_se_row)

        push!(rows2, rows[i + 4])
        nbhd_se_row = rows[i + 5]
        nbhd_se_row = replace(nbhd_se_row, "&  &", "& (\$0.36*\\beta_N\$) &")
        push!(rows2, nbhd_se_row)

        i += 6
    else
        push!(rows2, r)
        i += 1
    end
end

header = """
\\begin{tabular*}{\\hsize}{@{\\hskip\\tabcolsep\\extracolsep\\fill}ll*{6}{c}}
\\toprule
&&\\multicolumn{3}{c}{Beneficiaries}&\\multicolumn{3}{c}{Non-beneficiaries} \\\\
\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}
& & \\multicolumn{1}{c}{(1)} & \\multicolumn{1}{c}{(2)} & \\multicolumn{1}{c}{(3)} & \\multicolumn{1}{c}{(4)} & \\multicolumn{1}{c}{(5)} & \\multicolumn{1}{c}{(6)} \\\\
& & \\specialCellCenter{Lowest \\\\ bracket} & \\specialCellCenter{Middle \\\\ bracket} & \\specialCellCenter{Highest \\\\ bracket} & \\specialCellCenter{Lowest \\\\ bracket} & \\specialCellCenter{Middle \\\\ bracket} & \\specialCellCenter{Highest \\\\ bracket} \\\\
"""

footer = """
\\bottomrule
\\end{tabular*}
"""

full_tex = header * "\n" * join(rows2, "\n") * "\n" * footer

open("$outDir/rep_tablef7.tex", "w") do io
    write(io, full_tex)
end

println("Table F.7 exported.")