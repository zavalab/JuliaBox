include("electrolyzer_struct.jl")
include("save_optimization.jl")
include("formulation.jl")

# Value of flexibility under price caps (Section 4.1.2, Table 4).
# The 11-year (2014-2024) ERCOT hub average series, not replicated, with prices
# capped as p = min(p, cap) at $250, $500 and $1000/MWh, plus the uncapped
# reference. Flexible and non-flexible operation, optimal replacement, 1% MIP gap.
# Flexible capped runs are warm-started from the uncapped flexible solution
# (same constraints, so it remains feasible).

DAM_11yr = DataFrame(XLSX.readtable((@__DIR__)*"/../data/ERCOT_DAM_AVG_2014-2024.xlsx", "Sheet1"))
spp_arr = Float64.(DAM_11yr[:, "SettlementPointPrice"])

θ_basecase = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10,
    0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

PRICE_CAPS = [Inf, 1000.0, 500.0, 250.0]   # Inf = uncapped reference (run first)
OUT = (@__DIR__)*"/../data/pricecap/"
captag(cap) = isinf(cap) ? "nocap" : "cap$(Int(cap))"

# Set binary start values from a saved result
function warm_start_from!(model, resultfile)
    isfile(resultfile) || return false
    vals = JSON.parsefile(resultfile)["final_value_results"]
    for v in ["z_on", "z_sb", "z_off", "z_start", "z_replace"]
        x = model[Symbol(v)]
        length(vals[v]) == length(x) || return false
        set_start_value.(vec(Array(x)), round.(Float64.(vals[v])))
    end
    return true
end

for dispatch in ["nonflex", "flex"], cap in PRICE_CAPS
    prices = min.(spp_arr, cap)
    filename = "$(dispatch)_11yr_$(captag(cap))_avg.JSON"
    println("Running $filename ($(count(>(cap), spp_arr)) hours capped)...")
    builder = dispatch == "flex" ? run_3st_opt : run_3st_opt_constant
    t = @elapsed begin
        model = builder(θ_basecase, prices; gap=0.01, solve=false)
        if dispatch == "flex" && !isinf(cap)
            warm_start_from!(model, OUT*"flex_11yr_nocap_avg.JSON")
        end
        optimize!(model)
    end
    pop_and_save(model, t, θ_basecase, OUT*filename)
end
