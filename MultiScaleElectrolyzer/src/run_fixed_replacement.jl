include("electrolyzer_struct.jl")
include("save_optimization.jl")
include("formulation.jl")

# Value of long-term multi-scale optimization (Section 4.1.1, Table 3).
# Fixed stack replacement schedule following the DOE 10-year stack lifetime:
# replacement is forced at the end of years 10 and 20 of the 22-year horizon
# (ERCOT hub average prices), for flexible and non-flexible operation. The
# optimal-replacement counterparts are the base cases from run_casestudy.jl.

# 22-year horizon: the 2014-2024 hourly series replicated
DAM_11yr = DataFrame(XLSX.readtable((@__DIR__)*"/../data/ERCOT_DAM_AVG_2014-2024.xlsx", "Sheet1"))
spp_arr = Float64.(DAM_11yr[:, "SettlementPointPrice"])
DAM_22yr_avg = vcat(spp_arr, spp_arr)

θ_basecase = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10,
    0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

FIXED_REPLACE_YEARS = [10, 20]   # stack replaced at hours 87,601 and 175,201
OUT = (@__DIR__)*"/../data/fixed_replacement/"

# Fix z_replace to 1 in the given years and 0 otherwise
function fix_replacement!(model, replace_years)
    z = model[:z_replace]
    for y in axes(z, 1)
        fix(z[y], y in replace_years ? 1.0 : 0.0; force=true)
    end
end

# Build the model, fix the replacement schedule, then solve (1% MIP gap)
function run_fixed(builder, θ, prices, filename)
    t = @elapsed begin
        model = builder(θ, prices; gap=0.01, solve=false)
        fix_replacement!(model, FIXED_REPLACE_YEARS)
        optimize!(model)
    end
    pop_and_save(model, t, θ, OUT*filename)
end

# Non-flexible (always on): solved in presolve, seconds
run_fixed(run_3st_opt_constant, θ_basecase, DAM_22yr_avg, "nonflex_fixed10_avg.JSON")
# Flexible (MILP over the full 22-year horizon)
run_fixed(run_3st_opt, θ_basecase, DAM_22yr_avg, "flex_fixed10_avg.JSON")
