include("electrolyzer_struct.jl")
include("save_optimization.jl")
include("formulation.jl")

# Sensitivity analysis (Case Study 2) over an 11-year horizon.
# All cases use η_startup = 0.0204/500 as the base value except the
# startup degradation sweep (low_dst / high_dst), which intentionally varies it.

# Load 11-year ERCOT DAM average price series (no doubling)
DAM_11yr = DataFrame(XLSX.readtable((@__DIR__)*"/../data/ERCOT_DAM_AVG_2014-2024.xlsx", "Sheet1"))
spp_arr = Float64.(DAM_11yr[:, "SettlementPointPrice"])

# Base electrolyzer — all parameters held fixed unless noted per case
# ϕ=2.2 MW | ξ=0.65 | η_on=3.2 μV/hr | V_i=1.9 V | ℓ=10 yr
# η_startup=0.0204/500 | λ_H=3 $/kg | i=5% | CAPEX_plant=1816 $/kW
# CAPEX_stack=250 $/kW | ρ_sb=5%
θ_base = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10,
    0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

# --- Operating Degradation: vary η_overpotential (D. Lim et al. 2021) ---
θ_l_don = Electrolyzer(2.2, 0.65,
    1.0/1000000,        # LB: 1.0 μV/hr
    1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

θ_h_don = Electrolyzer(2.2, 0.65,
    5.4/1000000,        # UB: 5.4 μV/hr
    1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

# --- Startup Degradation: vary η_startup ---
θ_l_dst = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10,
    0.0,                # LB: 0 μV/start
    3, 0.05, 1816*1000, 250*1000, 0.05)

θ_h_dst = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10,
    0.0204*3/500,       # UB: 3× baseline = 122.4 μV/start
    3, 0.05, 1816*1000, 250*1000, 0.05)

# --- Electrical Efficiency: vary ξ_start (DOE targets) ---
θ_l_eff = Electrolyzer(2.2,
    0.60,               # LB: 60% LHV
    3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

θ_h_eff = Electrolyzer(2.2,
    0.70,               # UB: 70% LHV
    3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000, 0.05)

# --- Standby Load: vary ρ_sb ---
θ_l_sb = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000,
    0.01)               # LB: 1%

θ_h_sb = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000, 250*1000,
    0.10)               # UB: 10%

# --- Stack Cost: vary λ_CAPEX_Stack (Krishnan et al. 2023) ---
θ_l_stk = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000,
    150*1000,           # LB: $150/kW
    0.05)

θ_h_stk = Electrolyzer(2.2, 0.65, 3.2/1000000, 1.9, 10, 0.0204/500, 3, 0.05, 1816*1000,
    350*1000,           # UB: $350/kW
    0.05)

# Run the baseline and all 10 cases and save to data/tornado/.
# sb cases use a relaxed 3% gap consistent with prior results.
# run_and_save is defined in save_optimization.jl. Each case is wrapped in
# try/catch there: Gurobi MEMORY_LIMIT returns normally (best solution is saved
# at the achieved gap); Julia-level exceptions are logged and skipped so the
# remaining cases still run.

TORNADO = (@__DIR__)*"/../data/tornado/"

run_and_save("baseline", θ_base,   spp_arr, TORNADO*"baseline.JSON",  run_3st_opt)
run_and_save("low_don",  θ_l_don,  spp_arr, TORNADO*"low_don.JSON",  run_3st_opt)
run_and_save("high_don", θ_h_don,  spp_arr, TORNADO*"high_don.JSON", run_3st_opt)
run_and_save("low_dst",  θ_l_dst,  spp_arr, TORNADO*"low_dst.JSON",  run_3st_opt)
run_and_save("high_dst", θ_h_dst,  spp_arr, TORNADO*"high_dst.JSON", run_3st_opt)
run_and_save("low_eff",  θ_l_eff,  spp_arr, TORNADO*"low_eff.JSON",  run_3st_opt)
run_and_save("high_eff", θ_h_eff,  spp_arr, TORNADO*"high_eff.JSON", run_3st_opt)
run_and_save("low_sb",   θ_l_sb,   spp_arr, TORNADO*"low_sb.JSON",   run_3st_opt, gap=0.03)
run_and_save("high_sb",  θ_h_sb,   spp_arr, TORNADO*"high_sb.JSON",  run_3st_opt, gap=0.03)
run_and_save("low_stk",  θ_l_stk,  spp_arr, TORNADO*"low_stk.JSON",  run_3st_opt)
run_and_save("high_stk", θ_h_stk,  spp_arr, TORNADO*"high_stk.JSON", run_3st_opt)

# Two-state (on/off, no standby) model at baseline parameters (Table 6)
run_and_save("base_avg_2st", θ_base, spp_arr, TORNADO*"base_avg_2st.JSON", run_2st_opt)

println("Done. Sensitivity run complete — check data/tornado/ for results.")
