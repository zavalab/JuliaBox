# Combined figure for the April 2022 150-hour window.
# Top panel:    all three price profiles (LMP, $/MWh)
# Bottom panel: flexible power consumption for DAM Hub Average and DAM Panhandle Node
# Colors are matched between panels so each price profile links visually to its dispatch.
#
# Run from repo root:
#     julia --project=. plots/plot_price_power_april.jl

include("electricity_markets.jl")

using Plots, JSON

fig_dir  = joinpath(@__DIR__, "figures/eff_price")
data_dir = joinpath(@__DIR__, "..", "data", "ercot")

function load_power(path::String)
    Float64.(JSON.parsefile(path)["final_value_results"]["e_tot"])
end

e_avg = load_power(joinpath(data_dir, "base_avg.JSON"))
e_pan = load_power(joinpath(data_dir, "base_pan.JSON"))

wk_start = 72470
wk_end   = wk_start + 149
hours    = 1:150

# ── Top panel: price profiles ─────────────────────────────────────────────────
p_price = plot(hours, spp_arr_DAM[wk_start:wk_end];
    label         = "DAM Hub Average",
    color         = :dodgerblue4,
    linewidth     = 2.0,
    ylabel        = "LMP (\$/MWh)",
    legend        = :topright,
    grid          = true,
    xticks        = 0:25:150,
    xformatter    = _ -> "",
    left_margin   = 12Plots.mm,
    right_margin  = 8Plots.mm,
    bottom_margin = 2Plots.mm,
    top_margin    = 4Plots.mm)

plot!(p_price, hours, spp_arr_DAM_pan[wk_start:wk_end];
    label     = "DAM Panhandle Node",
    color     = :crimson,
    linewidth = 2.0)

plot!(p_price, hours, distrib_10[wk_start:wk_end];
    label     = "Distribution Pricing",
    color     = :darkorange,
    linewidth = 2.0,
    linestyle = :dash)

hline!(p_price, [0]; color = :black, linewidth = 0.8, linestyle = :dot, label = false)

# ── Bottom panel: power consumption ───────────────────────────────────────────
p_power = plot(hours, e_avg[wk_start:wk_end];
    label           = "DAM Hub Average",
    color           = :dodgerblue4,
    linewidth       = 1.4,
    seriestype      = :steppost,
    fillrange       = 0,
    fillalpha       = 0.1,
    fillcolor       = :dodgerblue4,
    ylabel          = "Power Consumption (MW)",
    xlabel          = "Time (hour)",
    legend          = false,
    grid            = true,
    xticks          = 0:25:150,
    left_margin     = 12Plots.mm,
    right_margin    = 8Plots.mm,
    bottom_margin   = 6Plots.mm,
    top_margin      = 2Plots.mm)

plot!(p_power, hours, e_pan[wk_start:wk_end];
    label      = "DAM Panhandle Node",
    color      = :crimson,
    linewidth  = 1.4,
    seriestype = :steppost,
    fillrange  = 0,
    fillalpha  = 0.1,
    fillcolor  = :crimson)

# ── Combine ───────────────────────────────────────────────────────────────────
fig = plot(p_price, p_power;
    layout = (2, 1),
    link   = :x,
    size   = (900, 850))

savefig(fig, joinpath(fig_dir, "price_power_april.pdf"))
savefig(fig, joinpath(fig_dir, "price_power_april.svg"))
println("Saved price_power_april.pdf/.svg to ", fig_dir)
