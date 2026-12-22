const FINITE_DIFFERENCE, GAB_DERIVATIVE = "finite difference", "GAB"
const ALPHA_METHODS = [FINITE_DIFFERENCE, GAB_DERIVATIVE]
const DIFFUSIVITY_MODELS = ["Fickian", "Berens-Hopfenberg", "Modified Berens-Hopfenberg"]

"""
Everything needed to discuss what controls penetrant diffusion, step by step (see [`TransportAnalysis`](@ref) constructor).
Quantities that could not be calculated are `nothing`.
"""
struct TransportAnalysis{ISO, GT}
    isotherm::ISO
    gab_model::GT
    finite_difference_alphas
    gab_alphas
    alpha_method::String
    diffusivities   # cm2/s, `missing` for steps without kinetics
    mobilities      # cm2/s
    clustering::Union{ZimmLundbergAnalysis, Nothing}
    penetrant_molar_volume
end

"""
    TransportAnalysis(isotherm, [gab_model]; [diffusivities], [penetrant_molar_volume], [alpha_method])

Combine sorption and kinetics to split diffusivity into its contributions, `D = L * α`:
- α, the thermodynamic factor ∂ln(a)/∂ln(ω), from finite differences and (if `gab_model` is given) the GAB derivative
- L, the kinetic mobility, using the α chosen by `alpha_method`
- the Zimm-Lundberg average cluster size, if `gab_model` and `penetrant_molar_volume` (cm3/mol) are given

`isotherm` needs activities, concentrations, polymer density and penetrant molecular weight.
`diffusivities` may cover only the first few steps. α is evaluated at the final activity of each step.
"""
function TransportAnalysis(isotherm::IsothermData, gab_model=nothing;
    diffusivities=[], penetrant_molar_volume=missing, alpha_method=FINITE_DIFFERENCE)

    n = num_steps(isotherm)
    if length(diffusivities) > n
        throw(ArgumentError("There are $(length(diffusivities)) diffusivities but only $n sorption steps."))
    end
    if alpha_method == GAB_DERIVATIVE && isnothing(gab_model)
        throw(ArgumentError("The GAB thermodynamic factor method needs a GAB fit, which is not available for this data."))
    end
    acts = activities(isotherm; component=1)

    fd_alphas = n >= 2 ? ThermodynamicFactorAnalysis(isotherm).thermodynamic_factors : nothing
    gab_alphas = isnothing(gab_model) ? nothing :
        gab_thermodynamic_factors(gab_model, acts, polymer_density(isotherm), molecular_weights(isotherm)[1])

    alphas = alpha_method == GAB_DERIVATIVE ? gab_alphas : fd_alphas
    all_diffusivities = vcat(collect(Any, diffusivities), fill(missing, n - length(diffusivities)))
    mobilities = isnothing(alphas) ? fill(missing, n) : all_diffusivities ./ alphas

    clustering = isnothing(gab_model) || ismissing(penetrant_molar_volume) ? nothing :
        ZimmLundbergAnalysis(gab_model, collect(acts), penetrant_molar_volume)

    return TransportAnalysis(isotherm, gab_model, fd_alphas, gab_alphas, alpha_method,
        all_diffusivities, mobilities, clustering, penetrant_molar_volume)
end

"Thermodynamic factors from the analytical derivative of a GAB fit. GAB is written in activity, so no pressure conversion is needed."
function gab_thermodynamic_factors(gab::GABModel, acts, polymer_density, penetrant_mw)
    activity_based_model = GABModel(gab.cp, gab.k, gab.a, identity, identity)
    return ThermodynamicFactorAnalysis(collect(acts), polymer_density, penetrant_mw, activity_based_model, identity).thermodynamic_factors
end

"Write the per-step summary and, when a GAB fit exists, smooth curves for plotting."
function SorptionModels.write_analysis(analysis::TransportAnalysis, workbook::XLSX.XLSXFile; name="Transport Summary", curve_points=50)
    sheet = TT.add_sheet!(workbook, name)
    isotherm = analysis.isotherm
    n = num_steps(isotherm)

    sheet[1, 1] = "D = L * α, where L is the kinetic mobility and α = ∂ln(a)/∂ln(ω) is the thermodynamic factor (evaluated at the end of each step)."
    sheet[2, 1] = "L uses α from: $(analysis.alpha_method)"
    sheet[3, 1] = "GAB uncertainties treat the fitted parameters as uncorrelated, so they are conservative."

    row, col = 5, 1
    col = TT.write_column!(sheet, row, col, "Step", 1:n; errors=false)
    col = TT.write_column!(sheet, row, col, "Activity", activities(isotherm; component=1))
    col = TT.write_column!(sheet, row, col, "Concentration (CC/CC)", concentration(isotherm; component=1))
    col = TT.write_column!(sheet, row, col, "Concentration (g/g)", concentration(isotherm; component=1, gas_units=:g, pol_units=:g))
    col = TT.write_column!(sheet, row, col, "Mass fraction (ω)", penetrant_mass_fractions(isotherm; component=1))
    optional_columns = [
        "α (finite difference)" => analysis.finite_difference_alphas,
        "α (GAB)" => analysis.gab_alphas,
        "D (cm2/s)" => all(ismissing, analysis.diffusivities) ? nothing : analysis.diffusivities,
        "L (cm2/s)" => all(ismissing, analysis.mobilities) ? nothing : analysis.mobilities,
        "Avg. cluster size" => isnothing(analysis.clustering) ? nothing : analysis.clustering.average_cluster_size,
    ]
    for (header, values) in optional_columns
        if !isnothing(values) col = TT.write_column!(sheet, row, col, header, values) end
    end

    if !isnothing(analysis.gab_model) write_transport_curves(analysis, workbook, curve_points) end
    return nothing
end

"Smooth GAB-derived curves (nominal parameter values) from near zero up to the highest measured activity."
function write_transport_curves(analysis::TransportAnalysis, workbook, curve_points)
    strip = strip_measurement_to_value
    gab = GABModel(strip(analysis.gab_model.cp), strip(analysis.gab_model.k), strip(analysis.gab_model.a))
    max_activity = maximum(strip(collect(activities(analysis.isotherm; component=1))))
    acts = collect(range(max_activity / curve_points, max_activity, length=curve_points))
    density, mw = strip(polymer_density(analysis.isotherm)), strip(molecular_weights(analysis.isotherm)[1])

    sheet = TT.add_sheet!(workbook, "Transport Curves")
    col = TT.write_column!(sheet, 1, 1, "Activity", acts; errors=false)
    col = TT.write_column!(sheet, 1, col, "GAB concentration (CC/CC)", a_predict_concentration(gab, acts); errors=false)
    col = TT.write_column!(sheet, 1, col, "α (GAB)", gab_thermodynamic_factors(gab, acts, density, mw); errors=false)
    if !ismissing(analysis.penetrant_molar_volume)
        clusters = ZimmLundbergAnalysis(gab, acts, strip(analysis.penetrant_molar_volume)).average_cluster_size
        TT.write_column!(sheet, 1, col, "Avg. cluster size", clusters; errors=false)
    end
end
