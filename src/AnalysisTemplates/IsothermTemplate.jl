"""
Analyze an isotherm that is already known (gravimetric, literature, or previously processed), optionally with diffusivities.
Fits sorption models, then separates thermodynamic, kinetic, and clustering effects with [`TransportAnalysis`](@ref).
"""
struct IsothermTemplate end

module IsothermTemplateHelper
    using ..TemplateTools: Field, YES_NO
    import ..ALPHA_METHODS, ..FINITE_DIFFERENCE

    const sheet_name = "Isotherm Input"
    const default_file_name = "Isotherm Analysis Template (rename this!).xlsx"

    const ACTIVITY, PRESSURE = "activity", "pressure (MPa)"
    const CC_CC, G_G, WEIGHT_PERCENT = "cc/cc", "g/g", "wt% (g per 100 g polymer)"

    const fields = [
        Field(:polymer, "Polymer name"),
        Field(:penetrant, "Penetrant name"),
        Field(:temperature, "Temperature (K)"; err=0),
        Field(:density, "Polymer density (g/cm3)"; err=0, required=true),
        Field(:mw, "Penetrant MW (g/mol)"; err=0, required=true),
        Field(:vapor_pressure, "Vapor pressure (MPa)"; err=0, note="Converts between pressure and activity. Leave blank for supercritical gases."),
        Field(:molar_volume, "Penetrant liquid molar volume (cm3/mol)"; err=0, note="Enables Zimm-Lundberg clustering and Flory-Huggins (water: 18.07)."),
        Field(:x_type, "Isotherm x-axis"; default=ACTIVITY, options=[ACTIVITY, PRESSURE]),
        Field(:uptake_units, "Uptake units"; default=CC_CC, options=[CC_CC, G_G, WEIGHT_PERCENT]),
        Field(:alpha_method, "Thermodynamic factor method"; default=FINITE_DIFFERENCE, options=ALPHA_METHODS, note="Which α is used for the mobility, L."),
        Field(:fit_dual_mode, "Fit Dual Mode"; default="yes", options=YES_NO),
        Field(:fit_gab, "Fit GAB"; default="yes", options=YES_NO, note="Needs activities."),
        Field(:fit_flory_huggins, "Fit Flory-Huggins"; default="no", options=YES_NO, note="Needs activities and the liquid molar volume."),
        Field(:fit_desorption, "Fit sorption/desorption hysteresis"; default="no", options=YES_NO, note="Needs one sorption run followed by one desorption run."),
        Field(:curve_points, "Points in smooth curves"; default=50),
    ]
    const table_col, table_header_row = 6, 1
    const table_headers = ["Activity or pressure", "σ", "Uptake", "σ", "Diffusivity (cm2/s, optional)", "σ"]
end
const ITH = IsothermTemplateHelper

struct IsothermSetup{ISO}
    isotherm::ISO
    diffusivities::AbstractVector
    settings::Dict{Symbol, Any}
end

struct IsothermSystem
    setup::IsothermSetup
    dual_mode::Union{DualModeModel, Nothing}
    gab::Union{GABModel, Nothing}
    flory_huggins::Union{FloryHugginsModel, Nothing}
    desorption::Union{DualModeDesorption, Nothing}
    transport::Union{TransportAnalysis, Nothing}
    issues::Vector{String}
end

function generatetemplate(::IsothermTemplate, filepath=ITH.default_file_name)
    XLSX.openxlsx(filepath, mode="w"; enable_cache=true) do xf
        sheet = xf[1]
        XLSX.rename!(sheet, ITH.sheet_name)
        TT.write_fields!(sheet, ITH.fields)
        sheet[ITH.table_header_row, ITH.table_col] = ITH.table_headers
    end
    return nothing
end

"True if activities are real (given or from a vapor pressure), rather than a stand-in for an ideal gas."
has_activities(settings) = settings[:x_type] == ITH.ACTIVITY || !ismissing(settings[:vapor_pressure])

function readtemplate(::IsothermTemplate, path::AbstractString)
    sheet = XLSX.readxlsx(path)[ITH.sheet_name]
    settings = TT.read_fields(sheet, ITH.fields)
    x, uptake, diffusivities = TT.read_measurement_table(sheet, ITH.table_header_row + 1, ITH.table_col, 3; n_required=2)
    if length(x) < 2
        throw(ArgumentError("At least two isotherm steps are needed, found $(length(x)). Data should start in row $(ITH.table_header_row + 1)."))
    end
    last_diffusivity = findlast(!ismissing, diffusivities)
    diffusivities = isnothing(last_diffusivity) ? [] : diffusivities[1:last_diffusivity]

    density, mw, vapor_pressure = settings[:density], settings[:mw], settings[:vapor_pressure]
    if settings[:x_type] == ITH.ACTIVITY
        acts = x
        pressures = ismissing(vapor_pressure) ? nothing : x .* vapor_pressure
    else
        pressures = x
        # α only depends on relative changes in activity, so an ideal gas may use any reference (here, 1 MPa)
        acts = ismissing(vapor_pressure) ? x : x ./ vapor_pressure
    end

    cc_per_g_per_g = density * MembraneBase.CC_PER_MOL_STP / mw
    concentrations = settings[:uptake_units] == ITH.CC_CC ? uptake :
        settings[:uptake_units] == ITH.G_G ? uptake .* cc_per_g_per_g : uptake ./ 100 .* cc_per_g_per_g

    isotherm = IsothermData(; partial_pressures_mpa=pressures, concentrations_cc=concentrations, activities=acts,
        temperature_k=settings[:temperature], rho_pol_g_cm3=density, pen_mws_g_mol=mw)
    return IsothermSetup(isotherm, diffusivities, settings)
end

"Dual mode is a function of pressure. Without a vapor pressure it is fit to activity, so `b` and `kd` are per unit activity."
function dual_mode_isotherm(isotherm)
    if !isnothing(partial_pressures(isotherm)) return isotherm end
    return IsothermData(; partial_pressures_mpa=collect(activities(isotherm; component=1)), concentrations_cc=collect(concentration(isotherm; component=1)))
end

function IsothermSystem(setup::IsothermSetup)
    settings, isotherm, issues = setup.settings, setup.isotherm, String[]
    molar_volume = settings[:molar_volume]
    wants(key) = TT.is_yes(settings[key])
    acts, concs = collect(activities(isotherm; component=1)), collect(concentration(isotherm; component=1))

    dual_mode = !wants(:fit_dual_mode) ? nothing : TT.attempt("Dual Mode", issues) do
        TT.require_finite(fit_model(DualMode(), dual_mode_isotherm(isotherm); uncertainty_method=:JackKnife), :ch, :b, :kd)
    end
    gab = !(wants(:fit_gab) && has_activities(settings)) ? nothing : TT.attempt("GAB", issues) do
        TT.require_finite(fit_gab_model(acts, concs; uncertainty_method=:JackKnife), :cp, :k, :a)
    end
    flory_huggins = !wants(:fit_flory_huggins) ? nothing : TT.attempt("Flory-Huggins", issues) do
        if ismissing(molar_volume) || !has_activities(settings)
            throw(ArgumentError("needs activities and the penetrant liquid molar volume."))
        end
        strip = strip_measurement_to_value
        fit_model(FloryHuggins(), strip(acts), strip(concs), strip(molar_volume); activity_function=identity)
    end
    desorption = !wants(:fit_desorption) ? nothing : TT.attempt("Desorption hysteresis", issues) do
        fit = DualModeDesorption(dual_mode_isotherm(isotherm); uncertainty_method=:JackKnife)
        isnothing(fit) ? throw(ArgumentError("no desorption steps were found.")) : fit
    end
    transport = TT.attempt("Transport analysis", issues) do
        TransportAnalysis(isotherm, gab; diffusivities=setup.diffusivities,
            penetrant_molar_volume=molar_volume, alpha_method=settings[:alpha_method])
    end
    return IsothermSystem(setup, dual_mode, gab, flory_huggins, desorption, transport, issues)
end

function write_model_fits(system::IsothermSystem, workbook)
    sheet = TT.add_sheet!(workbook, "Model Fits")
    isotherm = system.setup.isotherm
    acts, concs = collect(activities(isotherm; component=1)), collect(concentration(isotherm; component=1))
    has_pressures = !isnothing(partial_pressures(isotherm))
    per_x = has_pressures ? "1/MPa" : "1/activity"

    parameters = Tuple{String, Any, String}[]
    predictions = Pair{String, Any}[]
    if !isnothing(system.dual_mode)
        dm = system.dual_mode
        append!(parameters, [("Dual Mode CH'", dm.ch, "CC/CC"), ("Dual Mode b", dm.b, per_x), ("Dual Mode kd", dm.kd, "(CC/CC) * $per_x")])
        push!(predictions, "Dual Mode (CC/CC)" => predict_concentration(dm, partial_pressures(dual_mode_isotherm(isotherm); component=1)))
    end
    if !isnothing(system.gab)
        gab = system.gab
        append!(parameters, [("GAB Cp", gab.cp, "CC/CC"), ("GAB k", gab.k, "unitless"), ("GAB a", gab.a, "unitless")])
        push!(predictions, "GAB (CC/CC)" => a_predict_concentration(gab, acts))
    end
    if !isnothing(system.flory_huggins)
        fh = system.flory_huggins
        push!(parameters, ("Flory-Huggins χ", fh.chi, "unitless"))
        push!(predictions, "Flory-Huggins (CC/CC)" => [a_predict_concentration(fh, a) for a in strip_measurement_to_value(acts)])
    end

    sheet[1, 1] = ["Parameter", "Value", "σ (jackknife)", "Units"]
    for (i, (name, value, units)) in enumerate(parameters)
        sheet[i + 1, 1] = Any[name, TT.cell_value(value), TT.cell_error(value), units]
    end
    row = length(parameters) + 4
    x_values = has_pressures ? collect(partial_pressures(isotherm; component=1)) : acts
    col = TT.write_column!(sheet, row, 1, has_pressures ? "Pressure (MPa)" : "Activity", x_values)
    col = TT.write_column!(sheet, row, col, "Measured (CC/CC)", concs)
    for (header, values) in predictions col = TT.write_column!(sheet, row, col, header, values) end
end

function processtemplate(::IsothermTemplate, template_path::AbstractString, results_path=nothing; overwrite=false)
    system = IsothermSystem(readtemplate(IsothermTemplate(), template_path))
    if isnothing(results_path) return system end
    TT.write_results_copy(template_path, results_path; overwrite) do xf
        write_model_fits(system, xf)
        if !isnothing(system.transport) write_analysis(system.transport, xf; curve_points=Int(system.setup.settings[:curve_points])) end
        if !isnothing(system.transport) && !isnothing(system.transport.clustering)
            write_analysis(system.transport.clustering, xf; name=TT.unique_sheet_name(xf, "Zimm Lundberg Analysis"))
        end
        if !isnothing(system.desorption) write_analysis(system.desorption, xf; name=TT.unique_sheet_name(xf, "Desorption Analysis")) end
        TT.write_issues!(xf, system.issues)
    end
    return system
end
