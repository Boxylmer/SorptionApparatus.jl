"Isosteric heats of sorption from isotherms measured at two or more temperatures."
struct IsostericHeatTemplate end

module IsostericHeatTemplateHelper
    using ..TemplateTools: Field, YES_NO

    const sheet_name = "Isosteric Heat Input"
    const default_file_name = "Isosteric Heat Template (rename this!).xlsx"

    const DUAL_MODE, CONSTRAINED_DUAL_MODE, GAB_MODEL = "Dual Mode", "Dual Mode (Van't Hoff constrained)", "GAB"
    const IDEAL, PENG_ROBINSON = "ideal", "Peng-Robinson"

    const fields = [
        Field(:polymer, "Polymer name"),
        Field(:penetrant, "Penetrant name"),
        Field(:model, "Interpolation model"; default=DUAL_MODE, options=[DUAL_MODE, CONSTRAINED_DUAL_MODE, GAB_MODEL], note="GAB needs a vapor pressure for every isotherm."),
        Field(:num_points, "Concentrations to sample"; default=25),
        Field(:gas_behavior, "Gas phase behavior"; default=IDEAL, options=[IDEAL, PENG_ROBINSON], note="Peng-Robinson corrects with compressibility and needs the three values below."),
        Field(:tc, "Critical temperature (K)"),
        Field(:pc, "Critical pressure (atm)"),
        Field(:omega, "Acentric factor"),
        Field(:van_t_hoff, "Van't Hoff dual mode analysis"; default="no", options=YES_NO, note="Fits all temperatures at once. Needs three or more isotherms."),
    ]

    # one block per isotherm, repeated to the right
    const first_block_col, block_width, default_blocks = 6, 5, 3
    const title_row, temperature_row, vapor_pressure_row, header_row = 1, 2, 3, 4
end
const IHTH = IsostericHeatTemplateHelper

struct IsostericHeatSetup
    isotherms::Vector{IsothermData}
    vapor_pressures::Vector   # MPa or missing
    settings::Dict{Symbol, Any}
end

struct IsostericHeatSystem
    setup::IsostericHeatSetup
    analysis::IsostericHeatAnalysis
    van_t_hoff::Union{VantHoffDualModeAnalysis, Nothing}
    issues::Vector{String}
end

function generatetemplate(::IsostericHeatTemplate, filepath=IHTH.default_file_name)
    XLSX.openxlsx(filepath, mode="w"; enable_cache=true) do xf
        sheet = xf[1]
        XLSX.rename!(sheet, IHTH.sheet_name)
        TT.write_fields!(sheet, IHTH.fields)
        for i in 1:IHTH.default_blocks
            col = IHTH.first_block_col + (i - 1) * IHTH.block_width
            sheet[IHTH.title_row, col] = "Isotherm $i"
            sheet[IHTH.temperature_row, col] = "Temperature (K)"
            sheet[IHTH.vapor_pressure_row, col] = "Vapor pressure (MPa, GAB only)"
            sheet[IHTH.header_row, col] = ["Pressure (MPa)", "σ", "Conc. (CC/CC)", "σ"]
        end
        sheet[IHTH.title_row, IHTH.first_block_col + IHTH.default_blocks * IHTH.block_width] = "-> Copy the isotherm block pattern to add more temperatures. ->"
    end
    return nothing
end

function readtemplate(::IsostericHeatTemplate, path::AbstractString)
    sheet = XLSX.readxlsx(path)[IHTH.sheet_name]
    settings = TT.read_fields(sheet, IHTH.fields)
    isotherms, vapor_pressures = IsothermData[], []
    last_col = XLSX.get_dimension(sheet).stop.column_number

    for (i, col) in enumerate(IHTH.first_block_col:IHTH.block_width:last_col)
        pressures, concentrations = TT.read_measurement_table(sheet, IHTH.header_row + 1, col, 2)
        if isempty(pressures) continue end
        temperature = sheet[IHTH.temperature_row, col + 1]
        if !(temperature isa Number) throw(ArgumentError("Isotherm $i has data but no temperature.")) end
        if length(pressures) < 3 throw(ArgumentError("Isotherm $i needs at least three steps, found $(length(pressures)).")) end
        push!(isotherms, IsothermData(; partial_pressures_mpa=pressures, concentrations_cc=concentrations, temperature_k=Float64(temperature)))
        vapor_pressure = sheet[IHTH.vapor_pressure_row, col + 1]
        push!(vapor_pressures, vapor_pressure isa Number ? Float64(vapor_pressure) : missing)
    end

    temperatures = temperature.(isotherms)
    if length(unique(temperatures)) < 2
        throw(ArgumentError("Isosteric heats need isotherms at two or more different temperatures, found $(length(unique(temperatures)))."))
    end
    return IsostericHeatSetup(isotherms, vapor_pressures, settings)
end

function IsostericHeatSystem(setup::IsostericHeatSetup)
    settings, isotherms, issues = setup.settings, setup.isotherms, String[]

    eos = missing
    if settings[:gas_behavior] == IHTH.PENG_ROBINSON
        critical_values = (settings[:tc], settings[:pc], settings[:omega])
        if any(ismissing, critical_values)
            throw(ArgumentError("Peng-Robinson needs the critical temperature, critical pressure, and acentric factor."))
        end
        gas = PR(CubicParameters(critical_values...))
        eos = (p_mpa, t_k) -> only(compressibility_factor(gas, p_mpa, t_k))
    end

    model_kwargs = (;)
    if settings[:model] == IHTH.GAB_MODEL
        if any(ismissing, setup.vapor_pressures) throw(ArgumentError("GAB needs a vapor pressure for every isotherm.")) end
        model_kwargs = (; model=GAB(),
            gab_pressure_conversion_funcs=[p -> p / vp for vp in setup.vapor_pressures],
            gab_activity_conversion_funcs=[a -> a * vp for vp in setup.vapor_pressures])
    elseif settings[:model] == IHTH.CONSTRAINED_DUAL_MODE
        model_kwargs = (; use_vant_hoff_constraints=true)
    end

    # a line through two temperatures is exact, so there is no regression error to report
    analysis = IsostericHeatAnalysis(strip_measurement_to_value.(isotherms), eos;
        num_points=Int(settings[:num_points]), linear_regression_error=length(isotherms) > 2, model_kwargs...)

    van_t_hoff = !TT.is_yes(settings[:van_t_hoff]) ? nothing : TT.attempt("Van't Hoff dual mode analysis", issues) do
        if length(isotherms) < 3 throw(ArgumentError("needs three or more isotherms.")) end
        VantHoffDualModeAnalysis(isotherms)
    end
    return IsostericHeatSystem(setup, analysis, van_t_hoff, issues)
end

function processtemplate(::IsostericHeatTemplate, template_path::AbstractString, results_path=nothing; overwrite=false)
    system = IsostericHeatSystem(readtemplate(IsostericHeatTemplate(), template_path))
    if isnothing(results_path) return system end
    TT.write_results_copy(template_path, results_path; overwrite) do xf
        write_analysis(system.analysis, xf; name=TT.unique_sheet_name(xf, "Isosteric Heat Analysis"))
        if !isnothing(system.van_t_hoff)
            write_analysis(system.van_t_hoff, xf; name=TT.unique_sheet_name(xf, "Van't Hoff Dual Mode Analysis"))
        end
        TT.write_issues!(xf, system.issues)
    end
    return system
end
