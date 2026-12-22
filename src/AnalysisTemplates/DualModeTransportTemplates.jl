# Analyses that combine a dual mode isotherm with a second measurement (permeability or dilation).

"Henry and Langmuir mode diffusivities from permeabilities (partial immobilization model)."
struct PartialImmobilizationTemplate end
"Penetrant partial molar volumes from dilation data."
struct MolarVolumeTemplate end

module DualModeTransportHelper
    using ..TemplateTools: Field

    const PRESSURE, FUGACITY = "pressure", "fugacity"
    const EMPIRICAL, DUAL_MODE_DILATION = "empirical", "dual mode"

    const dual_mode_fields = [
        Field(:ch, "Dual Mode CH' (CC/CC)"; err=0, note="Give all three parameters, or leave them blank to fit the isotherm table."),
        Field(:b, "Dual Mode b (1/MPa)"; err=0),
        Field(:kd, "Dual Mode kd ((CC/CC)/MPa)"; err=0),
    ]
    const name_fields = [Field(:polymer, "Polymer name"), Field(:penetrant, "Penetrant name"), Field(:temperature, "Temperature (K)"; err=0)]

    const immobilization_sheet = "Partial Immobilization Input"
    const immobilization_fields = [name_fields; dual_mode_fields;
        Field(:basis, "Pressures are given as"; default=PRESSURE, options=[PRESSURE, FUGACITY], note="Fugacity is more accurate for non-ideal gases. Use the same basis everywhere on this sheet.")]

    const molar_volume_sheet = "Molar Volume Input"
    const molar_volume_fields = [name_fields; dual_mode_fields;
        Field(:compressibility, "Isothermal compressibility (1/MPa)"; default=0, note="Negligible for condensable gases and vapors.");
        Field(:dilation_model, "Dilation model"; default=EMPIRICAL, options=[EMPIRICAL, DUAL_MODE_DILATION])]

    const measurement_col, isotherm_col, header_row = 6, 11, 2
end
const DMTH = DualModeTransportHelper

function _generate_dual_mode_template(filepath, sheet_name, fields, measurement_title, measurement_header)
    XLSX.openxlsx(filepath, mode="w"; enable_cache=true) do xf
        sheet = xf[1]
        XLSX.rename!(sheet, sheet_name)
        TT.write_fields!(sheet, fields)
        sheet[DMTH.header_row - 1, DMTH.measurement_col] = measurement_title
        sheet[DMTH.header_row, DMTH.measurement_col] = ["Pressure (MPa)", "σ", measurement_header, "σ"]
        sheet[DMTH.header_row - 1, DMTH.isotherm_col] = "Isotherm (only if dual mode parameters are blank)"
        sheet[DMTH.header_row, DMTH.isotherm_col] = ["Pressure (MPa)", "σ", "Conc. (CC/CC)", "σ"]
    end
    return nothing
end

"Returns the settings, the dual mode model (given or fitted), and the (pressure, measurement) table."
function _read_dual_mode_template(path, sheet_name, fields, min_points)
    sheet = XLSX.readxlsx(path)[sheet_name]
    settings = TT.read_fields(sheet, fields)
    pressures, values = TT.read_measurement_table(sheet, DMTH.header_row + 1, DMTH.measurement_col, 2)
    if length(pressures) < min_points
        throw(ArgumentError("At least $min_points measurements are needed, found $(length(pressures)). Data should start in row $(DMTH.header_row + 1)."))
    end

    use_fugacity = get(settings, :basis, DMTH.PRESSURE) == DMTH.FUGACITY
    parameters = [settings[:ch], settings[:b], settings[:kd]]
    if !any(ismissing, parameters)
        model = DualModeModel(parameters...; use_fugacity)
    elseif all(ismissing, parameters)
        iso_pressures, concentrations = TT.read_measurement_table(sheet, DMTH.header_row + 1, DMTH.isotherm_col, 2)
        if length(iso_pressures) < 4
            throw(ArgumentError("Give the dual mode parameters, or an isotherm with at least four steps to fit them."))
        end
        basis = use_fugacity ? (; fugacities_mpa=iso_pressures) : (; partial_pressures_mpa=iso_pressures)
        model = fit_model(DualMode(), IsothermData(; basis..., concentrations_cc=concentrations); use_fugacity, uncertainty_method=:JackKnife)
    else
        throw(ArgumentError("Only some of the dual mode parameters were given. Fill in all three, or none to fit the isotherm table."))
    end
    return settings, model, pressures, values
end

function _write_dual_mode_results(analysis, model, template_path, results_path, name; overwrite)
    TT.write_results_copy(template_path, results_path; overwrite) do xf
        write_analysis(analysis, xf; name=TT.unique_sheet_name(xf, name))
        sheet = TT.add_sheet!(xf, "Dual Mode Parameters")
        sheet[1, 1] = ["Parameter", "Value", "σ", "Units"]
        for (i, (label, value, units)) in enumerate([("CH'", model.ch, "CC/CC"), ("b", model.b, "1/MPa"), ("kd", model.kd, "(CC/CC)/MPa")])
            sheet[i + 1, 1] = Any[label, TT.cell_value(value), TT.cell_error(value), units]
        end
    end
end

generatetemplate(::PartialImmobilizationTemplate, filepath="Partial Immobilization Template (rename this!).xlsx") =
    _generate_dual_mode_template(filepath, DMTH.immobilization_sheet, DMTH.immobilization_fields, "Permeation data", "Permeability (Barrer)")

function processtemplate(::PartialImmobilizationTemplate, template_path::AbstractString, results_path=nothing; overwrite=false)
    settings, model, pressures, permeabilities = _read_dual_mode_template(template_path, DMTH.immobilization_sheet, DMTH.immobilization_fields, 3)
    temperature_k = ismissing(settings[:temperature]) ? nothing : settings[:temperature]
    analysis = PartialImmobilizationModel(model, strip_measurement_to_value(pressures), permeabilities; temperature_k)
    if !isnothing(results_path)
        _write_dual_mode_results(analysis, model, template_path, results_path, "Partial Immobilization"; overwrite)
    end
    return analysis
end

generatetemplate(::MolarVolumeTemplate, filepath="Molar Volume Template (rename this!).xlsx") =
    _generate_dual_mode_template(filepath, DMTH.molar_volume_sheet, DMTH.molar_volume_fields, "Dilation data", "Fractional dilation (ΔV/V0)")

function processtemplate(::MolarVolumeTemplate, template_path::AbstractString, results_path=nothing; overwrite=false)
    settings, model, pressures, dilations = _read_dual_mode_template(template_path, DMTH.molar_volume_sheet, DMTH.molar_volume_fields, 4)
    modeltype = settings[:dilation_model] == DMTH.EMPIRICAL ? EmpiricalDilation() : DualModeDilation()
    analysis = MolarVolumeAnalysis(model, strip_measurement_to_value(pressures), strip_measurement_to_value(dilations),
        settings[:compressibility]; uncertainty_method=:JackKnife, modeltype)
    if !isnothing(results_path)
        _write_dual_mode_results(analysis, model, template_path, results_path, "Partial Molar Volume"; overwrite)
    end
    return analysis
end
