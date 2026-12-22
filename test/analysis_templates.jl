# Synthetic data with known answers, written into the templates the way a user would fill them in.
using SorptionApparatus
using SorptionApparatus: TemplateTools
using SorptionModels
using MembraneBase
using Measurements
using Test
import XLSX

const R = MembraneBase.R_J_MOL_K
const results_dir = mkpath(joinpath(@__DIR__, "template_results"))
output(name) = joinpath(results_dir, name)
value(x) = Measurements.value(x)

"Generate a template, set the given settings by label, and fill in cells with `fill_sheet`."
function filled_template(fill_sheet::Function, template, filename, settings; label_col=1)
    path = output(filename)
    rm(path; force=true)
    generatetemplate(template, path)
    XLSX.openxlsx(path, mode="rw") do xf
        sheet = xf[1]
        for (label, setting) in settings
            row = findfirst(r -> isequal(sheet[r, label_col], label), 1:30)
            isnothing(row) && error("Setting \"$label\" is not in the template.")
            sheet[row, label_col + 1] = setting
        end
        fill_sheet(sheet)
    end
    return path
end

function results_sheets(process::Function, filename)
    path = output(filename)
    process(path)
    return XLSX.sheetnames(XLSX.readxlsx(path))
end

@testset "Template tools" begin
    Field = TemplateTools.Field
    fields = [
        Field(:a, "A"; default=1, err=0.5), Field(:b, "B"; required=true),
        Field(:c, "C"; default="x", options=["x", "y"]), Field(:d, "D"; default=4),
    ]
    path = output("template tools.xlsx")
    XLSX.openxlsx(path, mode="w") do xf
        sheet = xf[1]
        TemplateTools.write_fields!(sheet, fields[1:3])     # D is absent, like in an older template
        @test_throws ArgumentError TemplateTools.read_fields(sheet, fields)     # B is required
        sheet["B3"] = 7
        settings = TemplateTools.read_fields(sheet, fields)
        @test settings[:a] == 1 ± 0.5 && settings[:b] == 7 && settings[:c] == "x" && settings[:d] == 4
        sheet["B4"] = " Y "
        @test TemplateTools.read_fields(sheet, fields)[:c] == "y"
        sheet["B4"] = "z"
        @test_throws ArgumentError TemplateTools.read_fields(sheet, fields)

        @test TemplateTools.unique_sheet_name(xf, xf[1].name) != xf[1].name
        @test length(TemplateTools.unique_sheet_name(xf, "a"^50)) <= 31
    end
    issues = String[]
    @test isnothing(TemplateTools.attempt(() -> error("oops"), "Thing", issues))
    @test issues == ["Thing: oops"]
end

@testset "Isotherm template" begin
    # GAB: c = cp k a h / ((1 - k h)(1 - k h + k a h)), water in a 1.5 g/cm3 polymer
    cp, k, a, density, mw = 40.0, 0.75, 6.0, 1.5, 18.015
    gab(h) = cp * k * a * h / ((1 - k * h) * (1 - k * h + k * a * h))
    mass_fraction(h) = (g = gab(h) * mw / MembraneBase.CC_PER_MOL_STP / density; g / (1 + g))
    acts = collect(0.05:0.1:0.85)
    alpha(h; d=1e-6) = 2d / h / (log(mass_fraction(h + d)) - log(mass_fraction(h - d)))
    diffusivities = 1e-9 .* (1 .+ acts)
    settings = [
        "Polymer density (g/cm3)" => density, "Penetrant MW (g/mol)" => mw, "Penetrant liquid molar volume (cm3/mol)" => 18.07,
        "Thermodynamic factor method" => "GAB", "Fit Flory-Huggins" => "yes",
    ]
    path = filled_template(IsothermTemplate(), "isotherm template.xlsx", settings) do sheet
        for (i, h) in enumerate(acts)
            sheet[i + 1, 6], sheet[i + 1, 8], sheet[i + 1, 10] = h, gab(h), diffusivities[i]
        end
    end

    system = processtemplate(IsothermTemplate(), path)
    @test isempty(system.issues)
    @test value(system.gab.cp) ≈ cp rtol=1e-2
    @test value(system.gab.k) ≈ k rtol=1e-2
    @test value.(system.transport.gab_alphas) ≈ alpha.(acts) rtol=1e-2
    @test value.(system.transport.mobilities) ≈ diffusivities ./ alpha.(acts) rtol=1e-2
    @test length(system.transport.clustering.average_cluster_size) == length(acts)

    sheets = results_sheets(p -> processtemplate(IsothermTemplate(), path, p; overwrite=true), "isotherm results.xlsx")
    @test issubset(["Isotherm Input", "Model Fits", "Transport Summary", "Transport Curves", "Zimm Lundberg Analysis"], sheets)
    @test_throws ArgumentError processtemplate(IsothermTemplate(), path, path)

    # the same data by weight, and without any optional information
    path = filled_template(IsothermTemplate(), "isotherm template wt.xlsx", [settings[1:2]; "Uptake units" => "wt% (g per 100 g polymer)"]) do sheet
        for (i, h) in enumerate(acts)
            sheet[i + 1, 6], sheet[i + 1, 8] = h, 100 * gab(h) * mw / MembraneBase.CC_PER_MOL_STP / density
        end
    end
    by_weight = processtemplate(IsothermTemplate(), path)
    @test value.(concentration(by_weight.setup.isotherm; component=1)) ≈ gab.(acts)
    @test isnothing(by_weight.transport.clustering)
    @test all(ismissing, by_weight.transport.mobilities)
end

@testset "Isosteric heat template" begin
    # with one enthalpy shared by both sorption modes, the isosteric heat is that enthalpy at every concentration
    ΔH, ch, temperatures = -20_000.0, 30.0, [288.15, 308.15, 328.15]
    pressures = collect(0.05:0.15:1.85)
    factor(t) = exp(-ΔH / R * (1 / t - 1 / 308.15))
    dual_mode(p, t) = (b = 1.5 * factor(t); 12 * factor(t) * p + ch * b * p / (1 + b * p))

    function heat_template(filename, temps, settings=[])
        filled_template(IsostericHeatTemplate(), filename, settings) do sheet
            for (i, t) in enumerate(temps)
                col = 6 + 5(i - 1)
                sheet[2, col + 1] = t
                for (j, p) in enumerate(pressures) sheet[4 + j, col], sheet[4 + j, col + 2] = p, dual_mode(p, t) end
            end
        end
    end

    path = heat_template("isosteric heat template.xlsx", temperatures, ["Van't Hoff dual mode analysis" => "yes"])
    system = processtemplate(IsostericHeatTemplate(), path)
    @test all(isapprox.(value.(system.analysis.isosteric_heat_at_conc), ΔH; rtol=0.02))
    @test isempty(system.issues) && !isnothing(system.van_t_hoff)
    sheets = results_sheets(p -> processtemplate(IsostericHeatTemplate(), path, p; overwrite=true), "isosteric heat results.xlsx")
    @test issubset(["Isosteric Heat Analysis", "Van't Hoff Dual Mode Analysis"], sheets)

    # near-ideal gas (helium-like) corrected with an equation of state barely changes the answer
    path = heat_template("isosteric heat PR.xlsx", temperatures,
        ["Gas phase behavior" => "Peng-Robinson", "Critical temperature (K)" => 5.19, "Critical pressure (atm)" => 2.24, "Acentric factor" => -0.39])
    corrected = processtemplate(IsostericHeatTemplate(), path)
    @test all(isapprox.(value.(corrected.analysis.isosteric_heat_at_conc), ΔH; rtol=0.05))

    path = heat_template("isosteric heat two temperatures.xlsx", temperatures[1:2])
    two = processtemplate(IsostericHeatTemplate(), path, output("isosteric heat two temperatures results.xlsx"); overwrite=true)
    @test all(isapprox.(value.(two.analysis.isosteric_heat_at_conc), ΔH; rtol=0.02))

    @test_throws ArgumentError processtemplate(IsostericHeatTemplate(), heat_template("isosteric heat one temperature.xlsx", temperatures[1:1]))
end

@testset "Dual mode transport templates" begin
    ch, b, kd = 30.0, 1.5, 12.0
    parameters = ["Dual Mode CH' (CC/CC)" => ch, "Dual Mode b (1/MPa)" => b, "Dual Mode kd ((CC/CC)/MPa)" => kd]
    concentration_at(p) = kd * p + ch * b * p / (1 + b * p)
    pressures = collect(0.1:0.2:1.9)

    # permeability = kd DD + DH ch b / (1 + b p)
    DD, DH = 5e-8, 1e-8
    barrer(p) = (kd * DD + DH * ch * b / (1 + b * p)) / MembraneBase.CC_CC_MPA_CM2_S_PER_BARRER
    fill_measurements(sheet, f) = for (i, p) in enumerate(pressures) sheet[i + 2, 6], sheet[i + 2, 8] = p, f(p) end
    fill_isotherm(sheet) = for (i, p) in enumerate(pressures) sheet[i + 2, 11], sheet[i + 2, 13] = p, concentration_at(p) end

    given = filled_template(sheet -> fill_measurements(sheet, barrer), PartialImmobilizationTemplate(), "immobilization given.xlsx", parameters)
    fitted = filled_template(PartialImmobilizationTemplate(), "immobilization fitted.xlsx", []) do sheet
        fill_measurements(sheet, barrer); fill_isotherm(sheet)
    end
    for (path, results) in ((given, "immobilization given results.xlsx"), (fitted, "immobilization fitted results.xlsx"))
        analysis = processtemplate(PartialImmobilizationTemplate(), path, output(results); overwrite=true)
        @test value(analysis.henry_mode_diffusivity) ≈ DD rtol=0.02
        @test value(analysis.langmuir_mode_diffusivity) ≈ DH rtol=0.02
    end
    partly = filled_template(sheet -> fill_measurements(sheet, barrer), PartialImmobilizationTemplate(), "immobilization partial.xlsx", parameters[1:2])
    @test_throws ArgumentError processtemplate(PartialImmobilizationTemplate(), partly)

    # each sorbed mole takes up a fixed volume, so the partial molar volume is that volume
    V = 45.0
    path = filled_template(sheet -> fill_measurements(sheet, p -> V * concentration_at(p) / MembraneBase.CC_PER_MOL_STP),
        MolarVolumeTemplate(), "molar volume.xlsx", [parameters; "Dilation model" => "dual mode"])
    analysis = processtemplate(MolarVolumeTemplate(), path, output("molar volume results.xlsx"); overwrite=true)
    @test all(isapprox.(value.(analysis.partial_molar_volumes_cm3_mol), V; rtol=0.02))
end

@testset "Fits that fail are reported instead of written as NaN" begin
    # curves upward, which Dual Mode can't describe
    acts = [0.08, 0.18, 0.28, 0.38, 0.48, 0.58]
    gab(h; cp=35.0, k=0.8, a=5.0) = cp * k * a * h / ((1 - k * h) * (1 - k * h + k * a * h))
    path = filled_template(IsothermTemplate(), "upturn.xlsx", ["Polymer density (g/cm3)" => 1.3, "Penetrant MW (g/mol)" => 18.015]) do sheet
        for (i, h) in enumerate(acts) sheet[i + 1, 6], sheet[i + 1, 8] = h, gab(h) end
    end
    @test isnothing(processtemplate(IsothermTemplate(), path).dual_mode)
    @test "Skipped Analyses" in results_sheets(p -> processtemplate(IsothermTemplate(), path, p; overwrite=true), "upturn results.xlsx")

    issues = String[]
    @test isnothing(SorptionApparatus.TT.attempt(() -> SorptionApparatus.TT.require_finite((; b=NaN), :b), "Dual Mode", issues))
    @test only(issues) == "Dual Mode: ArgumentError: the model could not describe this isotherm's shape."
end
