module SorptionApparatus
    using MembraneBase
    using MembraneEOS
    using SorptionModels
    using XLSX
    using Measurements
    using ProgressMeter

    include(joinpath("Apparatuses", "ApparatusFuncs.jl"))
    export generatetemplate
    export readtemplate
    export processtemplate
    export savetemplate

    include("TemplateTools.jl")
    include("TransportAnalysis.jl")
    export TransportAnalysis

    include(joinpath("Apparatuses", "TransientSorptionApparatus.jl"))
    export TransientSorptionApparatus
    include(joinpath("Apparatuses", "VaporSorptionApparatus.jl"))
    export VaporSorptionApparatus
    include(joinpath("Apparatuses", "GasSorptionApparatus.jl"))
    export GasSorptionApparatus

    include(joinpath("ApparatusAnalyses.jl"))

    # templates for data that did not come directly from one of our apparatuses
    include(joinpath("AnalysisTemplates", "IsothermTemplate.jl"))
    export IsothermTemplate
    include(joinpath("AnalysisTemplates", "IsostericHeatTemplate.jl"))
    export IsostericHeatTemplate
    include(joinpath("AnalysisTemplates", "DualModeTransportTemplates.jl"))
    export PartialImmobilizationTemplate, MolarVolumeTemplate
end
