"""
Shared building blocks for Excel templates.

Settings are declared once as `Field`s and are *looked up by label*, so users can reorder or omit rows,
and templates made before a setting existed keep working (the default is used).
"""
module TemplateTools
    using XLSX
    using Measurements

    const YES_NO = ["yes", "no"]
    const MAX_SETTING_ROWS = 100
    const MAX_SHEET_NAME_LENGTH = 31  # Excel limit

    struct Field
        key::Symbol
        label::String
        default::Any
        default_err::Any          # `nothing` -> the setting takes no uncertainty
        required::Bool
        options::Vector{String}   # non-empty -> the value must be one of these (case insensitive)
        note::String
    end
    Field(key, label; default=missing, err=nothing, required=false, options=String[], note="") =
        Field(key, label, default, err, required, options, note)

    is_blank(x) = ismissing(x) || (x isa AbstractString && isempty(strip(x)))
    normalize_label(x) = is_blank(x) ? "" : lowercase(strip(string(x)))

    "Write settings below a header at `row`. Use `header=false` when the sheet already has one there."
    function write_fields!(sheet, fields; row=1, col=1, header=true)
        if header
            sheet[row, col], sheet[row, col + 1], sheet[row, col + 2], sheet[row, col + 3] = "Setting", "Value", "Uncertainty", "Notes"
        end
        for (i, field) in enumerate(fields)
            sheet[row + i, col] = field.label
            if !ismissing(field.default) sheet[row + i, col + 1] = field.default end
            sheet[row + i, col + 2] = isnothing(field.default_err) ? "---" : field.default_err
            notes = String[]
            if field.required push!(notes, "Required.") end
            if !isempty(field.options) push!(notes, "Options: " * join(field.options, " / ") * ".") end
            if !isempty(field.note) push!(notes, field.note) end
            if !isempty(notes) sheet[row + i, col + 3] = join(notes, " ") end
        end
    end

    "Read fields into a `Dict` of key => value. Numeric fields that accept uncertainty are returned as `Measurement`s."
    function read_fields(sheet, fields; col=1)
        rows = Dict(normalize_label(sheet[r, col]) => r for r in MAX_SETTING_ROWS:-1:1)  # first occurrence wins
        return Dict{Symbol, Any}(field.key => _read_field(sheet, field, get(rows, normalize_label(field.label), nothing), col) for field in fields)
    end

    function _read_field(sheet, field, row, col)
        value = isnothing(row) ? missing : sheet[row, col + 1]
        if is_blank(value)
            if field.required throw(ArgumentError("\"$(field.label)\" is required but was left blank.")) end
            value = field.default
        end
        if ismissing(value) return missing end

        if !isempty(field.options)
            match = findfirst(option -> normalize_label(option) == normalize_label(value), field.options)
            if isnothing(match)
                throw(ArgumentError("\"$value\" is not valid for \"$(field.label)\". Options: $(join(field.options, ", "))."))
            end
            return field.options[match]
        end
        if isnothing(field.default_err) return value end
        if !(value isa Number) throw(ArgumentError("\"$(field.label)\" should be a number, got \"$value\".")) end

        err = isnothing(row) ? field.default_err : sheet[row, col + 2]
        return value ± (err isa Number ? err : 0)
    end

    is_yes(value) = value == "yes"

    "Read the numbers below `first_row`, skipping placeholder text, until the first blank cell after the data starts."
    function read_numeric_column(sheet, col, first_row)
        last_row = XLSX.get_dimension(sheet).stop.row_number
        values = Float64[]
        for row in first_row:last_row
            cell = sheet[row, col]
            if cell isa Number && !(cell isa Bool)
                push!(values, cell)
            elseif is_blank(cell) && !isempty(values)
                break
            end
        end
        return values
    end

    "Read rows of (value, σ) column pairs beginning at `start_col`. Stops at the first row where any of the `n_required` leading values is blank. Optional blanks are `missing`."
    function read_measurement_table(sheet, first_row, start_col, n_pairs; n_required=n_pairs)
        columns = [Union{Missing, Measurement{Float64}}[] for _ in 1:n_pairs]
        last_row = XLSX.get_dimension(sheet).stop.row_number
        for row in first_row:last_row
            pairs = [(sheet[row, start_col + 2(i - 1)], sheet[row, start_col + 2(i - 1) + 1]) for i in 1:n_pairs]
            if any(is_blank(value) for (value, _) in pairs[1:n_required]) break end
            for (i, (value, err)) in enumerate(pairs)
                if is_blank(value)
                    push!(columns[i], missing)
                elseif value isa Number
                    push!(columns[i], Float64(value) ± (err isa Number ? Float64(err) : 0.0))
                else
                    throw(ArgumentError("Expected a number on sheet \"$(sheet.name)\", row $row, but found \"$value\"."))
                end
            end
        end
        return [any(ismissing, column) ? column : Vector{Measurement{Float64}}(column) for column in columns]
    end

    # Excel has no NaN or Inf
    cell_value(::Missing) = "n/a"
    cell_value(::Nothing) = "n/a"
    cell_value(x::Number) = (v = Float64(Measurements.value(x)); isfinite(v) ? v : "n/a")
    cell_value(x) = x
    cell_error(x::Measurement) = cell_value(Measurements.uncertainty(x))
    cell_error(_) = "n/a"

    "Write `header`, then `values` below it, optionally followed by a σ column. Returns the next free column."
    function write_column!(sheet, row, col, header, values; errors=true)
        sheet[row, col] = header
        if errors sheet[row, col + 1] = "σ" end
        for (i, value) in enumerate(values)
            sheet[row + i, col] = cell_value(value)
            if errors sheet[row + i, col + 1] = cell_error(value) end
        end
        return col + 1 + errors
    end

    "Get a sheet name not used yet, so results files can be uploaded and processed again."
    function unique_sheet_name(workbook, name)
        taken = XLSX.sheetnames(workbook)
        candidate, n = first(name, MAX_SHEET_NAME_LENGTH), 2
        while candidate in taken
            suffix = " ($n)"
            candidate = first(name, MAX_SHEET_NAME_LENGTH - length(suffix)) * suffix
            n += 1
        end
        return candidate
    end
    add_sheet!(workbook, name) = XLSX.addsheet!(workbook, unique_sheet_name(workbook, name))

    "Copy a template to `results_path`, then call `write_results(workbook)` on the copy."
    function write_results_copy(write_results::Function, template_path, results_path; overwrite=false)
        if abspath(template_path) == abspath(results_path)
            throw(ArgumentError("The template and results file paths are the same."))
        end
        cp(template_path, results_path; force=overwrite)
        XLSX.openxlsx(write_results, results_path, mode="rw")
        return nothing
    end

    "Try an optional analysis. A failure is recorded in `issues` instead of discarding every other result."
    function attempt(analysis::Function, name, issues)
        try
            return analysis()
        catch e
            e isa InterruptException && rethrow()
            push!(issues, "$name: $(first(sprint(showerror, e), 300))")
            return nothing
        end
    end

    "Return the fitted model, unless the fit gave parameters that aren't numbers. (For example, Dual Mode with an isotherm that curves upward.)"
    function require_finite(model, parameters::Symbol...)
        if !all(p -> isfinite(getproperty(model, p)), parameters)
            throw(ArgumentError("the model could not describe this isotherm's shape."))
        end
        return model
    end

    function write_issues!(workbook, issues)
        if isempty(issues) return end
        sheet = add_sheet!(workbook, "Skipped Analyses")
        sheet[1, 1] = "These analyses could not be completed; everything else in this file is unaffected."
        for (i, issue) in enumerate(issues) sheet[i + 1, 1] = issue end
    end
end
const TT = TemplateTools
