# Umbrella module: include once from a script with `include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))`.
# Submodules are nested here so that `using ..CalendarModel` inside them resolves regardless of the caller.
module ThesisOED

include("CalendarModel.jl")
include("Inference.jl")
include("StroeblModels.jl")
include("Designs.jl")

using .CalendarModel, .Inference, .StroeblModels, .Designs
export CalendarModel, Inference, StroeblModels, Designs

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const PARQUET = joinpath(ROOT, "data", "processed", "capacity_rpt.parquet")
const RESULTS = joinpath(ROOT, "results")

"""Results subfolder for a contribution (created on demand)."""
results_dir(sub) = (d = joinpath(RESULTS, sub); mkpath(d); d)

end # module
