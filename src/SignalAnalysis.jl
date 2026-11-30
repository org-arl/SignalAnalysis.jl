module SignalAnalysis

using Reexport
using DocStringExtensions

@reexport using SignalBase
using SignalBase.Units: Units, ms, Hz, kHz, °

@reexport using DSP
@reexport using FFTW
@reexport using Statistics
@reexport using LinearAlgebra

export 𝓈, ms, Hz, kHz, °

"""
Unit of time in seconds, as in `0.5𝓈`. It is the `Unitful.jl` unit `s`, which is
not exported, since `s` is a common variable name.
"""
const 𝓈 = Units.s

include("signals.jl")
include("spectrum.jl")
include("basic.jl")
include("dsp.jl")
include("tfa.jl")
include("generate.jl")
include("array.jl")
include("rand.jl")
include("plot.jl")

## precompilation workload to speed up TTFX

using PrecompileTools

@compile_workload begin
  include("precompile.jl")
end

end # module
