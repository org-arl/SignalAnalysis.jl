module GPUArraysCoreExt

using SignalAnalysis
using GPUArraysCore: AnyGPUArray

SignalAnalysis._isgpu(::AnyGPUArray) = true

end
