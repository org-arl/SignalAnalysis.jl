module GPUArraysCoreExt

using SignalAnalysis
using SignalAnalysis: Wigner, issamerate, _realtype, _sqrt2
using SignalAnalysis.MetaArrays: MetaArray
using GPUArraysCore: AnyGPUArray

const GPUArrayOrSignal{N} = Union{AnyGPUArray{<:Any,N},MetaArray{<:AnyGPUArray,<:Any,<:Any,N}}

### computed on the GPU

SignalAnalysis._analytic(s::GPUArrayOrSignal, threads) = _fftanalytic(samples(s))

function SignalAnalysis._carrier(T, f, s::GPUArrayOrSignal)
  _like(samples(s), invoke(SignalAnalysis._carrier, Tuple{Any,Any,Any}, T, f, s))
end

function SignalAnalysis._mapchannels(f, s::GPUArrayOrSignal, threaded)
  invoke(SignalAnalysis._mapchannels, Tuple{Any,Any,Any}, f, s, false)
end

SignalAnalysis.mfilter(r, s::GPUArrayOrSignal{1}; threads=nothing) = _mfilter(r, s)
SignalAnalysis.mfilter(r, s::GPUArrayOrSignal{2}; threads=nothing) = _mfilter(r, s)

function _mfilter(r, s)
  issamerate(r, s) || throw(ArgumentError("signals `r` and `s` must have the same sampling rate"))
  f = conj.(reverse(samples(r)))
  signal(_fftconv(f, samples(s), length(f):length(f)+nframes(s)-1), framerate(s))
end

SignalAnalysis._sfilt(f, x::GPUArrayOrSignal{1}, threads) = _filt(f, x)
SignalAnalysis._sfilt(f, x::GPUArrayOrSignal{2}, threads) = _filt(f, x)

_filt(f, x) = signal(_fftconv(f, samples(x), axes(x, 1)), framerate(x))

### FFT-based methods, written with array operations only so that they run on any array type

# array of the same kind as `ref`, with the contents of `x`
_like(ref, x) = copyto!(similar(ref, eltype(x), size(x)), x)

function _fftanalytic(x)
  n = size(x, 1)
  h = zeros(_realtype(x), n)
  h[1] = 1
  h[2:(n+1)÷2] .= 2
  iseven(n) && (h[n÷2+1] = 1)
  ifft(fft(complex.(x), 1) .* _like(x, h), 1) ./ _sqrt2(x)
end

# samples `r` of the convolution of `h` with each column of `x`
function _fftconv(h, x, r)
  n = nextfastfft(size(x, 1) + length(h) - 1)
  T = float(promote_type(eltype(h), eltype(x)))
  p = fill!(similar(x, T, n, Base.tail(size(x))...), 0)
  copyto!(_rows(p, axes(x, 1)), x)
  q = fill!(similar(x, T, n), 0)
  copyto!(_rows(q, eachindex(h)), h)
  T <: Real && return copy(_rows(irfft(rfft(p, 1) .* rfft(q), n, 1), r))
  copy(_rows(ifft(fft(p, 1) .* fft(q), 1), r))
end

_rows(x::AbstractVector, r) = view(x, r)
_rows(x::AbstractMatrix, r) = view(x, r, :)

### not supported on a GPU

function _unsupported(name)
  throw(ArgumentError("$name does not support GPU arrays; copy the data to the CPU first, " *
    "e.g. signal(Array(samples(x)), framerate(x))"))
end

SignalAnalysis.beamform(s::GPUArrayOrSignal, sd; kwargs...) = _unsupported("time-domain beamform")
SignalAnalysis.ifrequency(s::GPUArrayOrSignal; kwargs...) = _unsupported("ifrequency")
SignalAnalysis.tfd(s::GPUArrayOrSignal, kernel::Wigner; kwargs...) = _unsupported("tfd with a Wigner kernel")
SignalAnalysis.demon(x::GPUArrayOrSignal{1}; kwargs...) = _unsupported("demon")
SignalAnalysis.demon(x::GPUArrayOrSignal{2}; kwargs...) = _unsupported("demon")
SignalAnalysis.decompose(r::AbstractVector, x::GPUArrayOrSignal{1}, n=0; kwargs...) = _unsupported("decompose")
SignalAnalysis.istft(T::Type{<:Real}, X::AnyGPUArray{<:Complex,2}; kwargs...) = _unsupported("istft")
SignalAnalysis.istft(T::Type{<:Complex}, X::AnyGPUArray{<:Complex,2}; kwargs...) = _unsupported("istft")
SignalAnalysis.istft(X::AnyGPUArray{<:Complex,2}; kwargs...) = _unsupported("istft")

function SignalAnalysis._finetune(r, s::AnyGPUArray, p, finetune)
  throw(ArgumentError("findsignal supports GPU arrays only with finetune=0; for fine-tuning, copy the data " *
    "to the CPU first, e.g. signal(Array(samples(x)), framerate(x))"))
end

end
