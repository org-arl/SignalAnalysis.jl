
export tfd, Wigner, Spectrogram

abstract type TFKernel end

"""
    Spectrogram(; nfft=256, noverlap=0, window=nothing)

Spectrogram kernel for [`tfd`](@ref). The time-frequency distribution is computed
from the Fourier transforms of segments of `nfft` samples, with successive
segments overlapping by `noverlap` samples. The `window` is a window function
(e.g. `hamming`) or a vector of `nfft` values, and is rectangular if not given.
"""
Base.@kwdef struct Spectrogram{W} <: TFKernel
  nfft::Int = 256       # samples per segment
  noverlap::Int = 0     # samples shared by successive segments
  window::W = nothing   # window function or values
end

"""
    Wigner(; nfft=0, window=nothing, smooth=0, method=:CMP2005)

Wigner-Ville kernel for [`tfd`](@ref). The distribution has `nfft` frequency
bins, or twice the number of samples in the signal if `nfft` is 0. The `window`
is a window function (e.g. `hamming`) or a vector of `nfft` values, applied along
lag to reduce cross-terms, and `smooth` is the length of a moving average along
time, with 0 for no smoothing. The discretization `method` is `:CMP2005`
(Chassande-Mottin & Pai, 2005) or `:CM1980` (Claasen & Mecklenbräuker, 1980).
"""
Base.@kwdef struct Wigner{W} <: TFKernel
  nfft::Int = 0               # frequency bins, 0 for twice the signal length
  window::W = nothing         # window function or values, along lag
  smooth::Int = 0             # moving average length along time
  method::Symbol = :CMP2005   # :CMP2005 or :CM1980
end

struct TFD{T,P<:AbstractMatrix{T},F<:AbstractVector,S<:AbstractVector} <: Periodograms.TFR{T}
  power::P
  freq::F
  time::S
end

DSP.Periodograms.time(tfr::TFD) = tfr.time

"""
$(TYPEDSIGNATURES)
Computes a spectrogram time-frequency distribution of signal `s` sampled as sampling rate `fs`.

# Examples:
```julia-repl
julia> x = chirp(Float64, 1kHz, 10kHz, 1𝓈, 44.1kHz);
julia> y = tfd(x, Spectrogram());
julia> plot(y)
julia> y = tfd(x, Spectrogram(nfft=512, noverlap=256, window=hamming));
julia> plot(y)
```
"""
function tfd(s, kernel::Spectrogram; onesided=eltype(s)<:Real, fs=framerate(s))
  onesided && ((eltype(s) <: Real) || (s = real.(s)))
  tfr = spectrogram(samples(s), kernel.nfft, kernel.noverlap; onesided=onesided, fs=fs, window=kernel.window)
  w = power(tfr)
  onesided && return TFD(w, collect(freq(tfr)), time(tfr))
  TFD(fftshift(w, 1), collect(fftshift(freq(tfr))), time(tfr))
end

"""
$(TYPEDSIGNATURES)
Computes a Wigner-Ville time-frequency distribution of signal `s` sampled as sampling rate `fs`.

# Examples:
```julia-repl
julia> x = chirp(Float64, 1kHz, 10kHz, 0.01𝓈, 44.1kHz);
julia> y = tfd(x, Wigner());
julia> plot(y; clim=(0,20))
julia> y = tfd(x, Wigner(nfft=512, smooth=10, method=:CM1980, window=hamming));
julia> plot(y; clim=(0,20))
```
"""
function tfd(s, kernel::Wigner; onesided=eltype(s)<:Real, fs=framerate(s))
  N = nframes(s)
  T = eltype(s)
  nfft = kernel.nfft <= 0 ? 2N : min(kernel.nfft, 2N)
  R = _realtype(s)
  win = kernel.window == nothing ? nothing : R.(kernel.window isa Function ? kernel.window(nfft) : kernel.window)
  x = samples(s)
  if kernel.method === :CMP2005
    # Chassande-Mottin & Pai, IEEE Sig. Proc. Letters, 12(7), 2005.
    x̂ = repeat(s; inner=2)
  elseif kernel.method === :CM1980
    # Claasen & Mecklenbräuker, Philips J. Res., 35(4/5), p276–300, 1980.
    x̂ = resample(s, 2)
    length(x̂) < 2N && (x̂ = vcat(x̂, zeros(eltype(x̂), 2N-length(x̂))))
  end
  X = zeros(T, nfft, N)
  @views for n ∈ 0:N-1
    kn = min(2n, 2N-1-2n, nfft÷2-1)
    pad = nfft - length(-kn:kn)
    if pad > 0
      xx = X[floor(Int, pad/2)+2 : end-(ceil(Int, pad/2)-1), n+1] # view
    else
      xx = X[:, n+1] # view
    end
    xx .= x̂[1 .+ 2n .+ (-kn:kn)] .* conj.(x̂[1 .+ 2n .- (-kn:kn)])
  end
  if kernel.smooth > 0
    X = copy(filt(ones(R, kernel.smooth)./kernel.smooth, copy(X'))') # The copying helps with memory access performance
  end
  win === nothing || (X .*= win)
  w = Array{T,2}(undef, onesided ? nfft÷2+1 : nfft, N)
  P = onesided ? plan_rfft(zeros(T, nfft)) : plan_fft(zeros(complex(T), nfft))
  wo = Array{complex(T),1}(undef, onesided ? nfft÷2+1 : nfft)
  @views for j ∈ 1:N
    mul!(wo, P, X[:,j])
    w[:,j] .= real.(wo) ./ R(√(2π))
  end
  onesided && return TFD(w, collect(FFTW.rfftfreq(nfft, fs)), (0:N-1)./fs)
  TFD(fftshift(w, 1), collect(fftshift(FFTW.fftfreq(nfft, fs))), (0:N-1)./fs)
end
