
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
The power is real, for real and complex signals.

By default, the distribution is computed on several threads when the job is large
enough to benefit. Set `threads=false` to stay on the calling thread, or
`threads=true` to use threads whatever the size of the job.

# Examples:
```julia-repl
julia> x = chirp(Float64, 1kHz, 10kHz, 0.01𝓈, 44.1kHz);
julia> y = tfd(x, Wigner());
julia> plot(y; clim=(0,20))
julia> y = tfd(x, Wigner(nfft=512, smooth=10, method=:CM1980, window=hamming));
julia> plot(y; clim=(0,20))
```
"""
function tfd(s, kernel::Wigner; onesided=eltype(s)<:Real, fs=framerate(s), threads=nothing)
  T = float(eltype(s))
  onesided && !(T <: Real) && throw(ArgumentError("a one-sided distribution needs a real signal"))
  N = nframes(s)
  nfft = kernel.nfft <= 0 ? 2N : min(kernel.nfft, 2N)
  R = real(T)
  win = kernel.window === nothing ? nothing : R.(kernel.window isa Function ? kernel.window(nfft) : kernel.window)
  w = Matrix{R}(undef, onesided ? nfft÷2+1 : nfft, N)
  x̂ = convert(Vector{T}, _oversample2(_cpu(samples(s)), kernel.method))
  ranges = _chunks(1:N, _usethreads(threads, 5 * nfft * N) ? Threads.nthreads() : 1)
  _foreach(r -> _wigner!(w, x̂, win, nfft, onesided, r), ranges, length(ranges) > 1)
  if kernel.smooth > 1
    ranges = _chunks(axes(w, 1), _usethreads(threads, 0.2 * kernel.smooth * length(w)) ? Threads.nthreads() : 1)
    _foreach(r -> _smooth!(w, kernel.smooth, r), ranges, length(ranges) > 1)
  end
  onesided && return TFD(w, collect(FFTW.rfftfreq(nfft, fs)), (0:N-1)./fs)
  TFD(w, collect(fftshift(FFTW.fftfreq(nfft, fs))), (0:N-1)./fs)
end

function _oversample2(x, method)
  # Chassande-Mottin & Pai, IEEE Sig. Proc. Letters, 12(7), 2005.
  method === :CMP2005 && return repeat(x; inner=2)
  # Claasen & Mecklenbräuker, Philips J. Res., 35(4/5), p276–300, 1980.
  method === :CM1980 || throw(ArgumentError("unknown method $method"))
  x̂ = resample(x, 2)
  vcat(x̂, zeros(eltype(x̂), max(0, 2 * length(x) - length(x̂))))
end

function _wigner!(w, x̂, win, nfft, onesided, columns)
  nfft == 0 && return
  N2 = length(x̂)
  u = zeros(onesided ? eltype(x̂) : complex(eltype(x̂)), nfft)
  v = Vector{complex(eltype(x̂))}(undef, size(w, 1))
  P = onesided ? plan_rfft(u) : plan_fft(u)
  c = nfft÷2 + 1
  scale = eltype(w)(√(2π))
  for j ∈ columns
    m = 2j - 1
    kn = min(m - 1, N2 - m, (nfft - 1)÷2)
    fill!(u, 0)
    for k ∈ -kn:kn
      p = x̂[m + k] * conj(x̂[m - k])
      u[mod1(k + 1, nfft)] = win === nothing ? p : p * win[c + k]
    end
    mul!(v, P, u)
    if onesided
      for i ∈ eachindex(v)
        w[i, j] = real(v[i]) / scale
      end
    else
      for i ∈ eachindex(v)
        w[mod1(i + nfft÷2, nfft), j] = real(v[i]) / scale
      end
    end
  end
end

# moving average over the last `n` columns, in place, for the given rows
function _smooth!(w, n, rows)
  @views for j ∈ reverse(axes(w, 2))
    for i ∈ max(1, j-n+1):j-1
      w[rows, j] .+= w[rows, i]
    end
    w[rows, j] ./= n
  end
end
