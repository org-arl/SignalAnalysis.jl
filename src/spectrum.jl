using FFTW: AbstractFFTs
import MetaArrays

export spectrum, tobin

struct SpectrumInfo
  fs::Float64
  n::Int
  onesided::Bool
  k0::Int
end

Base.keys(x::SpectrumInfo) = fieldnames(typeof(x))

const SampledSpectrum = MetaArray{<:Any,SpectrumInfo,T} where T

struct PeriodicView{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
  data::A
  info::SpectrumInfo
end

const PaddedSpectrum = MetaArray{<:PeriodicView,SpectrumInfo,T} where T
const NumericSpectrum = Union{MetaArray{<:Any,SpectrumInfo,<:Number,1},MetaArray{<:Any,SpectrumInfo,<:Number,2}}

_withinfo(X, m::SpectrumInfo) = MetaArray(m, X)

_spectruminfo(X::SampledSpectrum) = getfield(X, :meta)

_firstbin(X) = _spectruminfo(X).k0 + firstindex(X, 1) - 1
_lastbin(X) = _spectruminfo(X).k0 + lastindex(X, 1) - 1

"""
    spectrum(H, fs; onesided=false)
    spectrum(H, fs; onesided=true, n)

Creates a spectrum from FFT coefficients `H` of a signal sampled at rate `fs`.
Each column of `H` is a channel. A two-sided spectrum holds all `n = size(H, 1)`
bins of an `n`-point FFT. A one-sided spectrum holds the `n÷2+1` non-negative
frequency bins; `n` is only needed if it is odd.

# Examples:
```julia-repl
julia> h = ifft(spectrum(H, 8kHz))   # impulse response from frequency response H
```
"""
function spectrum(H::AbstractArray, fs; onesided=false, n=nothing)
  m = size(H, 1)
  if onesided
    n === nothing && (n = max(2 * (m - 1), 1))
    n ÷ 2 + 1 == m || throw(ArgumentError("a one-sided spectrum of an $n-point FFT has $(n ÷ 2 + 1) bins, not $m"))
  else
    n === nothing || throw(ArgumentError("n is only needed for one-sided spectra"))
    n = m
  end
  _withinfo(H, SpectrumInfo(inHz(fs), n, onesided, 0))
end

_fftspectrum(X, x::SampledSignal; onesided=false) =
  _withinfo(X, SpectrumInfo(framerate(x), nframes(x), onesided, 0))

SignalBase.framerate(X::SampledSpectrum) = X.fs

samples(X::SampledSpectrum) = samples(getfield(X, :data))

Base.show(io::IO, mime::MIME"text/plain", X::SampledSpectrum) = _show(io, mime, X)
Base.show(io::IO, mime::MIME"text/plain", X::MetaArray{<:AbstractRange,SpectrumInfo}) = _show(io, mime, X)

function _show(io, mime, X::SampledSpectrum)
  m = _spectruminfo(X)
  print(io, "SampledSpectrum of ", m.n, "-point signal @ ", m.fs, " Hz, bins ", _firstbin(X), ":", _lastbin(X))
  m.onesided && print(io, ", one-sided")
  X isa PaddedSpectrum && print(io, ", padded")
  print(io, ", ")
  show(io, mime, samples(X))
end

### periodic view of padded spectra

Base.size(p::PeriodicView) = size(p.data)
Base.axes(p::PeriodicView) = axes(p.data)

Base.checkbounds(::Type{Bool}, p::PeriodicView, i::PaddedIndex, j::PaddedIndex...) =
  Base.checkbounds_indices(Bool, Base.tail(axes(p.data)), j)

function _binvalue(p::PeriodicView{T}, k, j...) where T
  m = p.info
  b1 = m.k0 + firstindex(p.data, 1) - 1
  b1 ≤ k ≤ b1 + size(p.data, 1) - 1 ? p.data[firstindex(p.data, 1) + k - b1, j...] : zero(T)
end

function _periodicvalue(p::PeriodicView, i, j...)
  m = p.info
  k = m.k0 + i - 1
  if m.onesided
    kk = mod(k, m.n)
    kk ≤ m.n ÷ 2 ? _binvalue(p, kk, j...) : conj(_binvalue(p, m.n - kk, j...))
  else
    b1 = m.k0 + firstindex(p.data, 1) - 1
    _binvalue(p, b1 + mod(k - b1, m.n), j...)
  end
end

Base.getindex(p::PeriodicView{T,1}, i::Int) where T =
  checkbounds(Bool, p.data, i) ? @inbounds(p.data[i]) : _periodicvalue(p, i)
Base.getindex(p::PeriodicView{T,2}, i::Int, j::Int) where T =
  checkbounds(Bool, p.data, i, j) ? @inbounds(p.data[i, j]) : _periodicvalue(p, i, j)

samples(p::PeriodicView) = samples(p.data)

### padding

"""
    padded(X::SampledSpectrum)
    padded(X::SampledSpectrum, padding)

Pads spectrum `X` with zeros. Without `padding`, the spectrum is padded
indefinitely: the result is a view with the same indices as `X`, but any index is
valid, giving zeros within one period of the FFT grid, and repeating periodically
beyond it. One-sided spectra are extended by conjugate symmetry, as for a real
signal.

With `padding` (a number, or a tuple of left and right amounts), the result is a
new spectrum indexed from 1, extended by that many zero bins on each side, within
one period of its FFT grid. Its frequencies stay correct, since the spectrum keeps
track of its bins.

A padded spectrum can be inverted with `ifft` or `irfft`, which select one period
of it. This allows a band of a spectrum to be inverted, e.g. `ifft(padded(X[a:b]))`.
"""
padded(X::PaddedSpectrum; kwargs...) = (_nokeywords(kwargs); X)

function padded(X::SampledSpectrum; kwargs...)
  _nokeywords(kwargs)
  _withinfo(PeriodicView(getfield(X, :data), _spectruminfo(X)), _spectruminfo(X))
end

function padded(X::SampledSpectrum, padding; kwargs...)
  _nokeywords(kwargs)
  X isa PaddedSpectrum && throw(ArgumentError("spectrum is already padded indefinitely"))
  left, right = length(padding) == 1 ? (padding, padding) : (padding[1], padding[2])
  m = _spectruminfo(X)
  if m.onesided
    _firstbin(X) - left ≥ 0 && _lastbin(X) + right ≤ m.n ÷ 2 ||
      throw(ArgumentError("one-sided spectrum can only be padded within bins 0:$(m.n ÷ 2)"))
  else
    size(X, 1) + left + right ≤ m.n ||
      throw(ArgumentError("spectrum can only be padded within one period of $(m.n) bins"))
  end
  _withinfo(samples(padded(samples(X), (left, right))), SpectrumInfo(m.fs, m.n, m.onesided, _firstbin(X) - left))
end

_nokeywords(kwargs) = isempty(kwargs) || throw(ArgumentError("spectra are padded with zeros, without keyword options"))

### indexing

const FrequencyIndex = Union{Units.Unitful.Frequency,AbstractArray{<:Units.Unitful.Frequency}}

_toindex(X, i) = i
_toindex(X, f::FrequencyIndex) = _nofrequencyindex()

_nofrequencyindex() = throw(ArgumentError("a frequency is not an index; use X(f) for the value at frequency f, " *
  "X[tobin(f, X)] for the nearest bin, or X[f1:f2] for the bins in a frequency band"))

function _toindex(X, t::Tuple{Units.Unitful.Frequency,Units.Unitful.Frequency})
  r = tobin(t, X)
  X isa PaddedSpectrum || Base.checkindex(Bool, axes(X, 1), r) ||
    throw(ArgumentError("frequency band $(t[1]) to $(t[2]) is outside the spectrum; use fftshift() or padded() for negative frequencies"))
  r
end

_sliceinfo(X, i) = ndims(X) == 1 ? _sliceinfo(_spectruminfo(X), i) : nothing
_sliceinfo(X, i, j...) = _sliceinfo(_spectruminfo(X), i)
_sliceinfo(m::SpectrumInfo, i) = nothing
_sliceinfo(m::SpectrumInfo, ::Colon) = m
_sliceinfo(m::SpectrumInfo, i::AbstractUnitRange{<:Integer}) = SpectrumInfo(m.fs, m.n, m.onesided, m.k0 + first(i) - 1)

function _sliceinfo(m::SpectrumInfo, i::AbstractRange{<:Integer})
  s = step(i)
  s == 1 && return SpectrumInfo(m.fs, m.n, m.onesided, m.k0 + first(i) - 1)
  k = m.k0 + first(i) - 1
  s > 0 && mod(m.n, s) == 0 && mod(k, s) == 0 ||
    throw(ArgumentError("stride $s does not align with the FFT grid; use samples() for arbitrary bin selections"))
  SpectrumInfo(m.fs, m.n ÷ s, m.onesided, k ÷ s)
end

function _sidedness(X, m::SpectrumInfo, i)
  X isa PaddedSpectrum && m.onesided || return m
  len = i isa Colon ? size(X, 1) : length(i)
  0 ≤ m.k0 && m.k0 + len - 1 ≤ m.n ÷ 2 && return m
  SpectrumInfo(m.fs, m.n, false, m.k0)
end

function _spectrumindex(f, X, I...)
  J = map(i -> _toindex(X, i), I)
  data = getfield(X, :data)
  m = _sliceinfo(X, J...)
  m === nothing ? f(data, J...) : _withinfo(f(data, J...), _sidedness(X, m, first(J)))
end

Base.getindex(X::SampledSpectrum, i...) = _spectrumindex(getindex, X, i...)
Base.getindex(X::SampledSpectrum, i::Int...) = getindex(getfield(X, :data), i...)
Base.view(X::SampledSpectrum, i...) = _spectrumindex(view, X, i...)
Base.view(X::SampledSpectrum, i::Union{Real,AbstractArray}...) = _spectrumindex(view, X, i...)
Base.view(X::SampledSpectrum, i::Union{Real,Base.AbstractCartesianIndex,AbstractArray}...) = _spectrumindex(view, X, i...)

Base.setindex!(X::SampledSpectrum, v, t::Tuple{Units.Unitful.Frequency,Units.Unitful.Frequency}, j...) =
  setindex!(X, v, tobin(t, X), j...)

Base.setindex!(X::SampledSpectrum, v, f::FrequencyIndex, j...) = _nofrequencyindex()

### concatenation

function _samegrid(X, Y)
  a, b = _spectruminfo(X), _spectruminfo(Y)
  a.fs == b.fs && a.n == b.n && a.onesided == b.onesided
end

function Base.vcat(X::NumericSpectrum, Xs::AbstractVecOrMat{<:Number}...)
  all(x -> x isa SampledSpectrum, Xs) || return vcat(samples(X), map(samples, Xs)...)
  prev = X
  for x ∈ Xs
    _samegrid(X, x) && _firstbin(x) == _lastbin(prev) + 1 ||
      throw(ArgumentError("spectra must be contiguous segments of the same FFT grid to be concatenated"))
    prev = x
  end
  m = _spectruminfo(X)
  m.onesided || _lastbin(prev) - _firstbin(X) < m.n ||
    throw(ArgumentError("concatenated spectrum exceeds one period of $(m.n) bins"))
  _withinfo(vcat(samples(X), map(samples, Xs)...), SpectrumInfo(m.fs, m.n, m.onesided, _firstbin(X)))
end

function Base.hcat(X::NumericSpectrum, Xs::AbstractVecOrMat{<:Number}...)
  all(x -> x isa SampledSpectrum, Xs) || return hcat(samples(X), map(samples, Xs)...)
  all(x -> _samegrid(X, x) && _firstbin(x) == _firstbin(X) && _lastbin(x) == _lastbin(X), Xs) ||
    throw(ArgumentError("spectra must have identical FFT grids to be concatenated as channels"))
  m = _spectruminfo(X)
  _withinfo(hcat(samples(X), map(samples, Xs)...), SpectrumInfo(m.fs, m.n, m.onesided, _firstbin(X)))
end

### frequencies

"""
    domain(X::SampledSpectrum)

Returns the frequencies (in Hz) of the bins of spectrum `X`, as a range. The
frequencies are not wrapped, so an unshifted two-sided spectrum spans `0` to
`fs`, and a shifted one spans `-fs/2` to `fs/2`. Use [`fftfreq`](@ref) for
frequencies wrapped to the interval `[-fs/2, fs/2)`.
"""
domain(X::SampledSpectrum) = (_firstbin(X):_lastbin(X)) .* (framerate(X) / _spectruminfo(X).n)

"""
    fftfreq(X::SampledSpectrum)

Returns the frequencies (in Hz) of the bins of spectrum `X`, wrapped to the
interval `[-fs/2, fs/2)` for two-sided spectra.
"""
function AbstractFFTs.fftfreq(X::SampledSpectrum)
  f = collect(domain(X))
  _spectruminfo(X).onesided && return f
  fs = framerate(X)
  mod.(f .+ fs / 2, fs) .- fs / 2
end

"""
    fftfreq(x::SampledSignal)
    fftfreq(n, x::SampledSignal)

Frequencies of the bins of an `n`-point FFT of signal `x`. If `n` is not
specified, the number of frames in `x` is used.
"""
AbstractFFTs.fftfreq(x::SampledSignal) = fftfreq(nframes(x), framerate(x))
AbstractFFTs.fftfreq(n::Integer, x::SampledSignal) = fftfreq(n, framerate(x))

"""
    tobin(f, X::SampledSpectrum)
    tobin(f, fs, n)

Converts frequency `f` to the index of the nearest bin in spectrum `X`, or in an
unshifted `n`-point FFT at sampling rate `fs`. Frequencies without units are in Hz.
Each frequency in a vector or in a range with a step also gives its nearest bin.

As in [`toframe`](@ref), a frequency band (`f1:f2` with units, or a tuple
`(f1, f2)`) gives the range of bins at frequencies from `f1` to `f2`, both
included. No bin outside the band is included, so the range is empty if there
is no bin in the band. This is the range used to slice a spectrum as `X[f1:f2]`.

Indices are not wrapped or bounds checked, so negative frequencies in an
unshifted spectrum map to indices that are only valid in a padded spectrum.

# Examples:
```julia-repl
julia> X = fft(signal(randn(1000), 8kHz));
julia> tobin(1kHz, X)
126

julia> tobin((1kHz, 2kHz), X)
126:251

julia> tobin((1001Hz, 1999Hz), X)
127:250
```
"""
tobin(f, X::SampledSpectrum) = round.(Int, inHz.(f) .* (_spectruminfo(X).n / framerate(X))) .- _spectruminfo(X).k0 .+ 1
tobin(f::Tuple{Any,Any}, X::SampledSpectrum) = tobin(f, framerate(X), _spectruminfo(X).n) .- _spectruminfo(X).k0
tobin(f, fs, n) = round.(Int, inHz.(f) .* (n / inHz(fs))) .+ 1
tobin(f::Tuple{Any,Any}, fs, n) = _integersin(inHz(f[1]) * (n / inHz(fs)), inHz(f[2]) * (n / inHz(fs))) .+ 1

"""
    freq(i, X::SampledSpectrum)

Gets the frequency (in Hz) of the `i`th bin of spectrum `X`. The index `i` can be
a range or an array of indices, and may lie outside `X` for padded spectra.
"""
DSP.freq(i::Real, X::SampledSpectrum) = (_spectruminfo(X).k0 + i - 1) * (framerate(X) / _spectruminfo(X).n)
DSP.freq(i::AbstractArray{<:Real}, X::SampledSpectrum) = (_spectruminfo(X).k0 .+ i .- 1) .* (framerate(X) / _spectruminfo(X).n)

### values between bins

const FrequencyLike = Union{Real,Units.Unitful.Frequency}

"""
    (X::SampledSpectrum)(f; threads=nothing)
    (X::SampledSpectrum)(f, ch; threads=nothing)

Evaluate spectrum `X` at frequency `f`, which may lie between bins. The frequency
`f` is in Hz, or may be given with frequency units (e.g. `1.5kHz`). The result is
the discrete-time Fourier transform of the signal that the spectrum represents, so
it is exact, and agrees with the bins at bin frequencies, up to rounding. As for
the bins, time 0 of that signal is its first sample. The result is periodic in
frequency, with period `fs`, and one-sided spectra are extended by conjugate
symmetry, as for a real signal.

The spectrum must be complete: all bins of a two-sided spectrum (shifted or not),
all non-negative frequency bins of a one-sided spectrum, or a [`padded`](@ref)
spectrum, whose missing bins are zero. Each value takes `O(n)` operations for an
`n`-point FFT, so for values on a fine regular grid, zero-padding the signal
before the FFT is faster.

For a single-channel spectrum, `X(f)` returns a single value. For a multichannel
spectrum, it returns a vector with one value per channel, and `X(f, ch)` returns
the value of channel `ch`. If `f` is a vector of frequencies, the result is a
vector (for a single-channel spectrum, or when `ch` is given), or a matrix with
one row per frequency and one column per channel. By default, a vector of
frequencies is evaluated on several threads when the job is large enough to
benefit. Set `threads=false` to stay on the calling thread, or `threads=true`
to use threads whatever the size of the job.

# Examples:
```julia-repl
julia> X = fft(signal(cos.(2π * 1050 * (0:99) / 8000), 8kHz));

julia> abs(X(1kHz))
22.887595468624955

julia> abs(X(1050))
50.48110116186148
```
"""
function (X::SampledSpectrum)(f::FrequencyLike)
  B, ks = _binswithindices(X)
  _dtftvalue(B, ks, _fractionalbin(f, X))
end

function (X::SampledSpectrum)(f::FrequencyLike, ch::Integer)
  Base.checkindex(Bool, axes(X, 2), ch) || throw(BoundsError(X, (f, ch)))
  B, ks = _binswithindices(X)
  _dtftvalue(B, ks, _fractionalbin(f, X), ch)
end

function (X::SampledSpectrum)(f::AbstractVector; threads=nothing)
  B, ks = _binswithindices(X)
  _dtftvalue(B, ks, X, f, threads)
end

function (X::SampledSpectrum)(f::AbstractVector, ch::Integer; threads=nothing)
  Base.checkindex(Bool, axes(X, 2), ch) || throw(BoundsError(X, (f, ch)))
  B, ks = _binswithindices(X)
  _dtftvalue(B, ks, X, f, ch, threads)
end

_fractionalbin(f, X) = Float64(inHz(f)) * _spectruminfo(X).n / framerate(X)

# bins of a complete spectrum, with the FFT bin number of each row
function _binswithindices(X::SampledSpectrum)
  m = _spectruminfo(X)
  X isa PaddedSpectrum && return _gatherbins(X, 0:m.n-1), 0:m.n-1
  m.onesided && return _gatherbins(padded(_withinfo(_onesidedbins(X), m)), 0:m.n-1), 0:m.n-1
  size(X, 1) == m.n || _incomplete(X)
  samples(X), _firstbin(X):_lastbin(X)
end

_dtftvalue(B::AbstractVector, ks, ν::Real) = _dtftvalue(B, ks, ν, 1)
_dtftvalue(B::AbstractMatrix, ks, ν::Real) = [_dtftvalue(B, ks, ν, j) for j ∈ axes(B, 2)]
_dtftvalue(B::AbstractVector, ks, X, f::AbstractVector, threads) = _dtftvalue(B, ks, X, f, 1, threads)

function _dtftvalue(B, ks, X, f::AbstractVector, ch, threads)
  Base.require_one_based_indexing(f)
  y = Vector{complex(float(eltype(B)))}(undef, length(f))
  threaded = _usethreads(threads, DTFT_TIME * length(ks) * length(y))
  _foreach(i -> y[i] = _dtftvalue(B, ks, _fractionalbin(f[i], X), ch), eachindex(f), threaded)
  y
end

function _dtftvalue(B::AbstractMatrix, ks, X, f::AbstractVector, threads)
  Base.require_one_based_indexing(f)
  y = Matrix{complex(float(eltype(B)))}(undef, length(f), size(B, 2))
  threaded = _usethreads(threads, DTFT_TIME * length(ks) * length(y))
  _foreach(eachindex(f), threaded) do i
    ν = _fractionalbin(f[i], X)
    for (k, j) ∈ enumerate(axes(B, 2))
      y[i, k] = _dtftvalue(B, ks, ν, j)
    end
  end
  y
end

# estimated time in nanoseconds for the contribution of one bin to one value
const DTFT_TIME = 18

function _dtftvalue(B, ks, ν::Real, ch)
  T = complex(float(eltype(B)))
  n = length(ks)
  acc = zero(T)
  for (i, k) ∈ zip(axes(B, 1), ks)
    acc += T(_dirichlet(ν - k, n)) * B[i, ch]
  end
  acc
end

# DTFT at fractional bin δ of a unit bin at 0 of an n-point DFT
function _dirichlet(δ, n)
  isinteger(δ / n) && return one(ComplexF64)
  cispi(-δ * (n - 1) / n) * sinpi(δ) / (n * sinpi(δ / n))
end

### transforms

function _checkregion(region)
  region ∈ (1, (1,), 1:1) ||
    throw(ArgumentError("signals are transformed along time (dimension 1) only; use samples() for other regions"))
end

function _gatherbins(X::PaddedSpectrum, bins)
  k0 = _spectruminfo(X).k0
  p = getfield(X, :data)
  ndims(p) == 1 ? [p[k - k0 + 1] for k ∈ bins] : [p[k - k0 + 1, j] for k ∈ bins, j ∈ axes(p, 2)]
end

function _incomplete(X)
  m = _spectruminfo(X)
  !m.onesided && size(X, 1) == m.n &&
    throw(ArgumentError("spectrum is shifted; use ifftshift() or padded() before inverting"))
  throw(ArgumentError("spectrum is incomplete; use padded() to zero-fill the missing bins"))
end

function _twosidedbins(X::SampledSpectrum)
  m = _spectruminfo(X)
  m.onesided && throw(ArgumentError("spectrum is one-sided; use irfft() or brfft(), or padded() to invert"))
  size(X, 1) == m.n && mod(_firstbin(X), m.n) == 0 || _incomplete(X)
  samples(X)
end

_twosidedbins(X::PaddedSpectrum) = _gatherbins(X, 0:_spectruminfo(X).n-1)

function _onesidedbins(X::SampledSpectrum)
  m = _spectruminfo(X)
  nbins = m.n ÷ 2 + 1
  m.onesided || return collect(selectdim(_twosidedbins(X), 1, 1:nbins))
  size(X, 1) == nbins && _firstbin(X) == 0 || _incomplete(X)
  samples(X)
end

_onesidedbins(X::PaddedSpectrum) = _gatherbins(X, 0:_spectruminfo(X).n÷2)

"""
    fft(x::SampledSignal)
    rfft(x::SampledSignal)

Computes the FFT of each channel of signal `x`, along time. The result is a
spectrum that keeps the sampling rate of `x`, so that [`domain`](@ref) gives the
frequency of each bin, and `ifft` (or `irfft`) restores a signal at the original
sampling rate. A spectrum may be shifted using `fftshift` and `ifftshift`, sliced,
concatenated and [`padded`](@ref).

Inverse transforms need a complete spectrum: all bins of an unshifted grid, or a
padded spectrum, from which one period is selected. `irfft` uses the non-negative
frequency bins, so it also accepts two-sided spectra.
"""
AbstractFFTs.fft(x::SampledSignal, region=1; kwargs...) =
  (_checkregion(region); _fftspectrum(fft(samples(x), 1; kwargs...), x))

AbstractFFTs.rfft(x::SampledSignal, region=1; kwargs...) =
  (_checkregion(region); _fftspectrum(rfft(samples(x), 1; kwargs...), x; onesided=true))

for f ∈ (:ifft, :bfft)
  @eval AbstractFFTs.$f(x::SampledSignal, args...; kwargs...) = $f(samples(x), args...; kwargs...)
  @eval function AbstractFFTs.$f(X::SampledSpectrum, region=1; kwargs...)
    _checkregion(region)
    signal($f(_twosidedbins(X), 1; kwargs...), framerate(X))
  end
end

for f ∈ (:irfft, :brfft)
  @eval AbstractFFTs.$f(x::SampledSignal, d::Integer, args...; kwargs...) = $f(samples(x), d, args...; kwargs...)
  @eval AbstractFFTs.$f(X::SampledSpectrum; kwargs...) = signal($f(_onesidedbins(X), _spectruminfo(X).n, 1; kwargs...), framerate(X))
  @eval function AbstractFFTs.$f(X::SampledSpectrum, d::Integer, region=1; kwargs...)
    _checkregion(region)
    d == _spectruminfo(X).n ||
      throw(ArgumentError("spectrum is from a $(_spectruminfo(X).n)-point FFT, so cannot be inverted to $d points"))
    $f(X; kwargs...)
  end
end

for (f, from, to) ∈ ((:fftshift, :(0), :(-(m.n ÷ 2))), (:ifftshift, :(-(m.n ÷ 2)), :(0)))
  @eval function AbstractFFTs.$f(X::SampledSpectrum, dims=1)
    _checkregion(dims)
    m = _spectruminfo(X)
    X isa PaddedSpectrum && throw(ArgumentError("padded spectra need not be shifted, as inverse transforms select one period"))
    m.onesided && throw(ArgumentError("one-sided spectra cannot be shifted"))
    size(X, 1) == m.n || throw(ArgumentError("only complete spectra can be shifted"))
    mod(_firstbin(X) - $from, m.n) == 0 ||
      throw(ArgumentError($(f == :fftshift ? "spectrum is already shifted" : "spectrum is not shifted")))
    _withinfo($f(samples(X), 1), SpectrumInfo(m.fs, m.n, false, $to))
  end
end

### reductions

const SampledArray = Union{SampledSignal,SampledSpectrum}

Base.mapreduce(f, op, A::SampledArray; dims=:, kwargs...) = mapreduce(f, op, samples(A); dims=dims, kwargs...)
Base.findmax(f, A::SampledArray; dims=:) = findmax(f, samples(A); dims=dims)
Base.findmin(f, A::SampledArray; dims=:) = findmin(f, samples(A); dims=dims)
Base.findmax(A::SampledArray; dims=:) = findmax(samples(A); dims=dims)
Base.findmin(A::SampledArray; dims=:) = findmin(samples(A); dims=dims)
Statistics.mean(A::SampledArray; dims=:) = mean(samples(A); dims=dims)
Statistics.mean(f, A::SampledArray; dims=:) = mean(f, samples(A); dims=dims)
Statistics.var(A::SampledArray; dims=:, kwargs...) = var(samples(A); dims=dims, kwargs...)
Statistics.std(A::SampledArray; dims=:, kwargs...) = std(samples(A); dims=dims, kwargs...)
Statistics.median(A::SampledArray; dims=:) = median(samples(A); dims=dims)

### combining

function MetaArrays.metamerge(a::SpectrumInfo, b::SpectrumInfo)
  a == b && return a
  a.fs == b.fs || throw(ArgumentError("cannot combine spectra with different sampling rates ($(a.fs) and $(b.fs) Hz)"))
  a.n == b.n || throw(ArgumentError("cannot combine spectra from FFTs of different lengths ($(a.n) and $(b.n) points)"))
  a.onesided == b.onesided || throw(ArgumentError("cannot combine a one-sided spectrum with a two-sided one"))
  throw(ArgumentError("cannot combine spectra covering different bins (starting at bins $(a.k0) and $(b.k0)); use samples() on one of them to keep the bins of the other"))
end

function MetaArrays.metamerge(a::SamplingInfo, b::SamplingInfo)
  a == b && return a
  throw(ArgumentError("cannot combine signals with different sampling rates ($(a.fs) and $(b.fs) Hz)"))
end

MetaArrays.metamerge(::SpectrumInfo, ::SamplingInfo) =
  throw(ArgumentError("cannot combine a spectrum with a signal; use samples() if this is intended"))
MetaArrays.metamerge(::SamplingInfo, ::SpectrumInfo) =
  throw(ArgumentError("cannot combine a signal with a spectrum; use samples() if this is intended"))

Base.diff(X::SampledSpectrum; dims::Integer) = diff(samples(X); dims=dims)
Base.diff(X::MetaArray{<:AbstractVector,SpectrumInfo}) = diff(samples(X))
