export psd, psd!, specgram, specgram!, freqz, freqz!, plotfreqresp, plotfreqresp!

### types

"""
Power spectral density of a signal, as returned by [`psd`](@ref) with
`backend=:data`. It can be plotted with `plot` from `Plots` or `Makie`.
"""
struct PSD{T<:Real}
  f::Vector{Float64}    # frequencies (Hz)
  power::Matrix{T}      # power per Hz, one row per frequency, one column per channel
end

"""
Spectrogram of a signal, as returned by [`specgram`](@ref) with `backend=:data`.
It can be plotted with `plot` from `Plots` or `Makie`.
"""
struct Specgram{T<:Real}
  t::Vector{Float64}    # times (s)
  f::Vector{Float64}    # frequencies (Hz)
  power::Matrix{T}      # power per Hz, one row per frequency, one column per time
end

"""
Frequency response of a digital filter, as returned by [`freqz`](@ref) with
`backend=:data`. It can be plotted with `plot` from `Plots` or `Makie`.
"""
struct FreqZ{T<:Complex}
  f::Vector{Float64}    # frequencies (Hz)
  h::Vector{T}          # complex response at each frequency
end

### plotting packages

const BACKENDS = Symbol[]
const ACTIVE_BACKEND = Ref{Union{Nothing,Symbol}}(nothing)

"""
    SignalAnalysis.backend!(name)

Selects the plotting package (`:Plots` or `:Makie`) that [`psd`](@ref),
[`specgram`](@ref) and [`freqz`](@ref) plot with. This is only needed when both
packages are loaded, as otherwise the loaded one is used. When both are loaded,
the one loaded last is used until another is selected.

The `backend` keyword of the plotting functions selects the package for a
single call.
"""
function backend!(name::Symbol)
  name ∈ BACKENDS || throw(ArgumentError("backend $(repr(name)) is not loaded"))
  ACTIVE_BACKEND[] = name
end

"""
    psd(data; kwargs...)

Plots the power spectral density of data. Requires `Plots` or a `Makie` backend
to be loaded.

# Optional keyword arguments
- `fs=1.0`: derived from the data if a `SampledSignal` is provided as input
- `nfft=512`: size of FFT window, which is reduced for a signal shorter than it
- `noverlap=nfft÷2`: window overlap size
- `window=hamming`: accepts any window from [`DSP.jl`](https://juliadsp.github.io/DSP.jl/stable/windows/),
  as a function or as a vector of length `nfft`
- `xscale=:auto`: one of `:auto`, `:identity` or `:log10`
- `xlims`: frequency axis limits as a tuple, in Hz
- `ylims=50`: a number gives the y-scale dB range below the maximum; limits
  may also be given as a tuple
- `backend=nothing`: plotting package to use (`:Plots` or `:Makie`), with
  `nothing` for the active one (see [`SignalAnalysis.backend!`](@ref)), or
  `:data` to return the power spectral density as a [`SignalAnalysis.PSD`](@ref)
  without plotting it
- other `kwargs` are passed on to the plotting package

With `Makie`, the place to plot at (such as `fig[1,2]`) may be given as the
first argument, before the data.
"""
function psd(args...; backend=nothing, fs=1.0, nfft=512, noverlap=nothing,
    window=hamming, kwargs...
)
  place, s = _place_and_data(args, "psd")
  _draw(_plot, "psd", _psd(s, fs, nfft, noverlap, window), place, backend; kwargs...)
end

"""
    psd!(data; kwargs...)

Adds a power spectral density to the current plot. The arguments are as for
[`psd`](@ref). With `Makie`, the axis to add to may be given as the first
argument, before the data.
"""
function psd!(args...; backend=nothing, fs=1.0, nfft=512, noverlap=nothing,
    window=hamming, kwargs...
)
  place, s = _place_and_data(args, "psd!")
  _draw(_plot!, "psd!", _psd(s, fs, nfft, noverlap, window), place, backend; kwargs...)
end

"""
    specgram(data; kwargs...)

Plots a spectrogram of the data. Requires `Plots` or a `Makie` backend to be
loaded.

# Optional keyword arguments
- `fs=1.0`: derived from the data if a `SampledSignal` is provided as input
- `nfft=256`: size of FFT window, which is reduced for a signal shorter than it
- `noverlap=nfft÷2`: window overlap size
- `window=hamming`: accepts any window from [`DSP.jl`](https://juliadsp.github.io/DSP.jl/stable/windows/),
  as a function or as a vector of length `nfft`
- `t0=0.0`: start time
- `crange=50`: color scale dB range for automatic scaling
- `xlims`, `ylims`: time and frequency axis limits as tuples, in seconds and Hz
- `downsample=:auto`: downsampling factor (integer) for time axis (`Plots` only)
- `pooling=:mean`: pooling mode (`:min`, `:max`, `:mean`, `nothing` or
  function) (`Plots` only)
- `backend=nothing`: plotting package to use (`:Plots` or `:Makie`), with
  `nothing` for the active one (see [`SignalAnalysis.backend!`](@ref)), or
  `:data` to return the spectrogram as a [`SignalAnalysis.Specgram`](@ref)
  without plotting it
- other `kwargs` are passed on to the plotting package

With `Plots`, a long spectrogram is downsampled along time when it is plotted.
With `Makie`, the plot shows the maximum over the bins that fall on each pixel,
and is redrawn when zoomed or panned.

With `Makie`, the place to plot at (such as `fig[1,2]`) may be given as the
first argument, before the data.
"""
function specgram(args...; backend=nothing, fs=1.0, nfft=256, noverlap=nothing,
    window=hamming, t0=0.0, kwargs...
)
  place, s = _place_and_data(args, "specgram")
  _draw(_plot, "specgram", _specgram(s, fs, nfft, noverlap, window, t0), place, backend; kwargs...)
end

"""
    specgram!(data; kwargs...)

Adds a spectrogram to the current plot. The arguments are as for
[`specgram`](@ref). With `Makie`, the axis to add to may be given as the first
argument, before the data.
"""
function specgram!(args...; backend=nothing, fs=1.0, nfft=256, noverlap=nothing,
    window=hamming, t0=0.0, kwargs...
)
  place, s = _place_and_data(args, "specgram!")
  _draw(_plot!, "specgram!", _specgram(s, fs, nfft, noverlap, window, t0), place, backend; kwargs...)
end

"""
    freqz(filter; kwargs...)
    freqz(num; kwargs...)
    freqz(num, den; kwargs...)

Plots frequency response of a digital filter. The filter may be a DSP.jl filter
(such as one designed by [`iir`](@ref)), a vector of FIR taps (such as one
designed by [`fir`](@ref)), or numerator and denominator coefficients. Requires
`Plots` or a `Makie` backend to be loaded.

# Optional keyword arguments
- `fs=1.0`: sampling frequency
- `nfreq=256`: number of frequency points to evaluate filter response at
- `xscale=:auto`: one of `:auto`, `:identity` or `:log10`
- `show=:both`: one of `:both`, `:mag` or `:phase`
- `unwrap=true`: unwrap the phase response
- `xlims`: frequency axis limits as a tuple, in Hz
- `ylims=50`: a number gives the dB range of the magnitude plot below its maximum;
  limits may also be given as a tuple
- `backend=nothing`: plotting package to use (`:Plots` or `:Makie`), with
  `nothing` for the active one (see [`SignalAnalysis.backend!`](@ref)), or
  `:data` to return the frequency response as a [`SignalAnalysis.FreqZ`](@ref)
  without plotting it
- other `kwargs` are passed on to the plotting package

With `Plots`, plot attributes apply to both magnitude and phase subplots. To set
attributes for each subplot separately, use a row matrix, e.g.
`ylims=[(-60, 0) (-π, π)]`.

With `Makie`, the place to plot at (such as `fig[1,2]`) may be given as the
first argument, before the filter. Properties for both axes may be given with
the `axis` keyword, e.g. `axis=(xticks=0:1000:8000,)`. The frequency axes of the
magnitude and phase plots are linked, so they zoom and pan together.
"""
function freqz(args...; backend=nothing, fs=1.0, nfreq=256, kwargs...)
  place, filt = _place_and_filter(args, "freqz")
  _draw(_plot, "freqz", _freqz(filt, fs, nfreq), place, backend; kwargs...)
end

"""
    freqz!(filter; kwargs...)
    freqz!(num; kwargs...)
    freqz!(num, den; kwargs...)

Adds the frequency response of a digital filter to the current plot. The
arguments are as for [`freqz`](@ref).

With `Makie`, the response is added to the first two axes of the current figure
(magnitude, then phase), or to the current axis if `show` is `:mag` or `:phase`.
A figure, an axis, or a tuple of two axes to add to may be given as the first
argument, before the filter.
"""
function freqz!(args...; backend=nothing, fs=1.0, nfreq=256, kwargs...)
  place, filt = _place_and_filter(args, "freqz!")
  _draw(_plot!, "freqz!", _freqz(filt, fs, nfreq), place, backend; kwargs...)
end

"""
Deprecated. Use [`freqz`](@ref) instead.
"""
function plotfreqresp(args...; kwargs...)
  @warn "`plotfreqresp` is deprecated, use `freqz` instead" maxlog=1
  freqz(args...; kwargs...)
end

"""
Deprecated. Use [`freqz!`](@ref) instead.
"""
function plotfreqresp!(args...; kwargs...)
  @warn "`plotfreqresp!` is deprecated, use `freqz!` instead" maxlog=1
  freqz!(args...; kwargs...)
end

### helpers

# each plotting extension adds methods for its own Val{name}:
#  _plot(::Val{name}, place..., data; kwargs...) and likewise for _plot!
function _plot end
function _plot! end

function _register_backend(name)
  name ∈ BACKENDS || push!(BACKENDS, name)
  ACTIVE_BACKEND[] = name
end

function _draw(plotfn, fname, data, place, backend; kwargs...)
  if backend === :data
    plotfn === _plot && isempty(place) && isempty(kwargs) ||
      throw(ArgumentError("$fname with backend=:data takes only the data and the analysis options"))
    return data
  end
  if backend === nothing
    backend = ACTIVE_BACKEND[]
    backend === nothing &&
      throw(ArgumentError("$fname needs Plots or a Makie backend to be loaded, or backend=:data"))
  elseif backend ∉ BACKENDS
    throw(ArgumentError("backend $(repr(backend)) is not loaded"))
  end
  plotfn(Val(backend), place..., data; kwargs...)
end

_isfilterarg(x) = x isa Union{FilterCoefficients,AbstractArray,Number}

function _place_and_data(args, fname)
  if count(a -> a isa AbstractArray, args) != 1 || !(last(args) isa AbstractArray)
    throw(ArgumentError("$fname should be provided timeseries data"))
  end
  args[1:end-1], last(args)
end

function _place_and_filter(args, fname)
  n = count(_isfilterarg, args)
  if n ∉ (1, 2) || !all(_isfilterarg, args[end-n+1:end])
    throw(ArgumentError("$fname should be provided filter details"))
  end
  args[1:end-n], _filter(args[end-n+1:end]...)
end

_filter(filt::FilterCoefficients) = filt
_filter(num) = PolynomialRatio(_coefficients(num), [1.0])
_filter(num, den) = PolynomialRatio(_coefficients(num), _coefficients(den))

_coefficients(x::AbstractArray) = x
_coefficients(x) = [x]

function _fftsize(nfft, n)
  nfft = nextfastfft(nfft)
  while nfft > n
    nfft = nfft ÷ 2
  end
  nfft
end

function _psd(s, fs, nfft, noverlap, window)
  s isa SampledSignal && (fs = framerate(s))
  x = samples(s)
  nfft = _fftsize(nfft, size(x, 1))
  noverlap === nothing && (noverlap = nfft ÷ 2)
  ps = [welch_pgram(x[:,j], nfft, noverlap; fs=inHz(fs), window) for j ∈ 1:size(x, 2)]
  f = collect(Float64, freq(first(ps)))
  i = sortperm(f)
  PSD(f[i], reduce(hcat, [power(p)[i] for p ∈ ps]))
end

function _specgram(s, fs, nfft, noverlap, window, t0)
  s isa SampledSignal && (fs = framerate(s))
  x = samples(s)
  size(x, 2) > 1 && throw(ArgumentError("specgram does not support multichannel data"))
  nfft = _fftsize(nfft, size(x, 1))
  noverlap === nothing && (noverlap = nfft ÷ 2)
  p = spectrogram(x[:,1], nfft, noverlap; fs=inHz(fs), window)
  f = collect(Float64, freq(p))
  i = sortperm(f)
  Specgram(collect(Float64, t0 .+ time(p)), f[i], power(p)[i,:])
end

function _freqz(filt, fs, nfreq)
  fs = inHz(fs)
  f = collect(range(0.0, fs/2; length=nfreq))
  FreqZ(f, freqresp(filt, 2π * f / fs))
end

# limits for a dB plot that shows a range of r dB below the maximum of y
function _dblims(y, r)
  y = filter(isfinite, y)
  isempty(y) && return (-r, 0)
  ymax = ceil(Int, maximum(y) / 5) * 5
  ymin = max(ymax - r, floor(Int, minimum(y) / 5) * 5)
  (ymin, ymax)
end

# factor to scale a time (s) or a frequency (Hz) by for display, and the unit that it is
#  then in, for a plot where the largest time or frequency is as given
_timeunit(tmax) = tmax <= 1 ? (1e3, "ms") : (1, "s")
_frequnit(fmax) = fmax >= 1e4 ? (1e-3, "kHz") : (1, "Hz")

# label for a time or frequency x in the given unit
function _unitlabel(x, (scale, unit); sigdigits=6)
  y = round(x * scale; sigdigits)
  "$(isinteger(y) ? Int(y) : y) $unit"
end

# label for a frequency (Hz) on a log axis, where each tick gets the unit that suits it
_logfreqlabel(f) = _unitlabel(f, abs(f) >= 1e3 ? (1e-3, "kHz") : (1, "Hz"); sigdigits=3)
