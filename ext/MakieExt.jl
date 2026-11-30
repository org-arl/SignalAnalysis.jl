module MakieExt

using SignalAnalysis
using SignalAnalysis: SampledSignal, SampledSpectrum, PSD, Specgram, FreqZ
using SignalAnalysis: _dblims, _usethreads, _chunks, _tmap, _timeunit, _frequnit, _logfreqlabel
using Makie
using Makie: SpecApi, PlotSpec, ConversionTrait, EndPoints
using DSP.Periodograms

# time per sample (ns) to reduce a signal for display, used to decide on threading
const REDUCE_TIME = 2

# a view of up to this many samples is redrawn while it is being dragged, and a
#  longer one is redrawn when the mouse button or key is released
const MAX_LIVE_SAMPLES = 20_000_000

### types

# one channel of a signal, with the time axis it is drawn against
struct Trace{T<:AbstractVector{<:Real}}
  y::T                # samples
  fs::Float64         # sampling rate (Hz)
  t0::Float64         # time of the first sample (s)
end

# part of the plot area that is in view
struct View
  limits::Rect2d      # axis limits
  size::Vec2{Int}     # size in pixels
end

# time-frequency image
struct TFImage
  z::Matrix{Float32}                            # one row per time, one column per frequency
  clims::Union{Nothing,NTuple{2,Float64}}       # default color limits
end

# matrix that Makie's Resampler reads by taking the maximum over the cells
#  that fall on each pixel
struct MaxPooled <: AbstractMatrix{Float32}
  z::Matrix{Float32}
end

Base.size(m::MaxPooled) = size(m.z)
Base.getindex(m::MaxPooled, i::Int, j::Int) = m.z[i,j]

function (m::MaxPooled)(xs::AbstractVector, ys::AbstractVector)
  is = _blocks(xs, size(m.z, 1))
  js = _blocks(ys, size(m.z, 2))
  [maximum(view(m.z, i, j)) for i ∈ is, j ∈ js]
end

struct TraceConversion <: ConversionTrait end
struct TFImageConversion <: ConversionTrait end

const TracePlots = Union{Lines,Scatter,Stem}
const TraceLines = Lines{<:Tuple{<:Trace}}
const TraceScatter = Scatter{<:Tuple{<:Trace}}
const TraceStem = Stem{<:Tuple{<:Trace}}
const TracePlot = Union{TraceLines,TraceScatter,TraceStem}
const TFImageArgs = Tuple{EndPoints{Float32},EndPoints{Float32},TFImage}
const TFImagePlot = Heatmap{<:TFImageArgs}

### signals

Makie.plottype(::SampledSignal) = Lines
Makie.used_attributes(::Type{<:TracePlots}, ::SampledSignal) = (:t0, :xlims, :ylims)
Makie.conversion_trait(::Type{<:TracePlots}, ::SampledSignal) = TraceConversion()
Makie.types_for_plot_arguments(::Type{<:TracePlots}, ::TraceConversion) = Tuple{<:Trace}

function Makie.convert_arguments(P::Type{<:TracePlots}, s::SampledSignal; t0=0.0, xlims=nothing,
    ylims=nothing
)
  x = samples(s)
  fs = Float64(framerate(s))
  if size(x, 2) > 1
    return [PlotSpec(P, signal(view(x, :, j), fs); t0, label="Channel $j") for j ∈ axes(x, 2)]
  end
  y = vec(x)
  eltype(y) <: Complex && (y = abs.(y))
  (Trace(y, fs, Float64(t0)),)
end

function Makie.preferred_axis_attributes(::Type{Axis}, plot::Plot, s::SampledSignal)
  (xlabel="Time", xtickformat=_timeticks, limits=_limits(plot))
end

function Makie.plot!(p::TraceLines)
  _track_view!(p)
  map!((tr, v) -> _linepoints(tr, v), p.attributes, [:trace, :trace_view], :reduced)
  lines!(p, p.attributes, p.reduced)
  p
end

function Makie.plot!(p::TraceScatter)
  _track_view!(p)
  map!((tr, v) -> _scatterpoints(tr, v), p.attributes, [:trace, :trace_view], :reduced)
  scatter!(p, p.attributes, p.reduced)
  p
end

function Makie.plot!(p::TraceStem)
  _track_view!(p)
  map!((tr, v) -> _scatterpoints(tr, v), p.attributes, [:trace, :trace_view], :reduced)
  map!((tr, v, offset) -> _stempoints(tr, v, offset), p.attributes, [:trace, :trace_view, :offset], :stems)
  map!(_trunkpoints, p.attributes, [:trace, :offset], :trunk)
  lines!(p, p.trunk; linewidth=p.trunkwidth, color=p.trunkcolor, colormap=p.trunkcolormap,
    colorscale=p.colorscale, colorrange=p.trunkcolorrange, visible=p.visible,
    linestyle=p.trunklinestyle, inspectable=p.inspectable)
  linesegments!(p, p.stems; linewidth=p.stemwidth, color=p.stemcolor, colormap=p.stemcolormap,
    colorscale=p.colorscale, colorrange=p.stemcolorrange, visible=p.visible,
    linestyle=p.stemlinestyle, inspectable=p.inspectable)
  scatter!(p, p.reduced; color=p.color, colormap=p.colormap, colorscale=p.colorscale,
    colorrange=p.colorrange, markersize=p.markersize, marker=p.marker,
    strokecolor=p.strokecolor, strokewidth=p.strokewidth, visible=p.visible,
    inspectable=p.inspectable)
  p
end

Makie.data_limits(p::TracePlot) = p.trace_limits[]
Makie.boundingbox(p::TracePlot, space::Symbol=:data) = Makie.apply_transform_and_model(p, Makie.data_limits(p))

### spectra

Makie.plottype(::SampledSpectrum) = Lines
Makie.used_attributes(::Type{<:TracePlots}, ::SampledSpectrum) = (:db, :wrap, :xlims, :ylims)

function Makie.convert_arguments(P::Type{<:TracePlots}, X::SampledSpectrum; db=true, wrap=true, xlims=nothing, ylims=50
)
  f, y = _spectrum(X, db, wrap)
  size(y, 2) == 1 && return (Point2d.(f, vec(y)),)
  [PlotSpec(P, Point2d.(f, y[:,j]); label="Channel $j") for j ∈ axes(y, 2)]
end

function Makie.preferred_axis_attributes(::Type{Axis}, plot::Plot, X::SampledSpectrum)
  db = _option(plot, :db, true)
  ylims = _option(plot, :ylims, db ? 50 : nothing)
  _, y = _spectrum(X, db, _option(plot, :wrap, true))
  ylims isa Real && !db && throw(ArgumentError("ylims given as a dB range needs db=true"))
  ylims isa Real && (ylims = _dblims(y, ylims))
  (xlabel="Frequency", xtickformat=_freqticks, ylabel=db ? "Magnitude (dB)" : "Magnitude",
    limits=(_option(plot, :xlims, nothing), ylims))
end

### power spectral density

Makie.plottype(::PSD) = Lines
Makie.used_attributes(::Type{<:TracePlots}, ::PSD) = (:xscale, :xlims, :ylims)

function Makie.convert_arguments(P::Type{<:TracePlots}, p::PSD; xscale=:auto, xlims=nothing, ylims=50)
  y = pow2db.(p.power)
  size(y, 2) == 1 && return (Point2d.(p.f, vec(y)),)
  [PlotSpec(P, Point2d.(p.f, y[:,j]); label="Channel $j") for j ∈ axes(y, 2)]
end

function Makie.preferred_axis_attributes(::Type{Axis}, plot::Plot, p::PSD)
  xscale = _option(plot, :xscale, :auto)
  ylims = _option(plot, :ylims, 50)
  ylims isa Real && (ylims = _dblims(pow2db.(view(p.power, :, 1)), ylims))
  xlims = _option(plot, :xlims, nothing)
  xlims === nothing && xscale == :log10 && (xlims = (p.f[findfirst(>(0), p.f)], p.f[end]))
  (xlabel="Frequency", xtickformat=_freqticks(xscale), ylabel="Power spectral density (dB/Hz)",
    xscale=_scale(xscale), limits=(xlims, ylims))
end

### time-frequency images

Makie.plottype(::Specgram) = Heatmap
Makie.plottype(::Periodograms.TFR) = Heatmap
Makie.used_attributes(::Type{<:Heatmap}, ::Specgram) = (:crange, :xlims, :ylims)
Makie.used_attributes(::Type{<:Heatmap}, ::Periodograms.TFR) = (:t0, :cscale, :crange, :xlims, :ylims)
Makie.conversion_trait(::Type{<:Heatmap}, ::Union{Specgram,Periodograms.TFR}) = TFImageConversion()
Makie.types_for_plot_arguments(::Type{<:Heatmap}, ::TFImageConversion) = TFImageArgs

function Makie.convert_arguments(::Type{<:Heatmap}, p::Specgram; crange=50, xlims=nothing,
    ylims=nothing
)
  z = pow2db.(p.power)
  cmax = ceil(maximum(z) / 5) * 5
  cmin = max(cmax - crange, floor(minimum(z) / 5) * 5)
  _tfimage(p.t, p.f, z, (cmin, cmax))
end

function Makie.convert_arguments(::Type{<:Heatmap}, tfr::Periodograms.TFR; t0=0.0, cscale=:log,
    crange=:auto, xlims=nothing, ylims=nothing
)
  z = abs.(power(tfr))
  clims = nothing
  if cscale == :log
    z = pow2db.(z)
    cmax = ceil(maximum(z) / 5) * 5
    clims = (max(cmax - (crange == :auto ? 50 : crange), floor(minimum(z) / 5) * 5), cmax)
  elseif crange != :auto
    cmax = maximum(z)
    clims = (max(cmax - crange, minimum(z)), cmax)
  end
  f = collect(Float64, freq(tfr))
  i = sortperm(f)
  _tfimage(collect(Float64, time(tfr)) .+ t0, f[i], z[i,:], clims)
end

function Makie.preferred_axis_attributes(::Type{Axis}, plot::Plot, ::Union{Specgram,Periodograms.TFR})
  (xlabel="Time", xtickformat=_timeticks, ylabel="Frequency", ytickformat=_freqticks,
    limits=_limits(plot))
end

function Makie.plot!(p::TFImagePlot)
  map!(p.attributes, [:image, :colorrange], :tfcolorrange) do img, colorrange
    colorrange === Makie.automatic && img.clims !== nothing ? Vec2f(img.clims) : colorrange
  end
  map!(img -> Resampler(MaxPooled(img.z)), p.attributes, :image, :pooled)
  heatmap!(p, p.attributes, p.x, p.y, p.pooled; colorrange=p.tfcolorrange)
  p
end

Makie.extract_colormap_recursive(p::TFImagePlot) = Makie.extract_colormap_recursive(p.plots[1])

### frequency response

Makie.used_attributes(::Type{<:Plot}, ::FreqZ) = (:xscale, :show, :unwrap, :xlims, :ylims)

Makie.convert_arguments(::Type{Plot{plot}}, r::FreqZ; kwargs...) = _freqzspec(r; kwargs...)

### plotting functions of the main package

SignalAnalysis._plot(::Val{:Makie}, args...; kwargs...) = plot(args...; kwargs...)
SignalAnalysis._plot!(::Val{:Makie}, args...; kwargs...) = plot!(args...; kwargs...)

function SignalAnalysis._plot(::Val{:Makie}, p::Specgram; kwargs...)
  fap = plot(p; kwargs...)
  Colorbar(fap.figure[1,2], fap.plot)
  fap
end

function SignalAnalysis._plot(::Val{:Makie}, r::FreqZ; kwargs...)
  plot(_freqzspec(r; kwargs...))
end

function SignalAnalysis._plot(::Val{:Makie}, place, r::FreqZ; kwargs...)
  plot(place, _freqzspec(r; kwargs...))
end

function SignalAnalysis._plot!(::Val{:Makie}, r::FreqZ; show=:both, kwargs...)
  place = show == :both ? current_figure() : current_axis()
  SignalAnalysis._plot!(Val(:Makie), place, r; show, kwargs...)
end

function SignalAnalysis._plot!(::Val{:Makie}, fig::Union{Figure,Makie.FigureAxisPlot}, r::FreqZ; show=:both, kwargs...)
  axs = filter(c -> c isa Axis, Makie.get_figure(fig).content)
  n = show == :both ? 2 : 1
  length(axs) < n && throw(ArgumentError("freqz! needs a figure with $n axes"))
  SignalAnalysis._plot!(Val(:Makie), n == 2 ? (axs[1], axs[2]) : axs[1], r; show, kwargs...)
end

function SignalAnalysis._plot!(::Val{:Makie}, axs::NTuple{2,Axis}, r::FreqZ;
    xscale=:auto, show=:both, unwrap=true, xlims=nothing, ylims=50, kwargs...
)
  show == :both || throw(ArgumentError("freqz! with two axes needs show=:both"))
  f, mag, ϕ = _freqzcurves(r, xscale, unwrap)
  lines!(axs[1], f, mag; kwargs...)
  lines!(axs[2], f, ϕ; kwargs...)
end

function SignalAnalysis._plot!(::Val{:Makie}, ax::Axis, r::FreqZ;
    xscale=:auto, show=:both, unwrap=true, xlims=nothing, ylims=50, kwargs...
)
  show ∈ (:mag, :phase) || throw(ArgumentError("freqz! with one axis needs show=:mag or show=:phase"))
  f, mag, ϕ = _freqzcurves(r, xscale, unwrap)
  lines!(ax, f, show == :mag ? mag : ϕ; kwargs...)
end

__init__() = SignalAnalysis._register_backend(:Makie)

### helpers

# value of a keyword that the plot passes on to convert_arguments
_option(plot, name, default) = get(plot.convert_kwargs[], name, default)

_limits(plot) = (_option(plot, :xlims, nothing), _option(plot, :ylims, nothing))

# tick labels for times (s) and frequencies (Hz), in units that suit the ticks in view
_timeticks(ticks) = _unitticks(ticks, _timeunit(maximum(abs, ticks; init=0.0)))
_freqticks(ticks) = _unitticks(ticks, _frequnit(maximum(abs, ticks; init=0.0)))

_logfreqticks(ticks) = map(_logfreqlabel, ticks)
_freqticks(xscale::Symbol) = xscale == :log10 ? _logfreqticks : _freqticks

function _unitticks(ticks, (scale, unit))
  Makie.get_ticklabels(Makie.automatic, round.(ticks .* scale; sigdigits=12)) .* " " .* unit
end

function _scale(xscale)
  xscale ∈ (:auto, :identity) && return identity
  xscale == :log10 && return log10
  xscale
end

_time(tr, i) = (i - 1) / tr.fs + tr.t0

# makes nodes for the trace, its limits, and the view, which follows the axis limits and size
function _track_view!(p)
  map!(identity, p.attributes, first(Makie.argument_names(typeof(p), 1)), :trace)
  map!(_tracelimits, p.attributes, p isa TraceStem ? [:trace, :offset] : [:trace], :trace_limits)
  scene = Makie.parent_scene(p)
  if !haskey(scene.compute, :axis_limits)
    map!(lims -> View(Rect2d(lims), Vec2(1000, 1000)), p.attributes, :trace_limits, :trace_view)
    return
  end
  Makie.add_axis_limits!(p)
  events = scene.events
  view = Observable(View(Rect2d(p.axis_limits[]), Vec2{Int}(widths(scene.viewport[]))))
  onany(p, p.axis_limits, scene.viewport, events.mousebutton, events.keyboardbutton) do lims, px, _, _
    v = View(Rect2d(lims), Vec2{Int}(widths(px)))
    idle = isempty(events.mousebuttonstate) && isempty(events.keyboardstate)
    (idle || length(_visible(p.trace[], v, 0)) <= MAX_LIVE_SAMPLES) && v != view[] && (view[] = v)
    nothing
  end
  Makie.add_input!(p.attributes, :trace_view, view)
end

function _tracelimits(tr, offset=nothing)
  lo, hi = _finite_extrema(tr.y)
  offset isa Real && ((lo, hi) = (min(lo, offset), max(hi, offset)))
  t1 = _time(tr, 1)
  Rect3d(t1, lo, 0, _time(tr, length(tr.y)) - t1, hi - lo, 0)
end

function _finite_extrema(y)
  lo, hi = Inf, -Inf
  for v ∈ y
    isfinite(v) || continue
    lo = min(lo, v)
    hi = max(hi, v)
  end
  lo <= hi ? (Float64(lo), Float64(hi)) : (0.0, 0.0)
end

# indices of the samples in view, and of those within margin view widths on either side
function _visible(tr, v, margin)
  n = length(tr.y)
  x1 = minimum(v.limits)[1]
  x2 = maximum(v.limits)[1]
  isfinite(x1) && isfinite(x2) && x1 < x2 || return 1:n
  Δ = margin * (x2 - x1)
  i1 = floor(Int, clamp((x1 - Δ - tr.t0) * tr.fs, 0.0, n - 1.0)) + 1
  i2 = ceil(Int, clamp((x2 + Δ - tr.t0) * tr.fs, 0.0, n - 1.0)) + 1
  i1:i2
end

# number of samples per pixel column
function _decimation(tr, v)
  w = max(1, v.size[1])
  max(1, fld(length(_visible(tr, v, 0)), w))
end

# bins of k samples each that cover the index range r, as a range of bin numbers,
#  with bin b holding the samples b*k+1 to (b+1)*k
_bins(r, k) = fld(first(r) - 1, k):fld(last(r) - 1, k)

_binsamples(b, k, n) = b*k+1:min((b+1)*k, n)

# applies f to chunks of bins and joins the points that it returns
function _reduce(f, bins, threaded)
  chunks = _chunks(bins, threaded ? Threads.nthreads() : 1)
  isempty(chunks) && return Point2d[]
  reduce(vcat, threaded ? _tmap(f, chunks) : map(f, chunks))
end

_rawpoints(tr, r) = [Point2d(_time(tr, i), tr.y[i]) for i ∈ r]

# minimum and maximum of each pixel column, in the order that they occur
function _linepoints(tr, v; threads=nothing)
  r = _visible(tr, v, 1)
  k = _decimation(tr, v)
  k < 3 && return _rawpoints(tr, r)
  n = length(tr.y)
  _reduce(_bins(r, k), _usethreads(threads, REDUCE_TIME * length(r))) do bins
    pts = Vector{Point2d}(undef, 2 * length(bins))
    for (j, b) ∈ enumerate(bins)
      is = _binsamples(b, k, n)
      imin = imax = first(is)
      for i ∈ is
        tr.y[i] < tr.y[imin] && (imin = i)
        tr.y[i] > tr.y[imax] && (imax = i)
      end
      i1, i2 = minmax(imin, imax)
      pts[2j-1] = Point2d(_time(tr, i1), tr.y[i1])
      pts[2j] = Point2d(_time(tr, i2), tr.y[i2])
    end
    pts
  end
end

# height of a pixel, and the range of pixel rows to draw, which extends one
#  view height above and below the view
function _rows(v)
  h = max(1, v.size[2])
  y1 = minimum(v.limits)[2]
  Δy = widths(v.limits)[2] / h
  isfinite(y1) && isfinite(Δy) && Δy > 0 || return (0.0, 1.0, 1:0)
  y1, Δy, -h+1:2h
end

# one point for each pixel that has a sample
function _scatterpoints(tr, v; threads=nothing)
  r = _visible(tr, v, 1)
  k = _decimation(tr, v)
  y1, Δy, rows = _rows(v)
  (k < 2 || isempty(rows)) && return _rawpoints(tr, r)
  n = length(tr.y)
  _reduce(_bins(r, k), _usethreads(threads, REDUCE_TIME * length(r))) do bins
    pts = Point2d[]
    filled = falses(length(rows))
    for b ∈ bins
      is = _binsamples(b, k, n)
      fill!(filled, false)
      for i ∈ is
        row = floor(Int, clamp((tr.y[i] - y1) / Δy, first(rows) - 1.0, last(rows) + 1.0)) + 1
        row ∈ rows && (filled[row - first(rows) + 1] = true)
      end
      t = (_time(tr, first(is)) + _time(tr, last(is))) / 2
      for j ∈ findall(filled)
        push!(pts, Point2d(t, y1 + (j + first(rows) - 1.5) * Δy))
      end
    end
    pts
  end
end

# stems from the offset to the minimum and maximum of each pixel column
function _stempoints(tr, v, offset; threads=nothing)
  y0 = offset isa Real ? Float64(offset) : 0.0
  r = _visible(tr, v, 1)
  k = _decimation(tr, v)
  n = length(tr.y)
  k < 2 && return reduce(vcat, [[Point2d(_time(tr, i), y0), Point2d(_time(tr, i), tr.y[i])] for i ∈ r]; init=Point2d[])
  _reduce(_bins(r, k), _usethreads(threads, REDUCE_TIME * length(r))) do bins
    pts = Point2d[]
    for b ∈ bins
      is = _binsamples(b, k, n)
      lo, hi = extrema(view(tr.y, is))
      t = (_time(tr, first(is)) + _time(tr, last(is))) / 2
      push!(pts, Point2d(t, min(lo, y0)), Point2d(t, max(hi, y0)))
    end
    pts
  end
end

function _trunkpoints(tr, offset)
  y0 = offset isa Real ? Float64(offset) : 0.0
  [Point2d(_time(tr, 1), y0), Point2d(_time(tr, length(tr.y)), y0)]
end

# frequencies in ascending order, and the magnitude at each
function _spectrum(X, db, wrap)
  f = wrap ? fftfreq(X) : collect(domain(X))
  y = abs.(samples(X))
  i = sortperm(f)
  y = y[i,:]
  f[i], db ? amp2db.(y) : y
end

function _tfimage(t, f, z, clims)
  EndPoints{Float32}(_edges(t)...), EndPoints{Float32}(_edges(f)...), TFImage(permutedims(Float32.(z)), clims)
end

# limits of an axis that holds cells centered on the evenly spaced values x
function _edges(x)
  Δ = length(x) > 1 ? (x[end] - x[1]) / (length(x) - 1) : 1.0
  (x[1] - Δ/2, x[end] + Δ/2)
end

# blocks of indices 1:n that fall on each of the evenly spaced positions xs, with
#  the nearest index for a position that no index falls on
function _blocks(xs, n)
  Δ = length(xs) > 1 ? (xs[end] - xs[1]) / (length(xs) - 1) : 1.0
  map(xs) do x
    i1 = ceil(Int, x - Δ/2)
    i2 = ceil(Int, x + Δ/2) - 1
    i2 < i1 && (i1 = i2 = round(Int, x))
    clamp(i1, 1, n):clamp(i2, 1, n)
  end
end

# frequencies (Hz), magnitude (dB) and phase (radians) to plot
function _freqzcurves(r, xscale, unwrap)
  i = xscale == :log10 ? (2:length(r.f)) : (1:length(r.f))
  ϕ = angle.(r.h[i])
  r.f[i], amp2db.(abs.(r.h[i])), unwrap ? DSP.unwrap(ϕ) : ϕ
end

function _freqzspec(r; xscale=:auto, show=:both, unwrap=true, xlims=nothing, ylims=50,
    axis=(;), kwargs...
)
  show ∈ (:both, :mag, :phase) || throw(ArgumentError("show should be one of :both, :mag or :phase"))
  f, mag, ϕ = _freqzcurves(r, xscale, unwrap)
  if ylims isa Real
    finitemag = filter(isfinite, mag)
    ylims = isempty(finitemag) ? (-ylims, 0) : (maximum(finitemag) - ylims, maximum(finitemag) + 3)
  end
  ylims isa Tuple || (ylims = nothing)
  common = (; xlabel="Frequency", xtickformat=_freqticks(xscale), xscale=_scale(xscale))
  panels = Makie.BlockSpec[]
  show ∈ (:both, :mag) && push!(panels, SpecApi.Axis(; common..., ylabel="Response (dB)",
    limits=(xlims, ylims), axis..., plots=[SpecApi.Lines(f, mag; kwargs...)]))
  show ∈ (:both, :phase) && push!(panels, SpecApi.Axis(; common..., ylabel="Phase (radians)",
    limits=(xlims, nothing), axis..., plots=[SpecApi.Lines(f, ϕ; kwargs...)]))
  SpecApi.GridLayout(panels; xaxislinks=panels)
end

end # module
