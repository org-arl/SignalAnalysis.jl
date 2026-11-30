module PlotsExt

using SignalAnalysis
using SignalAnalysis: SampledSignal, SampledSpectrum, PSD, Specgram, FreqZ
using SignalAnalysis: _dblims, _timeunit, _frequnit, _unitlabel, _logfreqlabel
using Plots
using DSP.Periodograms

"""
    plot(data::SampledSignal; kwargs...)

Plots timeseries from a sample buffer.

# Optional keyword arguments
- `t0=0.0`: start time
- `downsample=:auto`: downsampling factor (integer)
- `pooling=:auto`: pooling mode (`:min`, `:max`, `:mean`, `:minmax`, `nothing` or function)
- `seriestype=:line`: series type, e.g. `:line`, `:stem` or `:scatter`
- other `kwargs` are passed on to `plot`

Long signals are downsampled for display. By default, line plots use `:minmax`
pooling and other series types use no pooling. Stem plots have circle markers
by default, and `marker=:none` removes them.
"""
@recipe function plot(s::SampledSignal; t0=0.0, downsample=:auto, pooling=:auto)
  ticks --> :native
  seriestype = get(plotattributes, :seriestype, :line)
  pooling == :auto && seriestype ∉ (:line, :path) && (pooling = nothing)
  legend --> ndims(s) > 1 && size(s, 2) > 1
  s1 = samples(s)
  eltype(s1) <: Complex && (s1 = abs.(s1))
  t = domain(s) .+ t0
  xguide --> "Time"
  xformatter --> _timeformatter(t)
  n = size(s1, 1)
  if downsample == :auto
    downsample = n >= 10000 ? ceil(Int, n/5000) : 1
    #downsample > 1 && @warn "Downsampling by $downsample"
  end
  if downsample !== nothing && downsample != 1
    if pooling === nothing || (pooling == :auto && isanalytic(s))
      phase = floor(Int, downsample/2)
      s1 = s1[1+phase:downsample:end,:]
      t = t[1+phase:downsample:end]
    else
      if pooling == :minmax || pooling == :auto
        pooling = _orderedextrema
      elseif pooling == :min
        pooling = minimum
      elseif pooling == :max
        pooling = maximum
      elseif pooling == :mean
        pooling = mean
      end
      if ndims(s) == 1
        s1 = collect(Iterators.flatten(pooling.(Periodograms.arraysplit(s1, downsample, 0))))
        m = fld(n, downsample)
        rep, rem = fldmod(size(s1, 1), m)
        rem == 0 || throw(ArgumentError("Pooling function must sample the signal evenly"))
        t = t[1:downsample:end]
        rep > 1 && (t = repeat(t, inner=rep))
      else
        y = collect(Iterators.flatten(pooling.(Periodograms.arraysplit(s1[:,1], downsample, 0))))
        if size(s1, 2) > 1
          y1 = zeros(length(y), size(s1, 2))
          y1[:,1] .= y
          y = y1
        end
        for j in 2:size(s1, 2)
          y[:,j] .= collect(Iterators.flatten(pooling.(Periodograms.arraysplit(s1[:,j], downsample, 0))))
        end
        s1 = y
        m = fld(n, downsample)
        rep, rem = fldmod(size(s1, 1), m)
        rem == 0 || throw(ArgumentError("Pooling function must sample the signal evenly"))
        t = t[1:downsample:end]
        rep > 1 && (t = repeat(t, inner=rep))
      end
    end
  end
  @series begin
    seriestype --> :line
    seriestype == :sticks && (markershape --> :circle)
    t[1:size(s1,1)], s1
  end
end

"""
    plot(X::SampledSpectrum; kwargs...)

Plots the magnitude of a spectrum against frequency.

# Optional keyword arguments
- `db=true`: plot magnitude in dB, or linear magnitude if `false`
- `wrap=true`: show frequencies wrapped to `[-fs/2, fs/2)` (see `fftfreq`), or
  unwrapped (see `domain`) if `false`
- `ylims=50`: a number gives the y-scale dB range below the maximum; limits
  may also be given as usual
- other `kwargs` are passed on to `plot`
"""
@recipe function plot(X::SampledSpectrum; db=true, wrap=true)
  ticks --> :native
  legend --> ndims(X) > 1 && size(X, 2) > 1
  f = wrap ? fftfreq(X) : collect(domain(X))
  y = abs.(samples(X))
  if issorted(f)
    i = axes(y, 1)
  else
    i = sortperm(f)
    f = f[i]
  end
  y = y[i, :]
  ndims(X) == 1 && (y = vec(y))
  xguide --> "Frequency"
  xformatter --> _freqformatter(f)
  r = get(plotattributes, :ylims, 50)
  if db
    y = amp2db.(y)
    yguide --> "Magnitude (dB)"
    r isa Real && (ylims := _dblims(y, r))
  else
    r isa Real && haskey(plotattributes, :ylims) &&
      throw(ArgumentError("ylims given as a dB range needs db=true"))
    yguide --> "Magnitude"
  end
  @series begin
    seriestype --> :line
    f, y
  end
end

"""
    plot(data::TFR; kwargs...)

Displays time frequency representation.

# Optional keyword arguments
- `t0=0.0`: start time
- `cscale=:log`: color scale type (`:log`, `:linear`)
- `crange=:auto`: color scale dynamic range (`:auto`, number)
- other `kwargs` are passed on to `plot`
"""
@recipe function plot(tfr::Periodograms.TFR; t0=0.0, cscale=:log, crange=:auto)
  ticks --> :native
  t = time(tfr) .+ t0
  f = freq(tfr)
  z = power(tfr)
  xguide --> "Time"
  xformatter --> _timeformatter(t)
  yguide --> "Frequency"
  yformatter --> _freqformatter(f)
  z = abs.(z)
  if cscale == :log
    z = pow2db.(z)
    cmax = ceil(maximum(z)/5)*5
    crange == :auto && (crange = 50)
    cmin = max(cmax-crange, floor(minimum(z)/5)*5)
    clims --> (cmin, cmax)
  elseif crange != :auto
    cmax = maximum(z)
    cmin = max(cmax-crange, minimum(z))
    clims --> (cmin, cmax)
  end
  @series begin
    seriestype := :heatmap
    t, f, z
  end
end


@recipe function plot(p::PSD; xscale=:auto)
  ticks --> :native
  legend --> size(p.power, 2) > 1
  yguide --> "Power spectral density (dB/Hz)"
  r = get(plotattributes, :ylims, 50)
  f = p.f
  xscale == :auto && (xscale := :identity)
  xguide --> "Frequency"
  xformatter --> _freqformatter(f, xscale)
  xscale == :log10 && (xlims --> (f[findfirst(>(0), f)], f[end]))
  y = pow2db.(p.power)
  r isa Real && (ylims := _dblims(y[:,1], r))
  for j ∈ axes(y, 2)
    @series begin
      seriestype := :line
      f, y[:,j]
    end
  end
end

@recipe function plot(p::Specgram; crange=50, downsample=:auto, pooling=:mean)
  ticks --> :native
  t = p.t
  f = p.f
  z = p.power
  if downsample == :auto
    downsample = length(t) > 10000 ? ceil(Int, length(t)/5000) : 1
  end
  if downsample !== nothing && downsample != 1
    if pooling === nothing
      phase = floor(Int, downsample/2)
      t = t[1+phase:downsample:end]
      z = z[:,1+phase:downsample:end]
    else
      if pooling == :min
        pooling = minimum
      elseif pooling == :max
        pooling = maximum
      elseif pooling == :mean
        pooling = mean
      end
      y1 = collect(Iterators.flatten(pooling.(Periodograms.arraysplit(z[1,:], downsample, 0))))
      y = zeros(size(z,1), length(y1))
      y[1,:] .= y1
      for j in 2:size(z,1)
        y[j,:] .= collect(Iterators.flatten(pooling.(Periodograms.arraysplit(z[j,:], downsample, 0))))
      end
      z = y
      t = t[1:downsample:end][1:size(z,2)]
    end
  end
  xguide --> "Time"
  xformatter --> _timeformatter(t)
  yguide --> "Frequency"
  yformatter --> _freqformatter(f)
  z = pow2db.(z)
  cmax = ceil(maximum(z)/5)*5
  cmin = max(cmax-crange, floor(minimum(z)/5)*5)
  clims --> (cmin, cmax)
  @series begin
    seriestype := :heatmap
    t, f, z
  end
end

@recipe function plot(p::FreqZ; xscale=:auto, show=:both, unwrap=true)
  show ∈ (:both, :mag, :phase) || throw(ArgumentError("show should be one of :both, :mag or :phase"))
  f = p.f
  z = p.h
  xscale == :auto && (xscale := :identity)
  formatter = _freqformatter(f, xscale)
  if xscale == :log10
    f = f[2:end]
    z = z[2:end]
  end
  show == :both && (layout := @layout [mag; phase])
  r = get(plotattributes, :ylims, 50)
  if show ∈ (:both, :mag)
    mag = amp2db.(abs.(z))
    @series begin
      seriestype := :line
      subplot := 1
      xguide --> "Frequency"
      xformatter --> formatter
      yguide --> "Response (dB)"
      legend --> false
      if r isa Real
        finitemag = filter(isfinite, mag)
        if isempty(finitemag)
          ylims := (-r, 0)
        else
          maxdb = maximum(finitemag)
          ylims := (maxdb - r, maxdb + 3)
        end
      end
      f, mag
    end
  end
  if show ∈ (:both, :phase)
    ϕ = angle.(z)
    @series begin
      seriestype := :line
      subplot := show == :both ? 2 : 1
      r isa Real && (ylims := :auto)
      xguide --> "Frequency"
      xformatter --> formatter
      yguide --> "Phase (radians)"
      legend --> false
      f, unwrap ? DSP.unwrap(ϕ) : ϕ
    end
  end
end

SignalAnalysis._plot(::Val{:Plots}, args...; kwargs...) = plot(args...; kwargs...)
SignalAnalysis._plot!(::Val{:Plots}, args...; kwargs...) = plot!(args...; kwargs...)

__init__() = SignalAnalysis._register_backend(:Plots)

### helpers

# functions that label a tick at a time (s) or a frequency (Hz), in a unit that suits the data
_timeformatter(t) = (unit = _timeunit(maximum(abs, t)); x -> _unitlabel(x, unit))

function _freqformatter(f, xscale=:identity)
  xscale == :log10 && return _logfreqlabel
  unit = _frequnit(maximum(abs, f))
  x -> _unitlabel(x, unit)
end

_orderedextrema(x) = argmin(x) < argmax(x) ? (minimum(x), maximum(x)) : (maximum(x), minimum(x))

end # module
