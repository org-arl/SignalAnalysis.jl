# Plot recipes

Signals, spectra and time-frequency representations can be plotted with either [`Plots.jl`](https://github.com/JuliaPlots/Plots.jl) or [`Makie.jl`](https://github.com/MakieOrg/Makie.jl). Plotting is enabled by loading one of them:
```julia
using Plots          # or
using CairoMakie     # or any other Makie backend
```

Time is always plotted in seconds and frequency in Hz, with both plotting packages. So `xlims=(0, 0.5)` on a time axis means the first half second, and plots added to the same axis line up. The tick labels show the unit, and are in milliseconds or kHz when that suits the plot.

## Plots

We provide a plot recipe to display signals:
```julia
plot(data::SampledSignal; t0=0.0, downsample=:auto, pooling=:auto, kwargs...)
```
**Optional arguments**:
- `t0=0.0`: start time (for labeling only)
- `downsample=:auto`: downsampling factor (integer or `:auto`)
- `pooling=:auto`: pooling mode (`:auto`, `:min`, `:max`, `:mean`, `:minmax`, `nothing` or function)
- `seriestype=:line`: series type, e.g. `:line`, `:stem` or `:scatter`

If the signal is too long, it is automatically downsampled in a perceptually meaningful way. The downsampling can be controlled using the `downsample` and `pooling` keywords. By default, line plots use `:minmax` pooling, and other series types use no pooling.

A signal is plotted as a line by default. Stem and scatter plots show the individual samples:
```julia
plot(x; seriestype=:stem)
scatter(x)
```
Stem plots have circle markers by default, and `marker=:none` removes them.

Spectra (see [Spectra](@ref)) are plotted as magnitude (in dB) against frequency:
```julia
plot(X::SampledSpectrum; db=true, wrap=true, kwargs...)
```
**Optional arguments**:
- `db=true`: plot magnitude in dB, or linear magnitude if `false`
- `wrap=true`: show frequencies wrapped to `[-fs/2, fs/2)`, or unwrapped (`0` to `fs`) if `false`
- `ylims=50`: a number gives the dB range below the maximum; limits may also be given as usual

For spectra, power spectral densities and filter frequency responses, a single number for `ylims` gives the dB range of the plot below its maximum, while a tuple gives the limits as usual.

Time-frequency representations (see [Time-frequency analysis](@ref)) are plotted as an image:
```julia
plot(data::TFR; t0=0.0, cscale=:log, crange=:auto, kwargs...)
```

## Makie

Signals are plotted with the usual `Makie` functions:
```julia
lines(x)                 # or plot(x)
scatter(x)
stem(x)
lines!(ax, x)            # add to an existing axis
lines(x; t0=5.0)         # start time (for labeling only)
```
Axis limits may be given as tuples with the `xlims` and `ylims` keywords, as in `lines(x; xlims=(0, 2), ylims=(-1, 1))`. This works for all the plots on this page, when the plot makes its own axis. When adding to an axis that already exists, as with `lines!`, the limits are not changed.

The unit of the tick labels follows the part of the plot in view, so it may change on zooming in. A multichannel signal gives one plot per channel, and the magnitude of a complex signal is plotted.

Only the samples in view are drawn, at the resolution of the plot, so a signal with hundreds of millions of samples can be plotted, zoomed and panned. The plot is redrawn from the samples when the axis limits or the size of the plot change:
- `lines` and `plot` draw the minimum and the maximum of the samples that fall on each pixel column, and draw each sample once there are fewer than three samples per pixel column.
- `scatter` draws one marker for each pixel that has a sample, and draws each sample once there are fewer than two samples per pixel column.
- `stem` draws a stem to the minimum and the maximum of the samples that fall on each pixel column, with markers as for `scatter`.

With a static backend such as `CairoMakie`, the signal is reduced once, for the size of the figure.

Spectra and time-frequency representations are plotted with `plot`, with the same optional arguments as for `Plots`:
```julia
plot(X::SampledSpectrum; db=true, wrap=true, ylims=50, kwargs...)
plot(data::TFR; t0=0.0, cscale=:log, crange=:auto, kwargs...)
```
The image of a time-frequency representation shows the maximum over the cells that fall on each pixel, and is redrawn when zoomed or panned.

## Signal processing plots

We also provide convenience functions for common signal processing plots. They work with both `Plots` and `Makie`:
```@docs
psd
psd!
specgram
specgram!
freqz
freqz!
```

## Plotting package

When only one of `Plots` and `Makie` is loaded, it is used for [`psd`](@ref), [`specgram`](@ref) and [`freqz`](@ref). When both are loaded, the one loaded last is used, until another is selected:
```@docs
SignalAnalysis.backend!
```
The `backend` keyword selects the plotting package for a single call:
```julia
psd(x; backend=:Makie)
```

## Plot data

With `backend=:data`, the functions return what they would plot, and no plotting package is needed:
```julia
p = psd(x; backend=:data)
p.f                       # frequencies (Hz)
p.power                   # power per Hz, one column per channel
```
The returned data can be plotted later with `plot(p)`, with either plotting package.
```@docs
SignalAnalysis.PSD
SignalAnalysis.Specgram
SignalAnalysis.FreqZ
```
