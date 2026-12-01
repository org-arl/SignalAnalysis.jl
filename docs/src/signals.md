# Creating & managing signals

Signals are represented by array-like data types with a series (time, frequency or space domain) per column. The `SampledSignal` data type wraps an array and carries sampling rate as metadata with it. This allows the API to be used without having to specify sampling rate at each call. However, if a user prefers to use other array-like data types, the sampling rate may be provided as a `fs` keyword argument for API calls that require sampling rate.

All code examples in this manual assume you have imported `SignalAnalysis`:
```julia
using SignalAnalysis
```
`SignalAnalysis` exports the units `ms`, `Hz`, `kHz` and `°` from `Unitful.jl`, and `𝓈` as a name for seconds, since `s` is a common variable name.

Decibel values may be written as `3dB` for a power ratio (about 1.995) or `3dBa` for an amplitude ratio (about 1.413). Both give plain numbers, and come from `DSP.jl`.

### Creating and wrapping signals

Signals wrapped in a `SampledSignal` data type may be easily created using `signal()`:
```julia
x = signal(data, fs)
```
Properties such as frame rate (sampling rate), number of channels, etc may be accessed using the [`SignalBase`](https://github.com/haberdashPI/SignalBase.jl) API. The signals can be treated as arrays, but carry sampling rate metadata with them. Most operations infer the sampling rate of their output from the input signal, and combining signals with different sampling rates throws an error. Reductions with `dims` (e.g. `sum(x; dims=2)` to combine channels) return plain arrays; use `samerateas(x, sum(x; dims=2))` to keep the sampling rate. Common `DSP.jl` functions retain the sampling rate when applied to signals, or adjust it when resampling:
```julia
# create a 1-second signal sampled at 20 kHz
y = signal(randn(20000), 20kHz)

# design a lowpass filter, and filter the signal, retaining its sampling rate
lpf = fir(127, 0, 5kHz; fs=20kHz)
y1 = filt(lpf, y)

# zero-phase filtering also retains the sampling rate
y1 = filtfilt(lpf, y)

# resampling adjusts the sampling rate, to 13333.33 Hz here
y1 = resample(y, 2//3)
```
The FFT of a signal is a spectrum, which also carries sampling rate information, as described in [Spectra](@ref).

### Indexing and evaluation

A signal is an array of samples, and also stands for a continuous function of time. Square brackets select samples that the signal holds. Parentheses give the value of the signal at any time:
```julia
# create a 1-second signal sampled at 20 kHz
x = signal(randn(20000), 20kHz)

x[5001]                     # sample 5001, which is at 250 ms
x[5001:10001]               # samples 5001 to 10001, as a signal
x[0.25:0.5𝓈]                # samples at times from 250 ms to 500 ms, the same signal
x[1:4:end]                  # every fourth sample, as a signal at 5 kHz
x(0.25)                     # value at 250 ms, same as x[5001]
x(250.03ms)                 # value between two samples
x(0.25:1e-5:0.26)           # values 0.01 ms apart, as a signal at 100 kHz
```

One principle decides what these return: the sampling rate of a signal is always true. A result is a signal only when the types of the arguments guarantee that its samples are evenly spaced in time, and its sampling rate is then set from that spacing. Otherwise the result is a plain array, which can be made a signal again with `signal()` if its sampling rate is known. A signal does not record where it came from, so time 0 of any result is its first sample.

#### Selecting samples

Indices without units are sample numbers, as for any array. The first index runs along time, and its type decides the result:

| Time index | Example | Result |
|:--|:--|:--|
| colon or unit range | `x[:]`, `x[5001:10001]` | signal at the same sampling rate |
| time range | `x[0.25:0.5𝓈]` | signal at the same sampling rate |
| range with a step | `x[1:4:end]`, `x[end:-1:1]` | signal, with the sampling rate divided by the size of the step |
| anything else | `x[5001]`, `x[[1, 5, 9]]`, `x[x .> 0]` | a sample, or a plain array of samples |

A range with a negative step gives the samples in reverse time order, like `reverse(x)`, and the sampling rate stays positive. Samples selected with a vector of indices or a mask may not be evenly spaced, so they are returned as a plain array, even if the indices happen to be evenly spaced. For a multichannel signal, later indices select channels and do not affect the sampling rate, so `x[:, 1]` is a signal, while `x[5001, :]`, the samples of all channels at one time, is a plain array. A single index into a multichannel signal runs through the channels one after another, and follows the same table. Views (`@view x[1:4:end]`) follow it too.

A time range with units selects the samples at times from the start to the end of the range, both included. No sample outside those times is selected. For example, `x[0.12:0.26ms]` holds the samples at 0.15, 0.2 and 0.25 ms, since the samples of `x` are 0.05 ms apart. If there is no sample in the range, the result is an empty signal. A time range can also be assigned to (`x[250:500ms] .= 0`).

A number without units takes the units of the other end of the range, so `x[250:500ms]` is the segment from 250 to 500 milliseconds. A time range may also be given as a tuple, `x[(250ms, 500ms)]`, in which case both ends must have units, since a tuple of plain numbers would look like indices.

A single time is not an index, so `x[2ms]` throws an error. There may be no sample at that time, and returning a nearby one would give the value at a different time without saying so. Use `x(2ms)` for the value at that time, or `x[toframe(2ms, x)]` for the nearest sample.

#### Evaluating at times

Calling the signal with a time gives its value at exactly that time, as described in [Values between samples](@ref). At a sample time this is the sample itself. The type of the argument decides the result:

| Argument | Example | Result |
|:--|:--|:--|
| a time | `x(250.03ms)` | a value |
| range of times with a step | `x(0.25:1e-5:0.26)` | signal, with a sampling rate of one over the size of the step |
| vector of times | `x([0.25, 0.2503])` | plain array of values |

A range with a negative step gives the values in reverse time order. Broadcasting, as in `x.(0.25:1e-5:0.26)`, evaluates one time at a time, and gives the same values as a plain array. A time range without a step cannot be evaluated, so `x(1:2ms)` throws an error, since the range does not say at which times values are wanted. Give the step, as in `x(1ms:0.1ms:2ms)`.

Selecting every fourth sample, or evaluating at times further apart than the samples, lowers the sampling rate without filtering. Use `resample()` to lower the sampling rate without aliasing.

#### Joining signals

Signals with the same sampling rate can be joined in time with `vcat` (or `[x; y]`), and as channels with `hcat` (or `[x y]`). Joining signals with different sampling rates throws an error, as combining them in arithmetic does. A plain array joined to a signal takes the sampling rate of the signal. The same holds for `cat`, for `reduce(vcat, ...)` and `reduce(hcat, ...)`, and for `stack` of a vector of signals.

#### Other array functions

The principle covers indexing, evaluation, joining, and the functions of this package. Other array functions treat a signal as an array, and return a result with the same sampling rate. That is right for functions that keep the samples in place, such as `map`, `cumsum` or `circshift`. A few functions move or drop samples, such as `sort`, `filter`, `permutedims`, or `repeat` with `inner`, and their results are still labeled as signals. Use `samples()` on the signal first to get a plain array from them.

### Padding signals

`padded()` pads a signal with zeros (or another `fill` value). Without an amount of padding, the signal is padded indefinitely in both directions. The result is a view with the same length and indices as the signal, but any index is valid, and indices outside the signal give the fill value. This is the simplest way to access a signal beyond its ends, e.g. in loops that access `y[i-k]`:
```julia
x = signal(randn(20000), 20kHz)
y = padded(x)               # zeros before and after x, without limit
y[-1000]                    # 0.0
y[1]                        # same as x[1]
y = padded(x; delay=10)     # x delayed by 10 samples, so y[i] == x[i-10]
```
With a given amount of padding, a signal is extended by that many samples. The result is a new signal, indexed from 1, with the padding prepended and appended. Padding on the left therefore delays the signal:
```julia
y = padded(x, (100, 200))   # 100 zeros before x and 200 zeros after it
y[101]                      # same as x[1], now at time 100/20000 = 5 ms
```
For plain arrays (rather than signals), finite padding instead gives a view that keeps the original indices, so `padded(v, 100)[-99]` is the first sample of the padding and `padded(v, 100)[1] == v[1]`.

### Values between samples

A signal may be called as a function of time, to treat it as a continuous-time signal. The time is in seconds, or given with units, and time 0 is the first sample:
```julia
x = signal(randn(20000), 20kHz)
x(0.1)                      # value at 100 ms, same as x[2001]
x(100.03ms)                 # value between two samples
x(0:1e-5:0.01)              # values 0.01 ms apart, as a signal at 100 kHz
x([0.1, 0.1003])            # values at any times, as a vector
```
Values between samples are computed by band-limited interpolation, using a Kaiser-windowed sinc kernel spanning about 37 samples. This is the same design as the default filter of `resample()`. Frequencies above about 90% of the Nyquist frequency are attenuated, so signals that are to be evaluated between samples should have little content in that band. At sample times, the samples are returned unchanged. Samples beyond the ends of the signal are taken to be zero (or the fill value of a [`padded`](@ref) signal), so values within about 18 samples outside the signal may be non-zero.

For a multichannel signal, `x(t)` returns a vector with one value per channel, and `x(t, ch)` returns the value of channel `ch`. A vector of times gives a matrix with one row per time and one column per channel, and a range of times with a step gives a multichannel signal.

Each value takes about 37 multiply-adds per channel to compute. To evaluate a whole signal on a new sampling grid, `resample()` is much faster. To delay a signal by a fractional number of samples, use [`delay`](@ref), which uses the same interpolation. A signal delayed by a time `τ` (e.g. `delay(x, 0.25ms)`) has the value `x(t - τ)` at each sample time `t`. Note that a delay given as a plain number is in samples (e.g. `delay(x, 2.5)`), while a time given to `x(t)` as a plain number is in seconds.

### API reference

```@autodocs
Modules = [SignalAnalysis]
Pages   = ["signals.jl"]
```
