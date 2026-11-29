# Threads & GPUs

```@meta
CurrentModule = SignalAnalysis
```

### Threads

Some functions use several threads when Julia is started with more than one (e.g. `julia -t auto`). Each of them takes a `threads` keyword argument:

- `threads=nothing` (default) uses threads only when the job is large enough to repay the cost of starting them, which is about 0.1 ms.
- `threads=false` keeps the computation on the calling thread, for example when the other threads are reserved for other work.
- `threads=true` uses threads whatever the size of the job.

The size at which threads start to help differs between machines, so the default may be a little early or late on yours. If it matters, time both settings and choose one.

| Function | Work shared between threads |
|:---|:---|
| [`beamform`](@ref) (time domain) | steering directions |
| [`mfilter`](@ref), [`findsignal`](@ref) | channels, and blocks of a long channel |
| [`pll`](@ref), [`upconvert`](@ref), [`downconvert`](@ref), [`analytic`](@ref), [`demon`](@ref), [`goertzel`](@ref), `filt`, `filtfilt`, `resample` | channels |
| [`delay`](@ref) by a fraction of a sample | samples |
| [`tfd`](@ref) with [`Wigner`](@ref) | time instants |
| `x(t)` for a signal `x` and a vector of times `t` | times |
| `X(f)` for a spectrum `X` and a vector of frequencies `f` | frequencies |

On a machine with 16 threads, large jobs run 4 to 10 times faster than on one thread. The output does not depend on the use of threads, except for `mfilter` and `findsignal`, where it may differ in the last few digits.

Only `mfilter`, `findsignal`, `delay`, the `Wigner` distribution and the evaluation of signals and spectra split a single channel between threads.

### Single precision

Precision follows the input: a `Float32` signal gives a `Float32` result. Filters and generated signals take the element type as an optional first argument, as in `fir(Float32, 127, 0, 5kHz; fs=20kHz)` or `chirp(Float32, 1kHz, 5kHz, 1𝓈, 20kHz)`. A `Float64` filter applied to a `Float32` signal gives a `Float64` result.

### GPU arrays

A signal may wrap a GPU array. The package has been tested with [`Metal.jl`](https://github.com/JuliaGPU/Metal.jl) on Apple silicon:
```julia
using SignalAnalysis, Metal

x = signal(mtl(randn(Float32, 1_000_000, 8)), 48kHz)    # signal on the GPU
r = chirp(Float32, 5kHz, 10kHz, 100ms, 48kHz)
y = mfilter(r, x)                                       # computed on the GPU, stays on the GPU
z = Array(samples(y))                                   # copy of the result on the CPU
```
Signal samples stay where they are: a function given a GPU signal computes on the GPU and returns a GPU signal, or says that it cannot. The samples are never moved between the CPU and the GPU automatically. Arrays that a function generates or is given alongside the signal are copied to the GPU where needed: the carrier for `upconvert` and `downconvert`, the frequency weights for `analytic`, and a reference signal or filter coefficients given as ordinary arrays. Metal supports only single precision, so signals, filters and reference signals must be `Float32` or `ComplexF32`.

GPU support is partial. The supported functions fall into two groups.

| Group | Functions |
|:---|:---|
| Computed on the GPU | arithmetic and broadcasting on signals, `fft`, `ifft`, `rfft`, `irfft`, `fftshift`, `circconv`, `circcorr`, `dzt`, `idzt`, `energy`, `analytic`, `mfilter`, `filt` with FIR coefficients, `upconvert` and `downconvert` with `sps=1` |
| Not written for GPU arrays, but working on Metal | `resample`, `upconvert` and `downconvert` with `sps>1`, `findsignal` with `finetune=0`, narrowband `beamform`, `meantime`, `rmsduration`, `meanfrequency`, `rmsbandwidth`, `goertzel`, `pll`, `delay`, `removedc`, `filt` with IIR coefficients, `filtfilt`, `peaks`, `whiten`, `tfd`, `x(t)`, `X(f)` |

Functions in the second group work because a Metal array shares its memory with the CPU, so ordinary code can read and write its elements. They are no faster than with an ordinary array, some return an ordinary array, and they are likely to fail or to be very slow on a GPU that does not share its memory with the CPU. Functions not listed in these two groups are not supported for GPU arrays. They fail with whatever error the underlying code gives, which may not mention the GPU. Examples are time-domain `beamform`, `findsignal` with fine-tuning, `demon`, `decompose`, `istft`, and `vcat` and `hcat` of signals. `ifrequency` throws an error that says so, since it would otherwise return wrong values. For any of these, copy the data to the CPU first, with `signal(Array(samples(x)), framerate(x))`.

The GPU pays off for long or multichannel signals. The times below are for single-precision signals on an Apple M4 Max, with the CPU using 16 threads. The reference signal and the FIR filter have 1,000 samples.

| Job | CPU | GPU |
|:---|---:|---:|
| `analytic`, 4 million samples × 1 channel | 42 ms | 4 ms |
| `analytic`, 1 million samples × 8 channels | 14 ms | 9 ms |
| `mfilter`, 4 million samples × 1 channel | 3 ms | 5 ms |
| `mfilter`, 1 million samples × 8 channels | 9 ms | 5 ms |
| `mfilter`, 1 million samples × 32 channels | 48 ms | 21 ms |
| `filt`, 4 million samples × 1 channel | 10 ms | 5 ms |
| `filt`, 1 million samples × 8 channels | 4 ms | 5 ms |

For signals of 100,000 samples or fewer, the CPU is as fast or faster. No transfer between the CPU and the GPU is needed on Apple silicon, since they share memory. `mtl(x)` and `Array(y)` make a copy, which takes 2 ms and 0.7 ms for 32 MB of data. `unsafe_wrap(MtlArray, x)` and `unsafe_wrap(Array, y)` instead give a GPU or CPU array on the same memory, at no cost. The original array must then be kept alive for as long as the wrapper is in use.

Other GPU array types, such as those of `CUDA.jl`, take the same code paths, but have not been tested. Only the first group is written to work on any GPU.
