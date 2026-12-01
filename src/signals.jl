using MetaArrays: MetaArray
using Base.Iterators: partition
using PaddedViews: PaddedView

export signal, analytic, isanalytic, samples
export padded, toframe, domain
export partition, samerateas

struct SamplingInfo
  fs::Float64
end

Base.keys(x::SamplingInfo) = fieldnames(typeof(x))

const SampledSignal = MetaArray{<:Any,SamplingInfo,T} where T
const SampledSignalVector = MetaArray{<:AbstractVector,SamplingInfo,T} where T
const SampledSignalMatrix = MetaArray{<:AbstractMatrix,SamplingInfo,T} where T

const TimeLike = Union{Real,Units.Unitful.Time}

# same design rule as the default filter of DSP.resample
const SINC_LENGTH, SINC_α = kaiserord(0.2, 60)
const SINC_HALFWIDTH = (SINC_LENGTH - 1) / 2
const SINC_OFFSETS = -floor(Int, SINC_HALFWIDTH):floor(Int, SINC_HALFWIDTH)+1
const SINC_NTAPS = length(SINC_OFFSETS)

# The methods on `AbstractArray` are deliberate type piracy on SignalBase, which
#  this package treats as its own API. They let any array be used as a signal,
#  with one channel per column and a sampling rate of 1.
SignalBase.nframes(x::AbstractArray) = size(x, 1)
SignalBase.framerate(x::SampledSignal) = x.fs
SignalBase.framerate(x::AbstractArray) = 1.0
SignalBase.nchannels(x::AbstractArray) = size(x, 2)
SignalBase.sampletype(x::AbstractArray) = eltype(x)

Base.show(io::IO, mime::MIME"text/plain", s::SampledSignal) = _show(io, mime, s)
Base.show(io::IO, mime::MIME"text/plain", s::MetaArray{<:AbstractRange,SamplingInfo}) = _show(io, mime, s)

function _show(io, mime, s::SampledSignal)
  print(io, "SampledSignal @ ", framerate(s), " Hz, ")
  show(io, mime, samples(s))
end

"""
$(SIGNATURES)
Returns the domain of the signal.
"""
domain(x) = (0:nframes(x)-1) ./ framerate(x)

"""
    time(i, x::SampledSignal)

Gets the time of the `i`th sample in the signal. The index `i` can be a range
or an array of indices.
"""
Base.time(i::Real, x::SampledSignal) = (i - 1) / framerate(x)
Base.time(i::AbstractArray{<:Real}, x::SampledSignal) = (i .- 1) ./ framerate(x)

"""
    (s::SampledSignal)(t; threads=nothing)
    (s::SampledSignal)(t, ch; threads=nothing)

Evaluate signal `s` at time `t`, treating it as a continuous-time signal. The
time `t` is in seconds, or may be given with time units (e.g. `1.5ms`). Time 0
is the first sample, as in [`domain`](@ref).

Values between samples are computed by band-limited interpolation with a
Kaiser-windowed sinc kernel (60 dB stopband attenuation, spanning about 37
samples). This is the same design as the default filter of `resample`.
Frequencies above about 90% of the Nyquist frequency are attenuated. At sample
times, the samples are returned unchanged.

Samples outside the signal are read from the signal itself: zero for most
signals, or the fill value for [`padded`](@ref) signals. The result may
therefore be non-zero slightly before the start or after the end of the signal.
A `NaN` time gives `NaN`, and an infinite time gives the value far outside the
signal.

For a single-channel signal, `s(t)` returns a single value. For a multichannel
signal, it returns a vector with one value per channel, and `s(t, ch)` returns
the value of channel `ch`. If `t` is a vector of times, the result is a vector
(for a single-channel signal, or when `ch` is given), or a matrix with one row
per time and one column per channel. If `t` is a range of times with a step
(e.g. `0:0.1ms:10ms`), the times are evenly spaced, so the result is a signal,
with a sampling rate of one over the size of the step. A negative step gives
the values in reverse time order. By default, a vector of times is
evaluated on several threads when it is long enough to benefit. Set
`threads=false` to stay on the calling thread, or `threads=true` to use threads
whatever the number of times.

Time ranges such as `1ms:2ms` are for slicing signals (`s[1ms:2ms]`), and are
not accepted here. A slice starts at the first sample at or after its start
time, so `s[1ms:2ms](0)` may differ slightly from `s(1ms)`.

# Examples:
```julia-repl
julia> x = signal([1.0, 2.0, 3.0, 2.0, 1.0], 10.0);

julia> x(0.1)
2.0

julia> x(150ms)
2.672655563713871

julia> x(0:0.05:0.2)
SampledSignal @ 20.0 Hz, 5-element Vector{Float64}:
 1.0
 1.4403636640005664
 2.0
 2.672655563713871
 3.0

julia> y = signal([1.0 4.0; 2.0 5.0; 3.0 6.0], 10.0);

julia> y(0.1)
2-element Vector{Float64}:
 2.0
 5.0

julia> y(0.1, 2)
5.0
```
"""
(s::SampledSignal)(t::TimeLike) = _sincinterp(getfield(s, :data), _fractionalindex(t, s))

function (s::SampledSignal)(t::TimeLike, ch::Integer)
  data = getfield(s, :data)
  Base.checkindex(Bool, axes(data, 2), ch) || throw(BoundsError(s, (t, ch)))
  _sincinterp(data, _fractionalindex(t, s), ch)
end

function (s::SampledSignal)(t::AbstractVector; threads=nothing)
  _sincinterp(getfield(s, :data), s, t, threads)
end

function (s::SampledSignal)(t::AbstractVector, ch::Integer; threads=nothing)
  data = getfield(s, :data)
  Base.checkindex(Bool, axes(data, 2), ch) || throw(BoundsError(s, (t, ch)))
  _sincinterp(data, s, t, ch, threads)
end

function (s::SampledSignal)(t::AbstractRange; threads=nothing)
  fs = _rangerate(t)
  signal(_sincinterp(getfield(s, :data), s, t, threads), fs)
end

function (s::SampledSignal)(t::AbstractRange, ch::Integer; threads=nothing)
  fs = _rangerate(t)
  data = getfield(s, :data)
  Base.checkindex(Bool, axes(data, 2), ch) || throw(BoundsError(s, (t, ch)))
  signal(_sincinterp(data, s, t, ch, threads), fs)
end

"""
$(TYPEDSIGNATURES)
Creates a signal with frame rate `fs`.
"""
signal(x::AbstractArray, fs) = MetaArray(SamplingInfo(inHz(fs)), x)
signal(x::Base.Iterators.Flatten, fs) = signal(collect(x), fs)

"""
$(TYPEDSIGNATURES)
Creates a signal with frame rate `fs`. If the original signal's frame rate is
the same as `fs`, this method simply returns the original signal. Otherwise, it
creates a new signal with the specified frame rate and data from the original
signal. Do note that this method does not resample the signal.
"""
signal(x::SampledSignal, fs) = fs == framerate(x) ? x : signal(samples(x), fs)

"""
$(TYPEDSIGNATURES)
Loads a signal from a WAV file.
"""
function signal(filename::AbstractString; start=1, nsamples=missing)
  ext = Base.get_extension(@__MODULE__, :WAVExt)
  ext === nothing && error("Loading signals from WAV files requires the WAV package to be loaded; run `using WAV` first")
  ext._loadsignal(filename; start, nsamples)
end

"""
$(TYPEDSIGNATURES)
Creates an empty signal of length `n` samples, and frame rate `fs`.
"""
signal(n::Integer, fs) = signal(Array{Float64}(undef, n), fs)

"""
$(TYPEDSIGNATURES)
Creates an empty signal of length `n` samples, `ch` channels, and frame rate `fs`.
"""
signal(n::Integer, ch::Integer, fs) = signal(Array{Float64}(undef, n, ch), fs)

"""
$(TYPEDSIGNATURES)
Creates an empty signal of type `T`, length `n` samples, and frame rate `fs`.
"""
signal(T::Type, n::Integer, fs) = signal(Array{T}(undef, n), fs)

"""
$(TYPEDSIGNATURES)
Creates an empty signal of type `T`, length `n` samples, `ch` channels, and frame rate `fs`.
"""
signal(T::Type, n::Integer, ch::Integer, fs) = signal(Array{T}(undef, n, ch), fs)

"""
$(TYPEDSIGNATURES)
Creates a curried function that takes in an array and creates a signal with sampling rate `fs`.
"""
signal(fs) = x -> signal(x, fs)

"""
$(TYPEDSIGNATURES)
Creates a signal by sampling function `f` at frame rate `fs`, from time `t0` up
to, but not including, time `t1`. Function `f` is called with time in seconds.
The time axis of the resulting signal starts at 0.

# Examples:
```julia-repl
julia> x = signal(t -> sin(2π * 100 * t), 1𝓈, 2𝓈, 8kHz)
julia> x = signal(sinpi, 0, 2, 100)
```
"""
function signal(f::Function, t0, t1, fs)
  t = (inseconds(t0):1/inHz(fs):inseconds(t1))[1:end-1]
  signal(f.(t), fs)
end

"""
$(TYPEDSIGNATURES)
Creates a signal by sampling function `f` at frame rate `fs`, from time 0 up
to, but not including, time `T`. Function `f` is called with time in seconds.

# Examples:
```julia-repl
julia> x = signal(t -> sin(2π * 100 * t), 500ms, 8kHz)
```
"""
signal(f::Function, T, fs) = signal(f, 0, T, fs)

"""
$(SIGNATURES)
Converts a signal to analytic representation. The conversion preserves energy,
i.e., to convert back to a real signal while conserving energy, multiply by √2.

For a multichannel signal, the channels are by default processed on several
threads when the job is large enough to benefit. Set `threads=false` to stay on
the calling thread, or `threads=true` to use threads whatever the size of the job.
"""
analytic(s::SampledSignal; threads=nothing) = isanalytic(s) ? s : signal(_analytic(s, threads), framerate(s))
analytic(s; threads=nothing) = isanalytic(s) ? s : _analytic(s, threads)

"""
$(SIGNATURES)
Checks if a signal is analytic.
"""
isanalytic(s) = eltype(s) <: Complex

"""
$(SIGNATURES)
Gets the underlying samples in the signal.
"""
samples(s::SampledSignal) = samples(getfield(s, :data))
samples(s::PaddedView) = collect(s)
samples(s) = s

const PaddedIndex = Union{Integer,AbstractRange{Int},Vector{Int}}

struct InfinitePaddedView{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
  data::A
  fill::T
  delay::Int
end

Base.size(p::InfinitePaddedView) = size(p.data)
Base.axes(p::InfinitePaddedView) = axes(p.data)

Base.checkbounds(::Type{Bool}, p::InfinitePaddedView, i::PaddedIndex, j::PaddedIndex...) =
  Base.checkbounds_indices(Bool, Base.tail(axes(p.data)), j)

function Base.getindex(p::InfinitePaddedView{T,1}, i::Int) where T
  k = i - p.delay
  checkbounds(Bool, p.data, k) ? p.data[k] : p.fill
end

function Base.getindex(p::InfinitePaddedView{T,2}, i::Int, j::Int) where T
  Base.checkindex(Bool, axes(p.data, 2), j) || throw(BoundsError(p, (i, j)))
  k = i - p.delay
  checkbounds(Bool, p.data, k, j) ? p.data[k, j] : p.fill
end

samples(p::InfinitePaddedView) = collect(p)

"""
    padded(s, padding; delay=0, fill=0)
    padded(s; delay=0, fill=0)

Pads a signal with `fill`, with optional delay/advance. A positive `delay` shifts
the signal later, so that `padded(s; delay=k)[i] == s[i - k]`.

Without `padding`, the signal is padded indefinitely in both directions. The result
is a view with the same indices and length as `s`, but any index is valid. This is
the simplest way to access a signal beyond its ends, e.g. `y[i-k]` in a loop.

With `padding` (a number, or a tuple of left and right amounts), the signal is
extended by that many samples:
- For an array, the result is a view that keeps the original indexing, so its
  indices start at `1 - left`.
- For a `SampledSignal`, the result is a new signal indexed from 1, with the
  padding prepended and appended. Padding on the left therefore delays the
  signal: its first sample moves to index `left + 1`, at time `left / fs`.
"""
function padded(s::AbstractVector{T}, padding; delay=0, fill=zero(T)) where {T}
  if length(padding) == 1
    left = padding
    right = padding
  else
    left = padding[1]
    right = padding[2]
  end
  PaddedView(fill, s, (firstindex(s,1)-left:lastindex(s,1)+right,), (firstindex(s,1)+delay:delay+lastindex(s,1),))
end

function padded(s::AbstractMatrix{T}, padding; delay=0, fill=zero(T)) where {T}
  if length(padding) == 1
    left = padding
    right = padding
  else
    left = padding[1]
    right = padding[2]
  end
  channelindices = firstindex(s,2):lastindex(s,2)
  PaddedView(fill, s, (firstindex(s,1)-left:lastindex(s,1)+right,channelindices), (firstindex(s,1)+delay:delay+lastindex(s,1),channelindices))
end

padded(s::AbstractVecOrMat{T}; delay=0, fill=zero(T)) where {T} = InfinitePaddedView(s, convert(T, fill), Int(delay))

padded(s::SampledSignal{T}, padding; delay=0, fill=zero(T)) where T =
  samerateas(s, padded(samples(s), padding; delay=delay, fill=fill))

padded(s::SampledSignal{T}; delay=0, fill=zero(T)) where T =
  MetaArray(getfield(s, :meta), padded(getfield(s, :data); delay=delay, fill=fill))

"""
    partition(x::SampledSignal, n; step=n, flush=true)

Iterates over the signal `x`, `n` samples at a time, with a step size of `step`. If `flush` is
enabled, the last partition may be smaller than `n` samples.

When applied to a multichannel signal `x`, each partition contains samples from all channels.

# Examples:
```julia-repl
julia> x = signal(collect(1:10), 1.0);
julia> collect(partition(x, 5))
2-element Array{SubArray{Int64,1,Array{Int64,1},Tuple{UnitRange{Int64}},true},1}:
 [1, 2, 3, 4, 5]
 [6, 7, 8, 9, 10]

julia> collect(partition(x, 5; step=2))
5-element Array{SubArray{Int64,1,Array{Int64,1},Tuple{UnitRange{Int64}},true},1}:
 [1, 2, 3, 4, 5]
 [3, 4, 5, 6, 7]
 [5, 6, 7, 8, 9]
 [7, 8, 9, 10]
 [9, 10]

julia> collect(partition(x, 5; step=2, flush=false))
3-element Array{SubArray{Int64,1,Array{Int64,1},Tuple{UnitRange{Int64}},true},1}:
 [1, 2, 3, 4, 5]
 [3, 4, 5, 6, 7]
 [5, 6, 7, 8, 9]

julia> x = signal(hcat(collect(1:10), collect(11:20)), 1.0);
julia> collect(partition(x, 5))[1]
5×2 view(::Array{Int64,2}, 1:5, :) with eltype Int64:
 1  11
 2  12
 3  13
 4  14
 5  15
```
"""
function Base.Iterators.partition(s::SampledSignal, n::Integer; step::Integer=n, flush::Bool=true)
  n < 1 && throw(ArgumentError("cannot create partitions of length $n"))
  step < 1 && throw(ArgumentError("cannot create partitions with step size $step"))
  SignalPartitionIterator{typeof(s)}(s, Int(n), Int(step), flush)
end

struct SignalPartitionIterator{T <: AbstractArray}
  c::T
  n::Int
  step::Int
  flush::Bool
end

Base.IteratorEltype(::Type{SignalPartitionIterator}) = Base.HasEltype()
Base.IteratorSize(::Type{SignalPartitionIterator}) = Base.HasLength()

Base.eltype(::Type{SignalPartitionIterator{T}}) where {T<:AbstractVector} = AbstractVector{eltype(T)}
Base.eltype(::Type{SignalPartitionIterator{T}}) where {T<:AbstractMatrix} = AbstractMatrix{eltype(T)}
Base.eltype(::Type{SignalPartitionIterator{T}}) where {T<:Vector} = SubArray{eltype(T), 1, T, Tuple{UnitRange{Int}}, true}
Base.eltype(::Type{SignalPartitionIterator{T}}) where {T<:Matrix} = SubArray{eltype(T), 2, T, Tuple{UnitRange{Int},Base.Slice{Base.OneTo{Int64}}}, false}

function Base.length(itr::SignalPartitionIterator)
  l = size(itr.c, 1)
  itr.flush || (l -= itr.n-1)
  div(l, itr.step) + ((mod(l, itr.step) > 0) ? 1 : 0)
end

function Base.iterate(itr::SignalPartitionIterator{<:AbstractRange}, state=firstindex(itr.c))
  l = lastindex(itr.c)
  state > l && return nothing
  itr.flush || state + itr.n - 1 <= l || return nothing
  r = min(state + itr.n - 1, l)
  @inbounds itr.c[state:r], state + itr.step
end

function Base.iterate(itr::SignalPartitionIterator{<:AbstractVector}, state=firstindex(itr.c))
  l = lastindex(itr.c)
  state > l && return nothing
  itr.flush || state + itr.n - 1 <= l || return nothing
  r = min(state + itr.n - 1, l)
  @inbounds view(itr.c, state:r), state + itr.step
end

function Base.iterate(itr::SignalPartitionIterator{<:AbstractMatrix}, state=firstindex(itr.c))
  l = lastindex(itr.c, 1)
  state > l && return nothing
  itr.flush || state + itr.n - 1 <= l || return nothing
  r = min(state + itr.n - 1, l)
  @inbounds view(itr.c, state:r, :), state + itr.step
end

"""
    toframe(t, s::SampledSignal)
    toframe(t, fs)

Converts time to signal frame number. A time `t` gives the nearest frame, and so
does each time in a vector or in a range with a step.

A time range without a step (`t1:t2` with units, or a tuple `(t1, t2)`) gives the
range of frames at times from `t1` to `t2`, both included. No frame outside
those times is included, so the range is empty if there is no frame between
them. This is the range used to slice a signal as `s[t1:t2]`.

# Examples:
```julia-repl
julia> x = signal(randn(2000), 8kHz);
julia> toframe(0.2𝓈, x)
1601

julia> toframe(0.2𝓈, 8kHz)
1601

julia> toframe([0.2𝓈, 0.201𝓈], x)
2-element Array{Int64,1}:
  1601
  1609

julia> toframe(0.2:0.201𝓈, x)
1601:1609

julia> toframe((0.2, 0.201), x)
1601:1609

julia> toframe((0.2, 0.201), 8000)
1601:1609

julia> toframe((0.2001, 0.2009), x)
1602:1608

julia> toframe(0.2:0.01:0.3, x)
11-element Array{Int64,1}:
  1601
  1681
  1761
   ⋮
```
"""
toframe(t, s::SampledSignal) = 1 .+ round.(Int, inseconds.(t) .* framerate(s))
toframe(t, fs) = 1 .+ round.(Int, inseconds.(t) .* inHz(fs))
toframe(t::Tuple{Any,Any}, s::SampledSignal) = toframe(t, framerate(s))
toframe(t::Tuple{Any,Any}, fs) = _integersin(inseconds(t[1]) * inHz(fs), inseconds(t[2]) * inHz(fs)) .+ 1

# integers from a to b; an end within 4 eps of an integer is taken to be that integer,
#  since computing a sample position from a time and a sampling rate can be off by that much
function _integersin(a, b)
  a, b = float(a), float(b)
  ra, rb = round(a), round(b)
  i = abs(a - ra) ≤ 4eps(a) ? Int(ra) : ceil(Int, a)
  j = abs(b - rb) ≤ 4eps(b) ? Int(rb) : floor(Int, b)
  i:j
end

# These methods are deliberate type piracy on `Base.Colon` with Unitful types, to
#  support the `x[1:10ms]` notation. Unitful throws a `DimensionError` for every
#  two-argument unit range, so they replace no working behavior, and ranges with an
#  explicit step are untouched.

"""
    (:)(start::Unitful.Time, stop::Unitful.Time)
    (:)(start::Unitful.Frequency, stop::Unitful.Frequency)

Generates a time range index for a signal, or a frequency range index for a
spectrum. If `start` has no units, it takes the units of `stop`, so `200:300ms`
is 200 ms to 300 ms, and `1:2kHz` is 1 kHz to 2 kHz.

Indexing a signal with a time range gives the samples at times from `start` to
`stop`, both included, and no sample outside those times. The result is empty
if there is no sample between them. A spectrum is indexed with a frequency
range in the same way.

# Examples:
```julia-repl
julia> x = signal(randn(2000), 8kHz)
julia> x[0.2𝓈:0.201𝓈]
SampledSignal @ 8000.0 Hz, 9-element Array{Float64,1}:
 -0.08671384898800058
 -0.665143340284631
 -0.3955367460364236
  1.2386430598616671
 -0.4882254309443194
 -1.080437097803303
  0.8209785486953832
  1.3477512734963886
 -0.27722340584395494
```
"""
(::Colon)(t1::Units.Unitful.Time, t2::Units.Unitful.Time) = (t1, t2)
(::Colon)(t1::Real, t2::Units.Unitful.Time) = (t1 * Units.Unitful.unit(t2), t2)
(::Colon)(f1::Units.Unitful.Frequency, f2::Units.Unitful.Frequency) = (f1, f2)
(::Colon)(f1::Real, f2::Units.Unitful.Frequency) = (f1 * Units.Unitful.unit(f2), f2)

const TimeRange = Tuple{Units.Unitful.Time,Units.Unitful.Time}

const TimeIndex = Union{Units.Unitful.Time,AbstractArray{<:Units.Unitful.Time}}

Base.getindex(s::SampledSignal, t::TimeRange, ndx...) = Base.getindex(s, toframe(t, s), ndx...)
Base.setindex!(s::SampledSignal, v, t::TimeRange, ndx...) = Base.setindex!(s, v, toframe(t, s), ndx...)
Base.view(s::SampledSignal, t::TimeRange, ndx...) = Base.view(s, toframe(t, s), ndx...)

Base.getindex(s::SampledSignal, t::TimeIndex, ndx...) = _notimeindex()
Base.setindex!(s::SampledSignal, v, t::TimeIndex, ndx...) = _notimeindex()
Base.view(s::SampledSignal, t::TimeIndex, ndx...) = _notimeindex()
Base.view(s::SampledSignal, t::AbstractArray{<:Units.Unitful.Time}, ndx::Union{Real,AbstractArray}...) = _notimeindex()
Base.view(s::SampledSignal, t::AbstractArray{<:Units.Unitful.Time}, ndx::Union{Real,Base.AbstractCartesianIndex,AbstractArray}...) = _notimeindex()

_notimeindex() = throw(ArgumentError("a time is not an index; use s(t) for the value at time t, " *
  "s[toframe(t, s)] for the nearest sample, or s[t1:t2] for the samples in a time range"))

Base.@propagate_inbounds Base.getindex(s::SampledSignal, i::Int...) = getindex(getfield(s, :data), i...)
Base.@propagate_inbounds Base.getindex(s::SampledSignal, i...) = _signalindex(getindex, s, i...)
Base.@propagate_inbounds Base.view(s::SampledSignal, i...) = _signalindex(view, s, i...)
Base.@propagate_inbounds Base.view(s::SampledSignal, i::Union{Real,AbstractArray}...) = _signalindex(view, s, i...)
Base.@propagate_inbounds Base.view(s::SampledSignal, i::Union{Real,Base.AbstractCartesianIndex,AbstractArray}...) = _signalindex(view, s, i...)

Base.@propagate_inbounds _signalindex(f, s) = f(getfield(s, :data))

Base.@propagate_inbounds function _signalindex(f, s, i, ndx...)
  fs = _indexedrate(framerate(s), i)
  y = f(getfield(s, :data), i, ndx...)
  fs === nothing ? y : signal(y, fs)
end

# sampling rate of the samples that an index selects along time, or nothing if its type
#  does not guarantee that they are evenly spaced
_indexedrate(fs, i) = nothing
_indexedrate(fs, ::Colon) = fs
_indexedrate(fs, ::AbstractUnitRange{<:Integer}) = fs

function _indexedrate(fs, i::AbstractRange{<:Integer})
  iszero(step(i)) && throw(ArgumentError("samples selected with a step of zero have no sampling rate; index samples(s) instead"))
  fs / abs(step(i))
end

# sampling rate of times in a range; a rate within 4 eps of a whole number is taken to be that
#  number, since a step such as 1e-5 is not exact, and rates are compared for equality
function _rangerate(t)
  Δt = abs(Float64(inseconds(step(t))))
  iszero(Δt) && throw(ArgumentError("times with a step of zero have no sampling rate; use a vector of times instead"))
  fs = 1 / Δt
  abs(fs - round(fs)) ≤ 4eps(fs) ? round(fs) : fs
end

### concatenation

const NumericSignal = Union{MetaArray{<:Any,SamplingInfo,<:Number,1},MetaArray{<:Any,SamplingInfo,<:Number,2}}

Base.vcat(x::NumericSignal, xs::AbstractVecOrMat{<:Number}...) =
  MetaArray(_mergedinfo(getfield(x, :meta), xs...), vcat(samples(x), map(samples, xs)...))
Base.hcat(x::NumericSignal, xs::AbstractVecOrMat{<:Number}...) =
  MetaArray(_mergedinfo(getfield(x, :meta), xs...), hcat(samples(x), map(samples, xs)...))
Base.hvcat(rows::Tuple{Vararg{Int}}, x::NumericSignal, xs::AbstractVecOrMat{<:Number}...) =
  MetaArray(_mergedinfo(getfield(x, :meta), xs...), hvcat(rows, samples(x), map(samples, xs)...))
Base.cat(x::SampledSignal, xs...; dims) =
  MetaArray(_mergedinfo(getfield(x, :meta), xs...), cat(samples(x), map(samples, xs)...; dims))

function Base.reduce(::typeof(vcat), xs::AbstractVector{<:NumericSignal})
  _mergedinfo(xs)
  invoke(reduce, Tuple{typeof(vcat),AbstractVector{<:AbstractVecOrMat}}, vcat, xs)
end

function Base.reduce(::typeof(hcat), xs::AbstractVector{<:NumericSignal})
  _mergedinfo(xs)
  invoke(reduce, Tuple{typeof(hcat),AbstractVector{<:AbstractVecOrMat}}, hcat, xs)
end

function Base.stack(xs::AbstractVector{<:SampledSignal}; dims=:)
  _mergedinfo(xs)
  invoke(stack, Tuple{Any}, xs; dims)
end

# sampling information of a signal joined with other arrays, which must have the same
#  sampling rate if they are signals
_mergedinfo(m::SamplingInfo) = m
_mergedinfo(m::SamplingInfo, x, xs...) = _mergedinfo(m, xs...)
_mergedinfo(m::SamplingInfo, x::MetaArray, xs...) = _mergedinfo(MetaArrays.metamerge(m, getfield(x, :meta)), xs...)
_mergedinfo(xs::AbstractVector) = foreach(x -> MetaArrays.metamerge(getfield(first(xs), :meta), getfield(x, :meta)), xs)

function Base.vec(s::SampledSignal)
  if ndims(s) < 3 && isone(size(s, 2))
    signal(vec(samples(s)), framerate(s))
  else
    throw(ArgumentError("reshape a multi-channel signal as a single-channel signal is undefined."))
  end
end

"""
$(SIGNATURES)
Checks if two signals have the same sampling rate. If the sampling rate of a
signal is unknown (because it is not a `SampledSignal`), it is assumed to have
the same rate as the other signal.
"""
issamerate(x::SampledSignal, y::SampledSignal) = framerate(x) == framerate(y)
issamerate(x::SampledSignal, y::AbstractArray) = true
issamerate(x::AbstractArray, y::SampledSignal) = true
issamerate(x::AbstractArray, y::AbstractArray) = true

"""
$(SIGNATURES)
Create a signal with the same sampling rate as signal `x`.

# Examples:
```julia-repl
julia> x = signal(randn(100), 8kHz)
julia> y = samerateas(x)(randn(5))
SampledSignal @ 8000.0 Hz, 5-element Array{Float64,1}:
 -0.08671384898800058
 -0.665143340284631
 -0.3955367460364236
 0.8209785486953832
 1.3477512734963886
```
"""
samerateas(x) = y -> signal(samples(y), framerate(x))

"""
$(SIGNATURES)
Create a signal with samples `y` and sampling rate same as signal `x`.

# Examples:
```julia-repl
julia> x = signal(randn(100), 8kHz)
julia> y = samerateas(x, randn(5))
SampledSignal @ 8000.0 Hz, 5-element Vector{Float64}:
 -0.3053704876108388
 -0.5474123820044299
 -0.6916442204609657
 -0.5185296405433826
 -0.4598263144701988
```
"""
samerateas(x, y) = signal(samples(y), framerate(x))

### helpers

function _analytic(s, threads)
  x = samples(s)
  h = x isa AbstractMatrix && _usethreads(threads, 10 * length(x)) ? stack(_tmap(hilbert, eachcol(x))) : hilbert(x)
  h ./ _sqrt2(h)
end

_sqrt2(x) = sqrt(_realtype(x)(2))
_realtype(x) = float(real(eltype(x)))
_astype(::Type{T}, x) where {T<:Complex} = samerateas(x, T.(samples(x)))
_astype(::Type{T}, x) where {T<:Real} = samerateas(x, T.(real.(samples(x))))
_carrier(T, f, s) = Complex{T}.(cis.(2π * inHz(f) * domain(s)))

# estimated time in nanoseconds to interpolate one value
const SINC_TIME = 700

# estimated single-thread time in nanoseconds above which threads repay their startup cost
const MIN_THREADED_TIME = 300_000

_usethreads(threads::Bool, time) = threads && Threads.nthreads() > 1
_usethreads(::Nothing, time) = Threads.nthreads() > 1 && time > MIN_THREADED_TIME

_chunks(r, n) = collect(Iterators.partition(r, max(1, cld(length(r), n))))

function _foreach(f, itr, threaded)
  if threaded
    Threads.@threads for i ∈ itr
      f(i)
    end
  else
    foreach(f, itr)
  end
end

_fractionalindex(t, s) = firstindex(s, 1) + Float64(inseconds(t)) * framerate(s)

_sincinterp(data::AbstractVector, pos::Real) = _sincinterp(data, pos, 1)
_sincinterp(data::AbstractMatrix, pos::Real) = [_sincinterp(data, pos, j) for j ∈ axes(data, 2)]
_sincinterp(data::AbstractVector, s, t::AbstractVector, threads) = _sincinterp(data, s, t, 1, threads)

function _sincinterp(data, s, t::AbstractVector, ch, threads)
  Base.require_one_based_indexing(t)
  y = Vector{float(eltype(data))}(undef, length(t))
  threaded = _usethreads(threads, SINC_TIME * length(y))
  _foreach(i -> y[i] = _sincinterp(data, _fractionalindex(t[i], s), ch), eachindex(t), threaded)
  y
end

function _sincinterp(data::AbstractMatrix, s, t::AbstractVector, threads)
  Base.require_one_based_indexing(t)
  y = Matrix{float(eltype(data))}(undef, length(t), size(data, 2))
  threaded = _usethreads(threads, SINC_TIME * length(y))
  _foreach(eachindex(t), threaded) do i
    pos = _fractionalindex(t[i], s)
    for (k, j) ∈ enumerate(axes(data, 2))
      y[i, k] = _sincinterp(data, pos, j)
    end
  end
  y
end

function _sincinterp(data, pos::Real, ch)
  T = float(eltype(data))
  isnan(pos) && return _nanvalue(T)
  isinf(pos) && return T(padded(data)[pos > 0 ? typemax(Int) ÷ 2 : typemin(Int) ÷ 2, ch])
  k₀ = floor(Int, pos)
  _sincsum(padded(data), k₀, _sincweights(real(T), pos - k₀), ch)
end

_nanvalue(::Type{T}) where {T<:Complex} = T(NaN, NaN)
_nanvalue(::Type{T}) where {T} = T(NaN)

# value at fractional index k₀ + d, where `w = _sincweights(R, d)`
function _sincsum(p, k₀, w, ch)
  acc = zero(float(eltype(p)))
  for (m, n) ∈ enumerate(SINC_OFFSETS)
    acc += w[m] * p[k₀ + n, ch]
  end
  acc
end

function _sincweights(R, d)
  β = π * SINC_α
  I₀β = _besseli0(β)
  ntuple(Val(SINC_NTAPS)) do m
    x = d - SINC_OFFSETS[m]
    r = x / SINC_HALFWIDTH
    R(abs(r) < 1 ? sinc(x) * _besseli0(β * √(1 - r^2)) / I₀β : 0.0)
  end
end

function _besseli0(x)
  term = acc = one(x)
  k = 0
  while term > eps(acc)
    k += 1
    term *= (x / 2k)^2
    acc += term
  end
  acc
end
