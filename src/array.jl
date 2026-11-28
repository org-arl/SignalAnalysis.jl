export steering, beamform
export Bartlett, Capon, Music

abstract type Beamformer end

"""
Frequency-domain Bartlett beamformer.
"""
struct Bartlett <: Beamformer end

@doc """
Frequency-domain Capon beamformer with diagonal loading factor `γ`.
""" Capon
Base.@kwdef struct Capon{T<:Real} <: Beamformer
  γ::T = 0.0
end

@doc """
Frequency-domain MUSIC beamformer with `nsignals` signals.
""" Music
Base.@kwdef struct Music <: Beamformer
  nsignals::Int = 1
end

"""
$(SIGNATURES)
Computes steering delays for specified receiver positions `rxpos`, signal
propagation speed `c`, and angles `θ`. Array `θ` can be a 1D array of angles or
2D array with (azimuth, elevation) pair in each row. The delays are computed with
a far-field assumption, i.e., for plane incoming waves.

# Examples:
```julia-repl
julia> steering(0.0:1.0:5.0, 1500.0, range(0.0, π; length=181))
6×181 Array{Float64,2}:
  0.00166667    0.00166641   …  -0.00166641   -0.00166667
  0.001         0.000999848     -0.000999848  -0.001
  0.000333333   0.000333283     -0.000333283  -0.000333333
 -0.000333333  -0.000333283      0.000333283   0.000333333
 -0.001        -0.000999848      0.000999848   0.001
 -0.00166667   -0.00166641   …   0.00166641    0.00166667

julia> rxpos = [  # can be 2D or 3D coordinates
  0.0  1.0  2.0  3.0  4.0  5.0
  0.0  0.0  0.0  0.0  0.0  0.0
];
julia> steering(rxpos, 1500.0, range(0.0, π; length=181))
6×181 Array{Float64,2}:
  0.00166667    0.00166641   …  -0.00166641   -0.00166667
  0.001         0.000999848     -0.000999848  -0.001
  0.000333333   0.000333283     -0.000333283  -0.000333333
 -0.000333333  -0.000333283      0.000333283   0.000333333
 -0.001        -0.000999848      0.000999848   0.001
 -0.00166667   -0.00166641   …   0.00166641    0.00166667

julia> rxpos = [
  0.0  0.0  0.5  0.5
  0.0  0.5  0.0  0.5
  0.0  0.0  0.0  0.0
];
julia> θ = deg2rad.(reduce(vcat, hcat.(LinRange(-20,20,41)', LinRange(-10,10,21)))) # 2D array with (azimuth, elevation) in each row
julia> steering(rxpos, 1500.0, θ)
4×861 Array{Float64,2}:
  9.80987e-5    9.83857e-5    9.86427e-5  …   0.00021154   0.000210989   0.000210373
  0.000210373   0.000210989   0.00021154      9.86427e-5   9.83857e-5    9.80987e-5
 -0.000210373  -0.000210989  -0.00021154     -9.86427e-5  -9.83857e-5   -9.80987e-5
 -9.80987e-5   -9.83857e-5   -9.86427e-5     -0.00021154  -0.000210989  -0.000210373
```
"""
function steering(rxpos::AbstractMatrix, c, θ::AbstractVector)
  x, y, _ = _coordinates(rxpos)
  -(x .* cos.(θ)' .+ y .* sin.(θ)') ./ c
end

function steering(rxpos::AbstractMatrix, c, θ::AbstractMatrix)
  x, y, z = _coordinates(rxpos)
  γ = θ[:, 1]
  ϕ = θ[:, 2]
  -(x .* (cos.(ϕ) .* cos.(γ))' .+ y .* (cos.(ϕ) .* sin.(γ))' .+ z .* sin.(ϕ)') ./ c
end

steering(rxpos::AbstractVector, c, θ) = steering(collect(rxpos'), c, θ)

"""
    beamform(s, sd; fs=framerate(s), threads=nothing)

Broadband time-domain delay-and-sum beamformer. Takes in passband or baseband
signals `s` and produces beamformer output for all directions specified by the
steering delays `sd`. The beamformer output is a timeseries signal for each
steering direction.

By default, threads are used when the job is large enough to benefit. Set
`threads=false` to keep the computation on the calling thread, for example when
the other threads are reserved for other work, or `threads=true` to use threads
whatever the size of the job. The output does not depend on the use of threads.

# Example:
```julia-repl
julia> x = cw(100.0, 1.0, 44100.0);
julia> sd = steering(0.0:1.0:3.0, 1500.0, range(0.0, π; length=181));
julia> bfo = beamform([x x x x], sd)
SampledSignal @ 44100.0 Hz, 44100×181 Array{Complex{Float64},2}:
  ⋮
```
"""
function beamform(s, sd; fs=framerate(s), threads=nothing)
  x = _cpu(samples(s))
  delays = _cpu(sd)
  bfo = zeros(eltype(x), nframes(x), size(delays, 2))
  threaded = _usethreads(threads, 0.08 * length(bfo) * nchannels(x))
  _foreach(k -> _delaysum!(bfo, x, delays, fs, k), axes(delays, 2), threaded)
  signal(bfo, fs)
end

"""
    beamform(s, f, n, sd; fs=framerate(s), method=Bartlett())
    beamform(s, f, sd; fs=framerate(s), method=Bartlett())

Narrowband frequency-domain beamformer. Takes in passband signals `s` and
produces beamformer output for all directions specified by the steering
delays `sd`. The beamformer output is an energy estimate (or equivalent)
for each steering direction. The beamforming only uses a narrowband signal
cenetered at frequency `f` with a bandwidth of about `fs/n`.

If `n` is not specified, or is 1, then the input signal is assumed to be
narrowband, and centered at frequency `f`.

The narrowband assumption requires that the bandwidth be no greater than
about 5/T, where T is the maximum time taken for a signal to propagate through
the array.

Several beamforming methods are available:
- [`Bartlett`](@ref)`()`
- [`Capon`](@ref)`(γ)`
- [`Music`](@ref)`(nsignals)`

Custom beamformers can be implemented by creating a subtype of
`SignalAnalysis.Beamformer` and implementing the `SignalAnalysis.beamformer()`
method dispatched on that type.

# Example:
```julia-repl
julia> x = cw(100.0, 1.0, 44100.0);
julia> sd = steering(0.0:1.0:3.0, 1500.0, range(0.0, π; length=181));
julia> bfo = beamform([x x x x], 100.0, 4096, sd; method=Capon(0.1))
181-element Array{Float64,1}:
 0.12406290296318974
 0.1240975045516605
 ⋮
 0.12406290296318974
```
"""
function beamform(s, f, n, sd; fs=framerate(s), method=Bartlett())
  s̃ = n > 1 ? goertzel(s, f, n; fs=fs) : signal(s, fs)
  diff([extrema(abs.(sd))...])[1] > 5 / framerate(s̃) && @warn "Narrowband assumption not met, try increasing n"
  R = _cpu(samples(s̃)' * samples(s̃))
  sv = Complex{_realtype(s)}.(cis.(2π * f * _cpu(sd)))
  beamformer(method, R, sv)
end

beamform(s, f, sd; fs=framerate(s), method=Bartlett()) = beamform(s, f, 1, sd; fs=fs, method=method)

# TODO: broadband beamformer

### various frequency-domain beamformer implementations
#
# beamformer(opt::type, R, sv)
#   R: narrowband covariance matrix
#   sv: narrowband steering vector
#   opt: beamformer-specific options

function beamformer(::Bartlett, R, sv)
  # TODO: add support for shading
  abs.(dot.(eachcol(sv), eachcol(R * sv)))
end

function beamformer(opt::Capon, R, sv)
  opt.γ != 0 && (R .+= opt.γ * I(size(R, 1)))
  1 ./ abs.(dot.(eachcol(sv), eachcol(inv(Hermitian(R)) * sv)))
end

function beamformer(opt::Music, R, sv)
  _, Q = eigen(Hermitian(R), 1:(size(R, 1)-opt.nsignals))
  QS = Q' * sv
  1 ./ real.(dot.(eachcol(QS), eachcol(QS)))
end

### helpers

# adds the channels of `x`, delayed for steering direction `k`, to column `k` of `bfo`
function _delaysum!(bfo, x, sd, fs, k)
  n = size(bfo, 1)
  for j ∈ 1:nchannels(x)
    δ = round(Int, -sd[j, k] * fs)
    lo = max(1, 1 + δ)
    hi = min(n, n + δ)
    @views bfo[lo:hi, k] .+= x[lo-δ:hi-δ, j]
  end
end

function _coordinates(rxpos)
  p = rxpos .- sum(rxpos; dims=2) ./ size(rxpos, 2)
  ntuple(i -> i ≤ size(p, 1) ? p[i, :] : zeros(eltype(p), size(p, 2)), 3)
end
