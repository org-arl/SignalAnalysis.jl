using Test, Statistics, LinearAlgebra, Random, DSP, DSP.Util, FFTW
using Plots
import CairoMakie
using WAV
using SignalAnalysis
using StableRNGs
using Aqua
using JLArrays

# Metal tests run only where there is a Metal GPU, and are skipped elsewhere
const HAS_METAL = Sys.isapple() && try
  @eval using Metal
  Metal.functional()
catch
  false
end

# used by core tests for repeatable results
rng = StableRNG(0)

# core tests
include("tests-core.jl")
include("tests-metal.jl")

@testset "signals" begin
  test_signals()
end

@testset "generate" begin
  test_generate()
end

@testset "basic" begin
  test_basic()
end

@testset "dsp" begin
  test_dsp()
end

@testset "peaks" begin
  test_peaks()
end

@testset "rand" begin
  test_rand()
end

@testset "array" begin
  test_array()
end

@testset "tfa" begin
  test_tfa()
end

@testset "threads" begin
  test_threads()
end

@testset "gpu" begin
  test_gpu()
end

@testset "metal" begin
  if HAS_METAL
    test_metal()
  else
    @info "No Metal GPU available, skipping the Metal tests"
  end
end

@testset "precision" begin
  test_precision()
end

@testset "inference" begin
  test_inference()
end

@testset "aqua" begin
  # SignalBase's API is extended to plain arrays on purpose, so that they can be
  #  used as signals with a default sampling rate
  Aqua.test_all(SignalAnalysis; piracies=(treat_as_own=[framerate, nframes, nchannels, sampletype],))
  if isdefined(Docs, :undocumented_names)
    undocumented = setdiff(Docs.undocumented_names(SignalAnalysis), [nameof(SignalAnalysis)])
    @test isempty(filter(n -> Base.binding_module(SignalAnalysis, n) === SignalAnalysis, undocumented))
  end
end

# WAV extension tests
@testset "wav" begin
  mktempdir() do dir
    filename = joinpath(dir, "test.wav")
    x = signal(randn(rng, 8000), 8000)
    wavwrite(samples(x), filename; Fs=8000, nbits=64)
    y = signal(filename)
    @test framerate(y) == 8000
    @test nframes(y) == 8000
    @test vec(samples(y)) ≈ samples(x)
    y = signal(filename; start=101, nsamples=1000)
    @test nframes(y) == 1000
    @test vec(samples(y)) ≈ samples(x)[101:1100]
    y = signal(filename; start=101)
    @test nframes(y) == 7900
  end
end

# plotting extension tests
include("tests-ext.jl")
include("tests-makie.jl")
