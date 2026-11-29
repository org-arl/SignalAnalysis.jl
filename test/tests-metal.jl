# Checks that functions give the same results for Metal arrays as for ordinary arrays.
# These tests need a Metal GPU, so they run on Apple silicon only, and not in CI.

function test_metal()

  x = signal(randn(StableRNG(1), Float32, 1000), 8000)
  x2 = signal(randn(StableRNG(2), Float32, 1001, 3), 8000)
  z = signal(randn(StableRNG(3), ComplexF32, 256, 2), 1000)
  r = randn(StableRNG(4), Float32, 37)
  rc = randn(StableRNG(5), ComplexF32, 20)
  lpf = fir(Float32, 63, 0, 1000; fs=8000)
  gpu(s) = signal(mtl(samples(s)), framerate(s))
  ongpu(y) = samples(y) isa Metal.MtlArray

  # the result for a Metal array, after checking that it agrees in type and sampling rate
  function onmetal(f, s; gpuresult=true)
    y = f(gpu(s))
    y0 = f(s)
    @test ongpu(y) == gpuresult
    @test eltype(y) == eltype(y0)
    @test size(y) == size(y0)
    y0 isa SignalAnalysis.SampledSignal && @test framerate(y) == framerate(y0)
    Array(samples(y))
  end

  @testset "computed on the GPU" begin
    for s ∈ (x, x2)
      @test onmetal(analytic, s) ≈ analytic(s) rtol=1e-4
      @test onmetal(s -> mfilter(r, s), s) ≈ mfilter(r, s) rtol=1e-4
      @test onmetal(s -> mfilter(rc, s), s) ≈ mfilter(rc, s) rtol=1e-4
      @test onmetal(s -> mfilter(mtl(r), s), s) ≈ mfilter(r, s) rtol=1e-4
      @test onmetal(s -> mfilter(r, s; threads=true), s) ≈ mfilter(r, s) rtol=1e-4
      @test onmetal(s -> filt(lpf, s), s) ≈ filt(lpf, s) rtol=1e-4
      @test onmetal(s -> downconvert(s, 1, 1000), s) ≈ downconvert(s, 1, 1000) rtol=1e-4
      @test onmetal(s -> downconvert(s, 4, 1000, nothing), s) ≈ downconvert(s, 4, 1000, nothing) rtol=1e-4
      @test onmetal(removedc, s) ≈ removedc(s) rtol=1e-4
      @test onmetal(s -> s .* 2 .+ 1, s) ≈ s .* 2 .+ 1
      @test onmetal(fft, s) ≈ fft(s) rtol=1e-4
      @test onmetal(rfft, s) ≈ rfft(s) rtol=1e-4
    end
    @test onmetal(analytic, z) == samples(z)
    @test onmetal(s -> mfilter(rc, s), z) ≈ mfilter(rc, z) rtol=1e-4
    @test onmetal(s -> mfilter(r, s), z) ≈ mfilter(r, z) rtol=1e-4
    @test onmetal(s -> filt(lpf, s), z) ≈ filt(lpf, z) rtol=1e-4
    @test onmetal(s -> upconvert(s, 1, 100), z) ≈ upconvert(z, 1, 100) rtol=1e-4
    @test onmetal(s -> upconvert(s, 1, 100; threads=true), z) ≈ upconvert(z, 1, 100) rtol=1e-4
    @test Array(mfilter(r, mtl(samples(x2)))) ≈ mfilter(r, samples(x2)) rtol=1e-4
    @test samples(mfilter(r, mtl(samples(x2)))) isa Metal.MtlArray
    @test Array(analytic(mtl(samples(x)))) ≈ analytic(samples(x)) rtol=1e-4
    @test analytic(mtl(samples(x))) isa Metal.MtlArray
    v = samples(z)[:,1]
    @test Array(dzt(mtl(v), 16)) ≈ dzt(v, 16) rtol=1e-4
    @test dzt(mtl(v), 16) isa Metal.MtlArray
    @test Array(idzt(dzt(mtl(v), 16))) ≈ v rtol=1e-4
    @test idzt(dzt(mtl(v), 16)) isa Metal.MtlArray
    @test_throws ArgumentError mfilter(signal(r, 4000), gpu(x))
  end

  @testset "working through shared memory" begin
    for s ∈ (x, x2)
      @test onmetal(s -> resample(s, 3//2), s; gpuresult=false) ≈ resample(s, 3//2) rtol=1e-4
      @test onmetal(s -> downconvert(s, 4, 1000), s; gpuresult=false) ≈ downconvert(s, 4, 1000) rtol=1e-4
      @test onmetal(s -> pll(s, 1000), s) ≈ pll(s, 1000) rtol=1e-4
      @test onmetal(s -> delay(s, 2.5), s) ≈ delay(s, 2.5) rtol=1e-4
      @test onmetal(s -> delay(s, 3), s) ≈ delay(s, 3)
      @test onmetal(s -> filtfilt(lpf, s), s) ≈ filtfilt(lpf, s) rtol=1e-4
      @test onmetal(s -> goertzel(s, 1000, 64), s; gpuresult=false) ≈ goertzel(s, 1000, 64) rtol=1e-4
    end
    @test onmetal(s -> upconvert(s, 4, 100), z; gpuresult=false) ≈ upconvert(z, 4, 100) rtol=1e-4
    @test meantime(gpu(x)) ≈ meantime(x) rtol=1e-4
    @test rmsduration(gpu(x)) ≈ rmsduration(x) rtol=1e-4
    @test meanfrequency(gpu(x)) ≈ meanfrequency(x) rtol=1e-4
    @test rmsbandwidth(gpu(x)) ≈ rmsbandwidth(x) rtol=1e-4
    @test energy(gpu(x)) ≈ energy(x) rtol=1e-4
    @test Array(energy(gpu(x2))) ≈ energy(x2) rtol=1e-4
    @test goertzel(gpu(x), 1000) ≈ goertzel(x, 1000) rtol=1e-4
    @test peaks(abs.(samples(gpu(x)))) == peaks(abs.(samples(x)))
    @test gpu(x)([0.01, 0.02]) ≈ x([0.01, 0.02]) rtol=1e-4
    @test fft(gpu(x))([100.0, 200.0]) ≈ fft(x)([100.0, 200.0]) rtol=1e-4
    @test power(tfd(gpu(x), Spectrogram())) ≈ power(tfd(x, Spectrogram())) rtol=1e-4
    sd = Float32.(steering(0.1 .* (0:2), 1500.0, range(0, π; length=7)))
    @test beamform(gpu(x2), 1000, 64, sd) ≈ beamform(x2, 1000, 64, sd) rtol=1e-3
    c = chirp(Float32, 1000, 3000, 0.02, 8000)
    y = signal(zeros(Float32, 8000), 8000)
    y[1001:1160] .= c
    y[3001:3160] .+= 0.5f0 .* c
    a = findsignal(c, gpu(y), 2; finetune=0, prominence=0.2)
    b = findsignal(c, y, 2; finetune=0, prominence=0.2)
    @test a.time == b.time
    @test a.amplitude ≈ b.amplitude rtol=1e-4
  end

  @testset "not supported" begin
    @test_throws ArgumentError beamform(gpu(x2), zeros(Float32, 3, 4))
    @test_throws ArgumentError ifrequency(gpu(x))
    @test_throws ArgumentError tfd(gpu(x), Wigner())
    @test_throws ArgumentError findsignal(r, gpu(x), 1; prominence=0.5)
    @test_throws ArgumentError demon(gpu(x))
    @test_throws ArgumentError decompose(r, gpu(x))
    @test_throws ArgumentError istft(mtl(ones(ComplexF32, 33, 4)); nfft=64, noverlap=0)
  end

end
