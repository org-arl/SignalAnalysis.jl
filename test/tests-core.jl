function test_signals()

  x = signal(randn(rng, 8000), 1000)
  @test x isa AbstractArray
  @test length(x) == 8000
  @test nframes(x) == 8000
  @test framerate(x) == 1000
  @test nchannels(x) == 1
  @test !isanalytic(x)
  @test domain(x) ≈ 0:1/1000:7999/1000
  ndx = rand(1:nframes(x))
  @test time(ndx, x) == domain(x)[ndx]

  x = signal(t -> sin(2π * 100 * t), 1, 3, 8000)
  @test x isa AbstractVector{Float64}
  @test nframes(x) == 16000
  @test framerate(x) == 8000
  @test x ≈ sin.(2π * 100 .* (1 .+ (0:15999) ./ 8000))
  @test signal(t -> sin(2π * 100 * t), 1𝓈, 3𝓈, 8kHz) == x
  x = signal(cispi, 2, 100)
  @test x isa AbstractVector{ComplexF64}
  @test nframes(x) == 200
  @test framerate(x) == 100
  @test x ≈ cispi.((0:199) ./ 100)
  @test signal(cispi, 2000ms, 0.1kHz) == x
  @test signal(cispi, 0, 2, 100) == x
  @test nframes(signal(sin, 100ms, 44.1kHz)) == 4410
  @test nframes(signal(sin, 1, 1, 100)) == 0
  @test @inferred(signal(sin, 0, 1, 100)) isa AbstractVector{Float64}
  @test @inferred(signal(sin, 1, 100)) isa AbstractVector{Float64}

  x = signal(randn(rng, (8000,2)), 1000)
  @test x isa AbstractArray
  @test size(x) == (8000, 2)
  @test nframes(x) == 8000
  @test framerate(x) == 1000
  @test nchannels(x) == 2
  @test !isanalytic(x)
  @test domain(x) ≈ 0:1/1000:7999/1000
  ndx = rand(1:nframes(x))
  @test time(ndx, x) == domain(x)[ndx]

  x1 = signal(x, 1000)
  @test x === x1

  x1 = signal(x, 8000)
  @test framerate(x) == 1000
  @test framerate(x1) == 8000

  x = signal(randn(rng, 8000), 1000)
  @test x isa AbstractArray
  @test length(x) == 8000
  @test nframes(x) == 8000
  @test framerate(x) == 1000
  @test nchannels(x) == 1
  @test !isanalytic(x)
  @test domain(x) ≈ 0:1/1000:7999/1000

  x1 = signal(randn(rng, 8000), framerate(x))
  @test x1 isa AbstractArray
  @test nframes(x1) == 8000
  @test nchannels(x1) == 1
  @test framerate(x1) == 1000

  x1 = signal(randn(rng, 8000), framerate(x)/2)
  @test x1 isa AbstractArray
  @test nframes(x1) == 8000
  @test nchannels(x1) == 1
  @test framerate(x1) == 500

  x1 = signal(randn(rng, 8000), 1000)
  x = analytic(x1)
  @test nframes(x1) == nframes(x)
  @test nchannels(x1) == nchannels(x)
  @test framerate(x1) == framerate(x)
  @test isanalytic(x)
  @test √2*real(x) ≈ x1
  @test rms(x) ≈ rms(x1) atol=0.001
  x2 = analytic(x)
  @test isanalytic(x2)
  @test x === x2

  x1 = signal(randn(rng, (8000,2)), 1000)
  x = analytic(x1)
  @test nframes(x1) == nframes(x)
  @test nchannels(x1) == nchannels(x)
  @test framerate(x1) == framerate(x)
  @test isanalytic(x)
  @test √2*real(x) ≈ x1
  @test rms(x) ≈ rms(x1) atol=0.001
  x2 = analytic(x)
  @test isanalytic(x2)
  @test x === x2

  x = randn(rng, (8000,2))
  x1 = signal(x, 1000)
  @test x1 !== x
  @test samples(x1) === x
  @test samples(x) === x

  x = randn(rng, 8000)
  x1 = padded(x, (10, 5); delay=1)
  @test x1[-9] == 0
  @test x1[8005] == 0
  @test x1[1] == 0
  @test x1[2] == x[1]
  @test x1[8001] == x[8000]
  x2 = padded(x1, (1, 1); delay=0)
  @test x2[-10] == 0
  @test x2[8006] == 0
  @test x2[1] == 0
  @test x2[8001] == x1[8001] == x[8000]
  x2d = randn(rng, 8000, 2)
  x2d1 = padded(x2d, (10, 5); delay=1)
  @test all(x2d1[-9,:] .== 0)
  @test all(x2d1[8005,:] .== 0)
  @test all(x2d1[1,:] .== 0)
  @test x2d1[2,:] == x2d[1,:]
  @test x2d1[8001,:] == x2d[8000,:]
  x2d2 = padded(x2d1, (1, 1); delay=0)
  @test all(x2d2[-10,:] .== 0)
  @test all(x2d2[8006,:] .== 0)
  @test x2d2[2,:] == x2d1[2,:] == x2d[1,:]
  @test x2d2[8001,:] == x2d1[8001,:] == x2d[8000,:]

  x1 = padded(x, (10, 5); delay=-2)
  @test x1[-9] == 0
  @test x1[8005] == 0
  @test x1[-1] == x[1]
  @test x1[7998] == x[8000]
  x2d1 = padded(x2d, (10, 5); delay=-2)
  @test all(x2d1[-9,:] .== 0)
  @test all(x2d1[8005,:] .== 0)
  @test x2d1[-1,:] == x2d[1,:]
  @test x2d1[7998,:] == x2d[8000,:]

  x = signal(collect(1.0:10.0), 1000)
  x1 = padded(x, (2, 3))
  @test axes(x1, 1) == 1:15
  @test x1[3] == x[1]
  @test x1[1] == 0
  @test framerate(x1) == 1000
  @test domain(x1) ≈ (0:14) ./ 1000
  @test samples(x1) == [0; 0; 1:10; 0; 0; 0]
  @test axes(padded(collect(1.0:10.0), (2, 3)), 1) == -1:13
  xr = padded(signal(randn(rng, 64), 8000), (2, 3))
  @test framerate(downconvert(xr, 1, 1000)) == 8000
  @test framerate(upconvert(downconvert(xr, 1, 1000), 1, 1000)) == 8000
  @test length(vcat(xr, xr)) == 138
  @test length(analytic(xr)) == 69
  @test ifft(fft(xr)) ≈ samples(xr)
  x1 = padded(x)
  @test axes(x1) == axes(x)
  @test length(x1) == 10
  @test x1[-100] == 0
  @test x1[1000] == 0
  @test x1[3] == x[3]
  @test samples(x1[-1:2]) == [0, 0, 1, 2]
  @test collect(view(x1, -1:2)) == [0, 0, 1, 2]
  @test framerate(x1) == 1000
  @test samples(x1) == samples(x)
  x1 = padded(x; delay=2, fill=-1)
  @test x1[1] == -1
  @test x1[3] == x[1]
  @test x1[12] == x[10]
  @test samples(x1) == [-1; -1; 1:8]
  x1 = padded(collect(1:3))
  @test x1[0] == 0 && x1[2] == 2
  x2d = padded(signal([1.0 2.0; 3.0 4.0], 1000))
  @test x2d[0, 2] == 0
  @test x2d[2, 2] == 4
  @test_throws BoundsError x2d[0, 3]
  @test_throws BoundsError padded(collect(1.0:4.0))[2, 5]
  @test padded(collect(1.0:4.0))[2, 1] == 2

  x = signal(collect(1:10), 1.0)
  @test length(collect(partition(x, 5))) == 2
  @test length(collect(partition(x, 4))) == 3
  @test length(collect(partition(x, 5; flush=false))) == 2
  @test length(collect(partition(x, 4; flush=false))) == 2
  @test length(collect(partition(x, 5; step=2))) == 5
  @test length(collect(partition(x, 4; step=2))) == 5
  @test length(collect(partition(x, 5; step=2, flush=false))) == 3
  @test length(collect(partition(x, 4; step=2, flush=false))) == 4

  pad_x = padded(x, (1, 1))
  @test length(collect(partition(pad_x, 5))) == 3
  @test length(collect(partition(pad_x, 4))) == 3
  @test length(collect(partition(pad_x, 5; flush=false))) == 2
  @test length(collect(partition(pad_x, 4; flush=false))) == 3
  @test length(collect(partition(pad_x, 5; step=2))) == 6
  @test length(collect(partition(pad_x, 4; step=2))) == 6
  @test length(collect(partition(pad_x, 5; step=2, flush=false))) == 4
  @test length(collect(partition(pad_x, 4; step=2, flush=false))) == 5

  x = signal(ones(1000), 8kHz)
  x2 = map(enumerate(partition(x, 250))) do (blknum, x1)
    @test size(x1) == (250,)
    @test framerate(x) == framerate(x1)
    sum(x1)*blknum
  end
  @test x2 == [250.0, 500.0, 750.0, 1000.0]
  x2 = map(enumerate(partition(x, 250))) do (blknum, x1)
    @test size(x1) == (250,)
    (blknum, sum(x1)*blknum)
  end
  @test x2 == [(1, 250.0), (2, 500.0), (3, 750.0), (4, 1000.0)]
  x2 = hcat(map(partition(x, 250)) do x1
    @test size(x1) == (250,)
    [sum(x1), prod(x1)]
  end...)'
  @test x2 == [250.0 1.0; 250.0 1.0; 250.0 1.0; 250.0 1.0;]
  for (blknum, x1) ∈ enumerate(partition(x, 250))
    x1 .= blknum
  end
  @test (x[1], x[251], x[501], x[751]) == (1.0, 2.0, 3.0, 4.0)

  x = signal(ones(1000, 2), 8kHz)
  x2 = map(enumerate(partition(x, 250))) do (blknum, x1)
    @test size(x1) == (250, 2)
    sum(x1)*blknum
  end
  @test x2 == [2*250.0, 2*500.0, 2*750.0, 2*1000.0]
  for x1 ∈ partition(x, 250)
    @test size(x1) == (250, 2)
  end

  x = signal(randn(rng, 2000), 8kHz)
  @test toframe(0.2𝓈, x) == 1601
  @test toframe([0.2𝓈, 201ms], x) == [1601, 1609]
  @test toframe((0.2, 0.201), x) == 1601:1609
  @test toframe(0.2:0.201𝓈, x) == 1601:1609
  @test toframe(0.2:0.01:0.3, x)[1:3] == [1601, 1681, 1761]
  @test toframe(0.2𝓈, framerate(x)) == 1601
  @test toframe([0.2𝓈, 201ms], framerate(x)) == [1601, 1609]
  @test toframe((0.2, 0.201), framerate(x)) == 1601:1609
  @test toframe(0.2:0.201𝓈, framerate(x)) == 1601:1609
  @test toframe(0.2:0.01:0.3, framerate(x))[1:3] == [1601, 1681, 1761]
  @test x[0.2:0.201𝓈] == x[1601:1609]
  @test x[0:0.201𝓈] == x[1:1609]
  @test x[200:201ms] == x[1601:1609]
  @test x[(0.2𝓈, 201ms)] == x[1601:1609]
  @test_throws ArgumentError x[(0.2, 0.201)]
  x[(0.2𝓈, 0.201𝓈)] = zeros(9)
  @test all(iszero, x[1601:1609])

  x = signal(collect(1.0:100.0), 1kHz)
  @test x[1:3ms] == [2.0, 3.0, 4.0]
  @test x[1.4:3.6ms] == [3.0, 4.0]
  @test x[1.4ms:3ms] == [3.0, 4.0]
  @test x[1ms:3.6ms] == [2.0, 3.0, 4.0]
  @test framerate(x[1.4:3.6ms]) == 1000.0
  @test isempty(x[1.1:1.2ms])
  @test x[1.1:1.2ms] isa SignalAnalysis.SampledSignal
  @test framerate(x[1.1:1.2ms]) == 1000.0
  @test toframe((1.4ms, 3.6ms), x) == 3:4
  @test toframe(1.4:3.6ms, x) == 3:4
  @test toframe((0.0014, 0.0036), 1kHz) == 3:4
  @test isempty(toframe((1.1ms, 1.2ms), x))
  @test toframe(1.4ms, x) == 2
  @test toframe([1.4ms, 3.6ms], x) == [2, 5]
  @test 0.07 * 100 > 7
  @test toframe((0.07, 0.09), 100) == 8:10
  @test toframe((70ms, 90ms), 100) == 8:10
  @test toframe((3600.0, 3600.000002), 1e6) == 3600000001:3600000003
  @test toframe((0.07 + 1e-9, 0.09 - 1e-9), 100) == 9:9
  @test @inferred(toframe((1.4ms, 3.6ms), x)) isa UnitRange{Int}
  @test @inferred(x[1.4:3.6ms]) isa SignalAnalysis.SampledSignal
  v = @view x[1.4:3.6ms]
  @test v == [3.0, 4.0]
  @test framerate(v) == 1000.0
  v[1] = -1.0
  @test x[3] == -1.0
  x[1.4:3.6ms] = [30.0, 40.0]
  @test x[2:5] == [2.0, 30.0, 40.0, 5.0]
  x2 = signal(reshape(collect(1.0:200.0), 100, 2), 1kHz)
  @test x2[1.4:3.6ms, :] == [3.0 103.0; 4.0 104.0]
  @test x2[1.4:3.6ms, 2] == [103.0, 104.0]
  @test (@view x2[1.4:3.6ms, 2]) == [103.0, 104.0]
  @test_throws "a time is not an index" x[2ms]
  @test_throws "a time is not an index" x[[1ms, 2ms]]
  @test_throws "a time is not an index" x[0ms:1ms:3ms]
  @test_throws "a time is not an index" x2[2ms, 1]
  @test_throws "a time is not an index" x[2ms] = 1.0
  @test_throws "a time is not an index" @view x[2ms]
  @test_throws "a time is not an index" @view x[[1ms, 2ms]]
  @test_throws "a time is not an index" @view x2[0ms:1ms:2ms, 1]
  @test_throws "a time is not an index" @view x2[[1ms, 2ms], CartesianIndex(1)]
  @test_throws ArgumentError x[2ms]

  issignal(y) = y isa SignalAnalysis.SampledSignal
  x = signal(collect(1.0:100.0), 1kHz)
  x2 = signal(reshape(collect(1.0:200.0), 100, 2), 1kHz)
  @test issignal(x[:]) && framerate(x[:]) == 1000.0
  @test issignal(x[1:10]) && framerate(x[1:10]) == 1000.0
  @test issignal(x[1:0]) && framerate(x[1:0]) == 1000.0 && isempty(x[1:0])
  @test issignal(x[1:4:end]) && framerate(x[1:4:end]) == 250.0
  @test x[1:4:end] == 1.0:4.0:97.0
  @test issignal(x[5:4:5]) && framerate(x[5:4:5]) == 250.0 && x[5:4:5] == [5.0]
  @test issignal(x[end:-1:1]) && framerate(x[end:-1:1]) == 1000.0
  @test x[end:-1:1] == reverse(x)
  @test issignal(x[end:-4:1]) && framerate(x[end:-4:1]) == 250.0
  @test x[end:-4:1] == 100.0:-4.0:4.0
  @test_throws "step of zero" x[StepRangeLen(1, 0, 3)]
  @test x[5] === 5.0
  @test x[[1, 5, 9]] isa Vector{Float64} && x[[1, 5, 9]] == [1.0, 5.0, 9.0]
  @test x[collect(1:4:100)] isa Vector{Float64} && x[collect(1:4:100)] == x[1:4:end]
  @test x[x .> 98] isa Vector{Float64} && x[x .> 98] == [99.0, 100.0]
  @test x[findall(x .> 98)] isa Vector{Float64}
  @test x[[CartesianIndex(1), CartesianIndex(3)]] isa Vector{Float64}
  @test x[[1 2; 3 4]] isa Matrix{Float64}
  @test issignal(x[1:4:end, 1]) && framerate(x[1:4:end, 1]) == 250.0
  @test issignal(x2[1:4:end, :]) && framerate(x2[1:4:end, :]) == 250.0 && size(x2[1:4:end, :]) == (25, 2)
  @test issignal(x2[1:4:end, 2]) && framerate(x2[1:4:end, 2]) == 250.0
  @test issignal(x2[:, 1]) && framerate(x2[:, 1]) == 1000.0
  @test issignal(x2[:, [2, 1]]) && framerate(x2[:, [2, 1]]) == 1000.0
  @test issignal(x2[:, [true, false]]) && size(x2[:, [true, false]]) == (100, 1)
  @test issignal(x2[5:5, :]) && size(x2[5:5, :]) == (1, 2)
  @test x2[5, :] isa Vector{Float64} && x2[5, :] == [5.0, 105.0]
  @test x2[5, 2] === 105.0
  @test x2[CartesianIndex(5, 2)] === 105.0
  @test x2[[5, 6], :] isa Matrix{Float64}
  @test issignal(x2[:]) && framerate(x2[:]) == 1000.0 && length(x2[:]) == 200
  @test issignal(x2[1:4:end]) && framerate(x2[1:4:end]) == 250.0
  @test x2[[1, 101]] isa Vector{Float64}
  v = @view x[1:4:end]
  @test issignal(v) && framerate(v) == 250.0 && v == x[1:4:end]
  @test issignal(@view x[:]) && issignal(@view x[1:10]) && issignal(@view x2[:, 1])
  @test issignal(@view x2[1:4:end, :]) && framerate(@view x2[1:4:end, :]) == 250.0
  @test !issignal(@view x[[1, 5, 9]]) && (@view x[[1, 5, 9]]) == [1.0, 5.0, 9.0]
  @test !issignal(@view x[x .> 98])
  @test !issignal(@view x2[5, :]) && (@view x2[5, :]) == [5.0, 105.0]
  @test !issignal(@view x[5]) && (@view x[5])[] == 5.0
  @test (@view x2[CartesianIndex(5, 2)])[] == 105.0
  @test view(signal([7.0], 1kHz))[] == 7.0
  @test_throws "step of zero" view(x, StepRangeLen(1, 0, 3))
  @test !issignal(selectdim(x2, 1, 5)) && issignal(selectdim(x2, 2, 1))
  @test !issignal(first(eachrow(x2))) && issignal(first(eachcol(x2)))
  @test issignal(first(x, 3)) && issignal(last(x, 3))
  p = padded(x)
  @test issignal(p[-9:2:9]) && framerate(p[-9:2:9]) == 500.0 && p[-9:2:9] == [0, 0, 0, 0, 0, 1, 3, 5, 7, 9]
  @test p[[0, 1, 5]] isa Vector{Float64} && p[[0, 1, 5]] == [0.0, 1.0, 5.0]
  @test framerate(x[1:4:end] .+ x[2:4:end]) == 250.0
  @test_throws ArgumentError x[1:2:50] .+ x[1:25]

  r = 0ms:0.5ms:5ms
  y = x(r)
  @test issignal(y) && framerate(y) ≈ 2000.0 && length(y) == 11
  @test y == x(collect(r)) == x.(r)
  @test x(collect(r)) isa Vector{Float64} && x.(r) isa Vector{Float64}
  @test y[1:2:end] ≈ x[1:6]
  @test x(0:0.0005:0.005) == y && framerate(x(0:0.0005:0.005)) ≈ 2000.0
  @test x(0:0.001:0.01) ≈ x[1:11] && framerate(x(0:0.001:0.01)) ≈ 1000.0
  y = x(5ms:-0.5ms:0ms)
  @test issignal(y) && framerate(y) ≈ 2000.0 && y == reverse(x(r))
  @test issignal(x(range(0, 0.005; length=11))) && framerate(x(range(0, 0.005; length=11))) ≈ 2000.0
  @test issignal(x(r[1:1])) && framerate(x(r[1:1])) ≈ 2000.0 && length(x(r[1:1])) == 1
  @test issignal(x(r[1:0])) && isempty(x(r[1:0]))
  @test x(r; threads=true) == x(r; threads=false) && issignal(x(r; threads=true))
  y = x2(r)
  @test issignal(y) && framerate(y) ≈ 2000.0 && size(y) == (11, 2) && y == x2(collect(r))
  y = x2(r, 2)
  @test issignal(y) && framerate(y) ≈ 2000.0 && y == x2(collect(r), 2)
  @test x2(collect(r)) isa Matrix{Float64} && x2(collect(r), 2) isa Vector{Float64}
  @test_throws BoundsError x2(r, 3)
  @test 1 / 1e-5 != 100000
  @test framerate(x(0:1e-5:1e-4)) == 100000.0
  @test framerate(x(0ms:0.5ms:5ms)) == 2000.0
  @test framerate(x(0:0.003:0.03)) == 1 / 0.003
  @test x(0:0.001:0.099) .+ x == 2x
  @test_throws "step of zero" x(range(1ms, 1ms; length=5))
  @test_throws "step of zero" x(range(0.001; step=0.0, length=3))
  @test_throws "step of zero" x2(range(0.001; step=0.0, length=3), 1)

  y = signal(collect(1.0:50.0), 1kHz)
  z = signal(collect(1.0:100.0), 2kHz)
  v = collect(1.0:100.0)
  @test issignal(vcat(x, y)) && framerate(vcat(x, y)) == 1000.0 && vcat(x, y) == vcat(samples(x), samples(y))
  @test issignal(vcat(x)) && issignal(vcat(x, y, x))
  @test issignal(vcat(x, v)) && framerate(vcat(x, v)) == 1000.0
  @test issignal(vcat(x, 1.0)) && length(vcat(x, 1.0)) == 101
  @test vcat(v, x) isa Vector{Float64}
  @test issignal([x; y]) && issignal([x x]) && size([x x]) == (100, 2)
  @test issignal(hcat(x, x)) && framerate(hcat(x, x)) == 1000.0 && issignal(hcat(x, v)) && issignal(hcat(x2, x))
  @test issignal(vcat(x2, x2)) && size(vcat(x2, x2)) == (200, 2)
  @test issignal([x x; x x]) && size([x x; x x]) == (200, 2) && framerate([x x; x x]) == 1000.0
  @test issignal(cat(x, y; dims=1)) && length(cat(x, y; dims=1)) == 150
  @test issignal(cat(x, x; dims=2)) && size(cat(x, x; dims=2)) == (100, 2)
  @test issignal(cat(x, v; dims=2))
  @test issignal(reduce(vcat, [x, y])) && reduce(vcat, [x, y]) == vcat(x, y)
  @test issignal(reduce(hcat, [x, x])) && size(reduce(hcat, [x, x])) == (100, 2)
  @test issignal(stack([x, x])) && size(stack([x, x])) == (100, 2)
  @test_throws "different sampling rates" vcat(x, z)
  @test_throws "different sampling rates" vcat(x, y, z)
  @test_throws "different sampling rates" hcat(x, z)
  @test_throws "different sampling rates" [x; z]
  @test_throws "different sampling rates" [x z]
  @test_throws "different sampling rates" [x z; z x]
  @test_throws "different sampling rates" cat(x, z; dims=1)
  @test_throws "different sampling rates" cat(x, z; dims=2)
  @test_throws "different sampling rates" reduce(vcat, [x, z])
  @test_throws "different sampling rates" reduce(hcat, [x, z])
  @test_throws "different sampling rates" stack([x, z])
  @test_throws "signal with a spectrum" vcat(x, fft(x))

  x = signal(randn(rng, 8000), 1000)
  t = toframe(0:0.1:1, x)
  @test t == 1:100:1001
  t = toframe(0:0.1:1, framerate(x))
  @test t == 1:100:1001

  xlen = 8000
  x = randn(rng, xlen)
  fs = 1000
  s0 = signal(x, fs)
  @test vec(s0) == s0
  @test framerate(vec(s0)) == fs
  @test size(vec(s0)) == (xlen,)
  s1 = signal(reshape(x, :, 1), fs)
  @test vec(s1) == s0
  @test framerate(vec(s1)) == fs
  @test size(vec(s1)) == (xlen,)
  s2 = signal(randn(rng, xlen, 2), fs)
  @test_throws ArgumentError vec(s2)
  s3 = signal(randn(rng, xlen, 1, 1), fs)
  @test_throws ArgumentError vec(s3)

  x = signal(randn(rng, 100), 1000)
  x1 = samerateas(x)(randn(rng, 200))
  @test framerate(x1) == framerate(x)
  @test nframes(x1) == 200
  x1 = samerateas(x, randn(rng, 200))
  @test framerate(x1) == framerate(x)
  @test nframes(x1) == 200
  x1 = samerateas(randn(rng, 100), randn(rng, 200))
  @test framerate(x1) == 1.0
  @test nframes(x1) == 200

  xc = signal(randn(rng, ComplexF64, 64), 1000)
  X = @inferred fft(xc)
  @test X isa SignalAnalysis.SampledSpectrum
  @test samples(X) isa Vector{ComplexF64}
  @test samples(X) ≈ fft(samples(xc))
  @test framerate(X) == 1000
  @test nframes(X) == 64
  @test @inferred(domain(X)) ≈ (0:63) .* (1000 / 64)
  @test typeof(domain(X)) == typeof(domain(xc))
  @test fftfreq(X) ≈ fftfreq(64, 1000)
  @test fftfreq(X) isa Vector{Float64}
  x8 = signal(cos.(2π * 1050 * (0:99) / 8000), 8000)
  X8 = fft(x8)
  dtft(f) = sum(samples(x8) .* cis.(-2π * f * (0:99) / 8000))
  @test X8(domain(X8)) == samples(X8)
  @test X8(1050) ≈ dtft(1050)
  @test X8(1.05kHz) == X8(1050)
  @test X8([1000, 1050]) ≈ dtft.([1000, 1050])
  @test X8(1050 + 8000) ≈ X8(1050)
  @test fftshift(X8)(1050) ≈ X8(1050)
  @test rfft(x8)(1050) ≈ X8(1050)
  @test rfft(x8)(-1050) ≈ X8(-1050)
  @test padded(X8[10:20])(1050) ≈ fft(ifft(padded(X8[10:20])))(1050)
  @test X8(1050, 1) == X8(1050)
  @test_throws BoundsError X8(1050, 2)
  @test_throws ArgumentError X8[10:20](1050)
  @test isnan(X8(NaN))
  @test_throws DomainError X8(Inf)
  @test_throws "zero-fill the missing bins" X8[10:20](1050)
  @test_throws ArgumentError rfft(x8)[2:end](1050)
  Xm2 = fft(signal(randn(rng, 64, 2), 1000))
  @test Xm2(10.5, 2) == Xm2(10.5)[2]
  @test Xm2([10.5, 20.5]) == [transpose(Xm2(10.5)); transpose(Xm2(20.5))]
  @test Xm2([10.5, 20.5], 1) == Xm2([10.5, 20.5])[:, 1]
  @test fft(signal(randn(rng, Float32, 16), 100))(3.3) isa ComplexF32
  @test @inferred(X8(1050)) isa ComplexF64
  @test @inferred(X8(1050, 1)) isa ComplexF64
  @test @inferred(X8([1000, 1050])) isa Vector{ComplexF64}
  @test @inferred(Xm2(10.5)) isa Vector{ComplexF64}
  @test @inferred(Xm2([10.5, 20.5])) isa Matrix{ComplexF64}
  @test @inferred(rfft(x8)(1050)) isa ComplexF64
  @test eltype(fftfreq(xc)) == eltype(freq(1:2, X)) == Float64
  @test eltype(domain(xc)) == Float64 && time(2, xc) isa Float64
  @test startswith(sprint(show, MIME("text/plain"), X), "SampledSpectrum of 64-point signal @ 1000.0 Hz, bins 0:63")
  @test occursin("one-sided", sprint(show, MIME("text/plain"), rfft(real(xc))))
  @test occursin("padded", sprint(show, MIME("text/plain"), padded(X)))
  @test startswith(sprint(show, MIME("text/plain"), signal(1:10, 1000)), "SampledSignal @ 1000.0 Hz, ")
  @test startswith(sprint(show, MIME("text/plain"), spectrum(1:10, 1000)), "SampledSpectrum of 10-point signal @ 1000.0 Hz, ")
  @test occursin("Pads spectrum", string(@doc padded))
  y = @inferred ifft(X)
  @test y isa SignalAnalysis.SampledSignal
  @test framerate(y) == 1000
  @test samples(y) ≈ samples(xc)
  @test bfft(X) ≈ 64 .* samples(xc)
  @test framerate(bfft(X)) == 1000
  @test ifft(xc) ≈ ifft(samples(xc))
  @test bfft(xc) ≈ bfft(samples(xc))
  @test framerate(ifft(log.(abs.(X)))) == 1000

  for fs ∈ (8000, 11025, 44100, 48000, 96000), n ∈ (63, 100, 1000, 4097)
    x = signal(randn(rng, n), fs)
    @test framerate(ifft(fft(x))) == framerate(x)
    @test framerate(irfft(rfft(x))) == framerate(x)
  end

  B = X[11:20]
  @test B isa SignalAnalysis.SampledSpectrum
  @test domain(B) ≈ domain(X)[11:20]
  @test freq(1, B) ≈ domain(X)[11]
  @test freq(0, B) ≈ domain(X)[10]
  @test freq(1:3, B) ≈ domain(X)[11:13]
  @test domain(X[:]) == domain(X)
  @test domain(@view X[11:20]) ≈ domain(B)
  @test domain(X[1:4:end]) ≈ domain(X)[1:4:end]
  @test domain(X[5:4:end]) ≈ domain(X)[5:4:end]
  @test domain(X[11:1:20]) ≈ domain(B)
  @test_throws ArgumentError X[2:4:end]
  @test_throws ArgumentError X[1:3:end]
  @test_throws ArgumentError X[end:-1:1]
  @test X[[1, 3]] isa Vector{ComplexF64}
  @test X[abs.(samples(X)) .> 0] isa Vector{ComplexF64}
  @test X[3] == samples(X)[3]
  @test samples(ifft(X[1:4:end])) ≈ vec(sum(reshape(samples(xc), 16, 4); dims=2))

  @test_throws ArgumentError ifft(B)
  @test_throws ArgumentError irfft(B)
  @test X[125Hz:250Hz] isa SignalAnalysis.SampledSpectrum
  @test domain(X[125Hz:250Hz]) ≈ 125:15.625:250
  @test domain(X[125:250Hz]) ≈ domain(X[125Hz:250Hz])
  @test domain(X[(125Hz, 250Hz)]) ≈ domain(X[125Hz:250Hz])
  @test_throws ArgumentError X[-100Hz:100Hz]
  @test_throws ArgumentError X[(125, 250)]
  @test tobin(125Hz, X) == 9
  @test tobin(125, X) == 9
  @test tobin([125Hz, 250Hz], X) == [9, 17]
  @test tobin((125Hz, 250Hz), X) == 9:17
  @test tobin(125Hz, B) == -1
  @test tobin(-125Hz, X) == -7
  @test tobin(125Hz, 1kHz, 64) == 9
  @test tobin((125Hz, 250Hz), 1000, 64) == 9:17
  @test @inferred(tobin(125Hz, X)) isa Int
  Y = copy(X)
  Y[125Hz:250Hz] = zeros(9)
  @test all(iszero, samples(Y)[9:17])
  @test samples(Y)[18] == samples(X)[18]
  @test domain(X[120Hz:255Hz]) ≈ 125:15.625:250
  @test domain(X[126Hz:249Hz]) ≈ 140.625:15.625:234.375
  @test domain(@view X[126Hz:249Hz]) ≈ 140.625:15.625:234.375
  @test tobin((126Hz, 249Hz), X) == 10:16
  @test tobin((126, 249), 1kHz, 64) == 10:16
  @test tobin(126Hz, X) == 9
  @test isempty(X[126Hz:140Hz])
  @test X[126Hz:140Hz] isa SignalAnalysis.SampledSpectrum
  @test framerate(X[126Hz:140Hz]) == framerate(X)
  @test isempty(tobin((126Hz, 140Hz), X))
  @test @inferred(tobin((126Hz, 249Hz), X)) isa UnitRange{Int}
  Y = copy(X)
  Y[126Hz:249Hz] = zeros(7)
  @test all(iszero, samples(Y)[10:16])
  @test samples(Y)[[9, 17]] == samples(X)[[9, 17]]
  @test_throws "a frequency is not an index" X[125Hz]
  @test_throws "a frequency is not an index" X[[125Hz, 250Hz]]
  @test_throws "a frequency is not an index" X[125Hz:125Hz:250Hz]
  @test_throws "a frequency is not an index" X[125Hz] = 1.0
  @test_throws "a frequency is not an index" @view X[125Hz]
  @test_throws ArgumentError X[125Hz]

  S = fftshift(X)
  @test samples(S) ≈ fftshift(samples(X))
  @test domain(S) ≈ (-32:31) .* (1000 / 64)
  @test fftfreq(S) ≈ domain(S)
  @test domain(S[-125Hz:125Hz]) ≈ (-8:8) .* (1000 / 64)
  @test_throws ArgumentError ifft(S)
  @test_throws ArgumentError fftshift(S)
  @test_throws ArgumentError ifftshift(X)
  @test_throws ArgumentError fftshift(B)
  @test_throws ArgumentError fftshift(rfft(real(xc)))
  @test ifftshift(S) ≈ X
  @test ifft(ifftshift(S)) ≈ samples(xc)
  x5 = signal(randn(rng, ComplexF64, 5), 1000)
  @test domain(fftshift(fft(x5))) ≈ (-2:2) .* 200
  @test ifft(ifftshift(fftshift(fft(x5)))) ≈ samples(x5)

  @test vcat(X[1:10], X[11:64]) ≈ X
  @test vcat(X[1:10], X[11:64]) isa SignalAnalysis.SampledSpectrum
  @test ifft(vcat(X[1:10], X[11:64])) ≈ samples(xc)
  @test vcat(X, ComplexF64[]) isa Vector{ComplexF64}
  @test vcat(ComplexF64[], X) isa Vector{ComplexF64}
  @test [zeros(4); S; zeros(4)] isa Vector{ComplexF64}
  @test_throws ArgumentError vcat(X[1:10], X[12:64])
  @test_throws ArgumentError vcat(X, X[1:1])
  @test_throws ArgumentError vcat(X[1:10], fft(signal(randn(rng, ComplexF64, 64), 2000))[11:64])
  @test hcat(X, X) isa SignalAnalysis.SampledSpectrum
  @test domain(hcat(B, B)) ≈ domain(B)
  @test hcat(X, samples(X)) isa Matrix{ComplexF64}
  @test_throws ArgumentError hcat(X, B)

  P = padded(B)
  @test P isa SignalAnalysis.SampledSpectrum
  @test axes(P) == axes(B)
  @test P[1:10] ≈ B
  @test P[0] == 0
  @test P[11] == 0
  @test P[1 + 64] == B[1]
  @test P[1 - 64] == B[1]
  @test domain(P[-5:15]) ≈ domain(X)[5:25]
  @test padded(P) === P
  @test_throws ArgumentError padded(P, 1)
  @test_throws ArgumentError fftshift(P)
  @test_throws ArgumentError padded(X; fill=1)
  @test_throws ArgumentError padded(B, 1; delay=1)
  Z = zeros(ComplexF64, 64)
  Z[11:20] .= samples(B)
  @test ifft(P) ≈ ifft(Z)
  @test framerate(ifft(P)) == 1000
  @test ifft(padded(S)) ≈ samples(xc)
  @test ifft(padded(S[-125Hz:125Hz])) ≈ ifft(samples(X) .* (abs.(fftfreq(64, 1000)) .≤ 125))
  @test domain(padded(X)[-125Hz:125Hz]) ≈ (-8:8) .* (1000 / 64)

  Q = padded(B, (2, 3))
  @test axes(Q, 1) == 1:15
  @test Q[3:12] ≈ B
  @test Q[1] == 0
  @test domain(Q) ≈ domain(X)[9:23]
  @test samples(Q) isa Vector{ComplexF64}
  @test vcat(Q, X[24:64]) isa SignalAnalysis.SampledSpectrum
  @test_throws ArgumentError padded(B, (30, 30))
  @test ifft(padded(X[2:64], (1, 0))) ≈ ifft([0; samples(X)[2:64]])

  xr = signal(randn(rng, 64), 1000)
  @test fft(xr) ≈ fft(samples(xr))
  R = @inferred rfft(xr)
  @test R ≈ rfft(samples(xr))
  @test domain(R) ≈ (0:32) .* (1000 / 64)
  @test fftfreq(R) ≈ domain(R)
  @test @inferred(irfft(R)) ≈ samples(xr)
  @test framerate(irfft(R)) == 1000
  @test brfft(R) ≈ 64 .* samples(xr)
  @test irfft(R, 64) ≈ samples(xr)
  @test_throws ArgumentError irfft(R, 65)
  @test irfft(fft(xr)) ≈ samples(xr)
  @test domain(R[1:2:end]) ≈ (0:16) .* (1000 / 32)
  @test irfft(R[1:2:end]) ≈ samples(xr)[1:32] .+ samples(xr)[33:64]
  @test_throws ArgumentError ifft(R)
  @test_throws ArgumentError irfft(R[1:20])
  RB = padded(R[5:10])
  RZ = zeros(ComplexF64, 33)
  RZ[5:10] .= samples(R)[5:10]
  @test irfft(RB) ≈ irfft(RZ, 64)
  @test samples(ifft(RB)) ≈ irfft(RZ, 64)
  @test RB[52] ≈ conj(RB[6])
  @test irfft(padded(fft(xr)[5:10])) ≈ irfft(RZ, 64)
  @test_throws ArgumentError padded(R[5:10], (5, 30))
  xr2 = signal(rfft(samples(xr)), 1000)
  @test irfft(xr2, 64) ≈ samples(xr)
  @test brfft(xr2, 64) ≈ 64 .* samples(xr)

  H = spectrum(samples(X), 1000)
  @test H isa SignalAnalysis.SampledSpectrum
  @test ifft(H) ≈ samples(xc)
  @test framerate(ifft(H)) == 1000
  @test irfft(spectrum(samples(R), 1000; onesided=true)) ≈ samples(xr)
  x9 = signal(randn(rng, 9), 1000)
  @test irfft(spectrum(rfft(samples(x9)), 1000; onesided=true, n=9)) ≈ samples(x9)
  @test_throws ArgumentError spectrum(samples(X), 1000; n=64)
  @test SignalAnalysis._spectruminfo(spectrum([1.0 + 0im], 1000; onesided=true)).n == 1
  @test domain(spectrum([1.0 + 0im], 1000; onesided=true)) == [0]
  @test_throws BoundsError padded(X)[2, 5]
  @test_throws ArgumentError spectrum(samples(R), 1000; onesided=true, n=66)

  xm = signal(randn(rng, ComplexF64, 16, 2), 1000)
  Xm = fft(xm)
  @test size(Xm) == (16, 2)
  @test Xm ≈ fft(samples(xm), 1)
  @test fft(xm, 1) ≈ Xm
  @test fft(xm, (1,)) ≈ Xm
  @test fft(xm, 1:1) ≈ Xm
  @test_throws ArgumentError fft(xm, 2)
  @test_throws ArgumentError fft(xm, 1:2)
  @test_throws ArgumentError fft(xm, (1, 2))
  @test ifft(Xm) ≈ samples(xm)
  @test fftshift(Xm) ≈ fftshift(samples(Xm), 1)
  @test domain(Xm) ≈ (0:15) .* (1000 / 16)
  @test Xm[:, 2] isa SignalAnalysis.SampledSpectrum
  @test domain(Xm[3:5, 1]) ≈ domain(Xm)[3:5]
  @test Xm[1:3] isa Vector{ComplexF64}
  @test Xm[2, :] isa Vector{ComplexF64}
  @test ifft(padded(Xm[3:5, :])) ≈ ifft([zeros(2, 2); samples(Xm)[3:5, :]; zeros(11, 2)], 1)
  @test padded(Xm)[0, 2] == Xm[16, 2]

  xs = signal(randn(rng, 32, 3), 1000)
  Xs = fft(xs)
  for A ∈ (xs, Xs), d ∈ (1, 2)
    for r ∈ (sum(A; dims=d), sum(abs2, A; dims=d), prod(A; dims=d), maximum(abs, A; dims=d),
             minimum(abs, A; dims=d), reduce(+, A; dims=d), mapreduce(abs, +, A; dims=d),
             count(z -> abs(z) > 1, A; dims=d), any(z -> abs(z) > 1, A; dims=d),
             first(findmax(abs, A; dims=d)), first(findmin(abs, A; dims=d)),
             mean(A; dims=d), mean(abs2, A; dims=d), var(A; dims=d), std(A; dims=d), median(abs.(A); dims=d))
      @test !(r isa SignalAnalysis.MetaArray)
    end
    @test sum(A; dims=d) ≈ sum(samples(A); dims=d)
    @test median(abs.(A); dims=d) ≈ median(abs.(samples(A)); dims=d)
  end
  @test sum(xs) ≈ sum(samples(xs))
  d = 2
  @test @inferred(sum(xs; dims=d)) isa Matrix{Float64}
  @test @inferred(mean(abs2, Xs; dims=d)) isa Matrix{Float64}

  @test_throws ArgumentError fft(xc) .* fft(signal(randn(rng, ComplexF64, 64), 2000))
  @test_throws ArgumentError X[1:4] .+ X[5:8]
  @test X[1:4] .+ samples(X[5:8]) ≈ samples(X)[1:4] .+ samples(X)[5:8]
  @test domain(X[1:4] .+ samples(X[5:8])) == domain(X[1:4])
  @test domain(samples(X[5:8]) .+ X[1:4]) == domain(X[1:4])
  @test_throws ArgumentError X[1:5] .* fft(signal(randn(rng, ComplexF64, 10), 1000))[1:5]
  @test_throws ArgumentError X[1:33] .* rfft(real(xc))
  @test_throws ArgumentError X .* xc
  @test_throws ArgumentError xc .* X
  @test_throws ArgumentError xc .+ signal(randn(rng, ComplexF64, 64), 2000)
  @test (X .* X) isa SignalAnalysis.SampledSpectrum
  @test diff(X) isa Vector{ComplexF64}
  @test diff(X) ≈ diff(samples(X))
  @test diff(Xs; dims=1) isa Matrix{ComplexF64}
  R8 = rfft(signal(randn(rng, 8), 1000))
  P8 = padded(R8)
  @test SignalAnalysis._spectruminfo(P8[2:4]).onesided
  @test SignalAnalysis._spectruminfo(P8[1:5]).onesided
  @test !SignalAnalysis._spectruminfo(P8[-2:2]).onesided
  @test !SignalAnalysis._spectruminfo(P8[5:7]).onesided
  @test domain(P8[-2:2]) ≈ (-3:1) .* 125
  @test ifft(padded(P8[-2:2])) ≈ ifft([P8[1:2]; zeros(3); P8[-2:0]])
  @test framerate(circconv(xr, xr)) == 1000

  @test fftfreq(xr) == fftfreq(64, 1000)
  @test fftfreq(256, xr) == fftfreq(256, 1000)
  @test fftfreq(xr[1:16]) == fftfreq(16, 1000)
  @test fftfreq(xm) == fftfreq(16, 1000)

  x = signal([1.0, 2.0, 3.0, 2.0, 1.0], 10.0)
  @test x.(domain(x)) == samples(x)
  @test x(domain(x)) == samples(x)
  @test x(time(1:5, x)) == samples(x)
  @test x(0.2) == x(200ms) == x(1//5) == 3.0
  @test x(-0.1) == 0 && x(0.5) == 0
  @test x(-10.0) == 0 && x(10.0) == 0
  @test x(0.45) != 0
  @test x(0.15) > 2.5
  @test x([0.15, 0.25]) == [x(0.15), x(0.25)]
  @test x(0.15, 1) == x(0.15)
  @test_throws BoundsError x(0.15, 2)
  @test_throws MethodError x(100ms:200ms)
  @test padded(x; fill=1.0)(-5.05) ≈ 1 atol=1e-3
  @test padded(x; fill=1.0)(-0.1) == 1
  @test isnan(x(NaN)) && isnan(x(NaN, 1))
  @test x([0.1, NaN])[1] == x(0.1) && isnan(x([0.1, NaN])[2])
  @test x(Inf) == 0 && x(-Inf) == 0
  @test padded(x; fill=1.0)(Inf) == 1 && padded(x; fill=1.0)(-Inf) == 1
  @test signal(ComplexF64[1, 2, 3], 10.0)(NaN) === complex(NaN, NaN)
  @test @inferred(x(NaN)) isa Float64
  y = signal([1.0 4.0; 2.0 5.0; 3.0 6.0], 10.0)
  @test y(0.1) == [2.0, 5.0]
  @test y(0.15, 2) == y(0.15)[2]
  @test y([0.0, 0.15]) == [y(0.0)'; y(0.15)']
  @test y([0.0, 0.15], 1) == y([0.0, 0.15])[:, 1]
  @test_throws BoundsError y(0.1, 3)
  x = signal(sin.(2π * 300 * (0:1999) / 1000), 1000)
  t = 0.5 .+ 0.9 .* rand(rng, 100)
  @test maximum(abs, x(t) .- sin.(2π * 300 * t)) < 2e-3
  @test x(t .* 𝓈) == x(t)
  @test x(t)[1] isa Float64
  @test signal(Float32.(samples(x)), 1000)(0.5) isa Float32
  @test signal(ComplexF32.(samples(x)), 1000)(0.5) isa ComplexF32
  @test signal(collect(1:10), 1000)(0.0015) isa Float64
  @test @inferred(x(0.5)) isa Float64
  @test @inferred(x(0.5, 1)) isa Float64
  @test @inferred(x(t)) isa Vector{Float64}
  @test @inferred(y(0.15)) isa Vector{Float64}
  @test @inferred(y(0.15, 1)) isa Float64
  @test @inferred(y([0.0, 0.15])) isa Matrix{Float64}
  @test @inferred(y([0.0, 0.15], 2)) isa Vector{Float64}

end

function test_generate()

  x = cw(5000, 0.2, 44100)
  @test nframes(x) == 8820
  @test nchannels(x) == 1
  @test framerate(x) == 44100
  @test isanalytic(x)
  @test abs.(x) ≈ ones(8820)
  @test mean(ifrequency(x)) ≈ 5000

  x1 = cw(-5000, 0.2, 44100)
  @test samples(x) .* samples(x1) ≈ ones(8820)
  @test x .* x1 ≈ ones(8820)

  x1 = cw(5kHz, 200ms, 44.1kHz)
  @test samples(x1) ≈ samples(x)
  @test framerate(x1) == framerate(x)

  x1 = cw(5kHz, 200ms, 44.1kHz; window=(tukey, 0.05))
  @test nframes(x1) == 8820
  @test nchannels(x1) == 1
  @test framerate(x1) == 44100
  @test isanalytic(x1)
  @test energy(x1) < energy(x)
  @test abs(x1[1]) < abs(x1[2]) < 1
  @test abs(x1[end]) < abs(x1[end-1]) < 1

  x2 = cw(5kHz, 200ms, 44.1kHz; window=hamming)
  @test nframes(x2) == 8820
  @test nchannels(x2) == 1
  @test framerate(x2) == 44100
  @test isanalytic(x2)
  @test energy(x2) < energy(x1)
  @test abs(x2[1]) < abs(x2[2]) < 1
  @test abs(x2[end]) < abs(x2[end-1]) < 1

  x1 = cw(5kHz, 200ms, 44.1kHz; phase=90°)
  @test nframes(x1) == 8820
  @test nchannels(x1) == 1
  @test framerate(x1) == 44100
  @test isanalytic(x1)
  @test energy(x1) ≈ energy(x)
  @test samples(x1) .* -1im ≈ samples(x)

  x = chirp(5kHz, 7kHz, 100ms, 44.1kHz)
  @test nframes(x) == 4410
  @test nchannels(x) == 1
  @test framerate(x) == 44100
  @test isanalytic(x)
  @test abs.(x) ≈ ones(4410)

  x3 = ifrequency(x)
  @test x3[2] ≈ 5000 atol=1
  @test x3[end-1] ≈ 7000 atol=1

  x1 = chirp(7kHz, 5kHz, 100ms, 44.1kHz)
  @test nframes(x) == 4410
  @test nchannels(x) == 1
  @test framerate(x) == 44100
  @test isanalytic(x)
  @test abs.(x) ≈ ones(4410)

  x1 = ifrequency(x1)
  @test x1[3] ≈ 7000 atol=10
  @test x1[end-2] ≈ 5000 atol=10

  x1 = chirp(5kHz, 7kHz, 100ms, 44.1kHz; shape=:hyperbolic, window=(tukey,0.05))
  @test nframes(x1) == 4410
  @test nchannels(x1) == 1
  @test framerate(x1) == 44100
  @test isanalytic(x1)
  @test energy(x1) < energy(x)
  @test abs(x1[1]) < abs(x1[2]) < 1
  @test abs(x1[end]) < abs(x1[end-1]) < 1

  x2 = ifrequency(x1)
  @test x2[3] ≈ 5000 atol=10
  @test x2[2205] < x3[2205]
  @test x2[end-2] ≈ 7000 atol=10

  x2 = chirp(5kHz, 7kHz, 100ms, 44.1kHz; phase=45°, window=hamming)
  @test nframes(x2) == 4410
  @test nchannels(x2) == 1
  @test framerate(x2) == 44100
  @test isanalytic(x2)
  @test energy(x2) < energy(x1)
  @test abs(x2[1]) < abs(x2[2]) < 1
  @test abs(x2[end]) < abs(x2[end-1]) < 1

  x2 = chirp(5kHz, 7kHz, 100ms, 44.1kHz; phase=90°)
  @test nframes(x2) == 4410
  @test nchannels(x2) == 1
  @test framerate(x2) == 44100
  @test isanalytic(x2)
  @test energy(x2) ≈ energy(x)
  @test samples(x2) .* -1im ≈ samples(x)

  x1 = chirp(7kHz, 5kHz, 100ms, 44.1kHz; shape=:hyperbolic)
  @test nframes(x1) == 4410
  @test nchannels(x1) == 1
  @test framerate(x1) == 44100
  @test isanalytic(x1)

  x2 = ifrequency(x1)
  @test x2[2] ≈ 7000 atol=1
  @test x2[end-1] ≈ 5000 atol=1

end

function test_basic()

  @test 3dB ≈ 10^0.3
  @test 3dBa ≈ 10^0.15
  @test all(n -> isdefined(SignalAnalysis, n), names(SignalAnalysis))
  @test all(n -> n ∈ names(SignalAnalysis), (:𝓈, :ms, :Hz, :kHz, :°, :dB, :dBa))
  @test !any(n -> n ∈ names(SignalAnalysis), (:s, :rad, :frames, :kframes, :Units))
  @test SignalAnalysis.Units.s === 𝓈

  x1 = signal(randn(rng, 8000), 1000)
  x2 = signal(randn(rng, (8000,2)), 1000)

  @test energy(x1) isa Real
  @test energy(x1) ≈ sum(abs2, x1)/1000
  @test energy(samples(x1)) isa Real
  @test energy(samples(x1)) ≈ 1000*energy(x1)
  @test energy(samples(x1); fs=1000) ≈ energy(x1)

  @test size(energy(x2)) == (2,)
  @test energy(x2) ≈ [energy(x2[:,1]), energy(x2[:,2])]
  @test energy(samples(x2)) ≈ 1000*energy(x2)
  @test energy(samples(x2); fs=1000) ≈ energy(x2)

  x1 = signal(vcat(ones(8000), zeros(4000)), 1000)
  x2 = signal(ones((8000,2)), 1000)

  @test meantime(x1) ≈ 4 atol=0.01
  @test meantime(samples(x1); fs=1000) ≈ 4 atol=0.01
  @test meantime(x2) ≈ [4, 4] atol=0.01
  @test meantime(samples(x2); fs=1000) ≈ [4, 4] atol=0.01

  @test rmsduration(x1) ≈ 2.3094 atol=0.01
  @test rmsduration(samples(x1); fs=1000) ≈ 2.3094 atol=0.01
  @test rmsduration(x2) ≈ [2.3094, 2.3094] atol=0.01
  @test rmsduration(samples(x2); fs=1000) ≈ [2.3094, 2.3094] atol=0.01

  x1 = cw(5000, 0.2, 44100)
  x2 = [x1 x1]
  @test mean(ifrequency(x1)) ≈ 5000
  @test eltype(ifrequency(x1)) == Float64
  @test eltype(ifrequency(Float32.(real(x1)))) == Float32
  @test meanfrequency(x1) ≈ 5000 atol=100
  @test dropdims(mean(ifrequency(x2); dims=1); dims=1) ≈ [5000, 5000]
  @test meanfrequency(x2) ≈ [5000, 5000] atol=100

  x1 = chirp(5kHz, 7kHz, 100ms, 44.1kHz)
  x2 = [x1 chirp(7kHz, 5kHz, 100ms, 44.1kHz)]
  @test meanfrequency(x1) ≈ 6000 atol=100
  @test meanfrequency(x2) ≈ [6000, 6000] atol=100*√2
  @test rmsbandwidth(x1) ≈ 577.35 atol=100
  @test rmsbandwidth(x2) ≈ [577.35, 577.35]  atol=100

end

function test_dsp()

  x = 1 .+ randn(rng, 100000)

  f = fir(127, 0, 5kHz; fs=44.1kHz)
  @test length(f) == 127
  y = filt(f, 1, x)
  @test energy(y) < energy(x)*2/3
  @test mean(y) ≈ mean(x) atol=0.1

  f = fir(127, 15kHz; fs=44.1kHz)
  @test length(f) == 127
  y = filt(f, 1, x)
  @test energy(y) < energy(x)/2
  @test mean(y) ≈ 0 atol=0.01

  f = fir(127, 5kHz, 10kHz; fs=44.1kHz)
  @test length(f) == 127
  y = filt(f, 1, x)
  @test energy(y) < energy(x)/2
  @test mean(y) ≈ 0 atol=0.01

  gain(f, freq, fs) = abs(only(DSP.freqresp(f, [2π * inHz(freq) / fs])))
  gain(f::AbstractVector, freq, fs) = gain(PolynomialRatio(f, [1.0]), freq, fs)

  f = fir(127, 5kHz, 10kHz; fs=44.1kHz, bandstop=true)
  @test length(f) == 127
  @test gain(f, 7.5kHz, 44100) < 0.01
  @test gain(f, 0, 44100) ≈ 1 atol=0.01
  @test gain(f, 15kHz, 44100) ≈ 1 atol=0.01
  @test_throws ArgumentError fir(128, 5kHz, 10kHz; fs=44.1kHz, bandstop=true)
  @test_throws ArgumentError fir(127, 0, 5kHz; fs=44.1kHz, bandstop=true)
  @test_throws ArgumentError fir(127, 5kHz; fs=44.1kHz, bandstop=true)

  f = fir(FIRWindow(hamming(63)), 0, 5kHz; fs=44.1kHz)
  @test length(f) == 63
  @test f ≈ digitalfilter(Lowpass(10/44.1), FIRWindow(hamming(63)))
  f = fir(FIRWindow(; transitionwidth=0.05, attenuation=60), 0, 5kHz; fs=44.1kHz)
  @test gain(f, 0, 44100) ≈ 1 atol=0.01
  @test gain(f, 10kHz, 44100) < 0.01
  f = @test_logs (:warn, r"deprecated") match_mode=:any fir(127, 0, 5kHz; fs=44.1kHz, method=FIRWindow(hamming(63)))
  @test length(f) == 63

  f = iir(4, 0, 5kHz; fs=44.1kHz)
  @test f isa SecondOrderSections
  ω = range(0, π; length=64)
  @test DSP.freqresp(f, ω) ≈ DSP.freqresp(digitalfilter(Lowpass(10/44.1), Butterworth(4)), ω)
  @test gain(f, 5kHz, 44100) ≈ 1/√2 atol=1e-6
  @test gain(f, 0, 44100) ≈ 1 atol=1e-6
  @test gain(f, 15kHz, 44100) < 0.01
  f = iir(4, 15kHz; fs=44.1kHz)
  @test gain(f, 15kHz, 44100) ≈ 1/√2 atol=1e-6
  @test gain(f, 5kHz, 44100) < 0.01
  f = iir(Chebyshev1(4, 1), 5kHz, 10kHz; fs=44.1kHz)
  @test gain(f, 7.5kHz, 44100) ≈ 1 atol=0.15
  @test gain(f, 0, 44100) < 0.01
  @test gain(f, 15kHz, 44100) < 0.01
  f = iir(Elliptic(4, 0.5, 40), 5kHz, 10kHz; fs=44.1kHz, bandstop=true)
  @test gain(f, 7.5kHz, 44100) < 0.011
  @test gain(f, 0, 44100) ≈ 1 atol=0.06
  @test gain(f, 15kHz, 44100) ≈ 1 atol=0.06
  @test_throws ArgumentError iir(4, 0, 5kHz; fs=44.1kHz, bandstop=true)
  y = filt(iir(4, 0, 5kHz; fs=44.1kHz), signal(x, 44.1kHz))
  @test framerate(y) == 44100
  @test mean(y) ≈ mean(x) atol=0.1
  @test framerate(filtfilt(iir(4, 0, 5kHz; fs=44.1kHz), signal(x, 44.1kHz))) == 44100

  @test mean(removedc(x)) ≈ 0 atol=0.01
  @test mean(x) ≈ 1 atol=0.01
  x1 = removedc(x)
  @test removedc!(x) === x
  @test x == x1
  @test mean(x) ≈ 0 atol=0.01

  x = randn(rng, 100000) .* (1 .+ sin.(2π*50 .* (1:100000)./44100))
  x = signal(x, 44.1kHz)
  y = demon(x)
  @test length(y) == 400
  @test meanfrequency(y) ≈ 50 atol=10
  y = demon(x; method=:mean)
  @test length(y) == 400
  @test meanfrequency(y) ≈ 50 atol=10
  y = demon(x; method=:fir)
  @test length(y) == 400
  @test meanfrequency(y) ≈ 50 atol=10
  y = demon(samples(x); fs=framerate(x))
  @test length(y) == 400
  @test meanfrequency(y) ≈ 50 atol=10

  x = randn(rng, 100000,2) .* (1 .+ sin.(2π*50 .* (1:100000)./44100))
  x = signal(x, 44.1kHz)
  y = demon(x)
  @test size(y) == (400, 2)
  @test meanfrequency(y) ≈ [50, 50] atol=10*√2
  y = demon(x; method=:mean)
  @test size(y) == (400, 2)
  @test meanfrequency(y) ≈ [50, 50] atol=10*√2
  y = demon(x; method=:fir)
  @test size(y) == (400, 2)
  @test meanfrequency(y) ≈ [50, 50] atol=10*√2
  y = demon(samples(x); fs=framerate(x))
  @test size(y) == (400, 2)
  @test meanfrequency(y) ≈ [50, 50] atol=10*√2

  x = signal(2*round.(Int,rand(rng, 1000)).-1 + 1im*(2*round.(Int,rand(rng, 1000)).-1), 100)/√2
  y = upconvert(x, 10, 100)
  @test framerate(y) == 1000
  @test rms(y[100:end-100])*sqrt(10) ≈ 1.0 atol=0.01
  @test meanfrequency(y) ≈ 100.0 atol=5.0
  z = downconvert(y, 10, 100)[12:end-11]
  @test framerate(z) == 100
  @test amp2db(rms(x-z)/rms(z)) < -40.0

  x = signal(2*round.(Int,rand(rng, 1000,2)).-1 + 1im*(2*round.(Int,rand(rng, 1000,2)).-1), 100)/√2
  y = upconvert(x, 10, 100)
  @test nchannels(y) == 2
  @test framerate(y) == 1000
  @test rms(y[100:end-100,1])*sqrt(10) ≈ 1.0 atol=0.01
  @test rms(y[100:end-100,2])*sqrt(10) ≈ 1.0 atol=0.01
  @test meanfrequency(y) ≈ [100.0, 100.0] atol=5.0
  z = downconvert(y, 10, 100)[12:end-11,:]
  @test nchannels(z) == 2
  @test framerate(z) == 100
  @test amp2db(rms(x-z)/rms(z)) < -40.0

  x = x[:,1:1]
  y = upconvert(x, 10, 100)
  @test nchannels(y) == 1
  @test framerate(y) == 1000
  @test y isa AbstractMatrix
  z = downconvert(y, 10, 100)[12:end-11,:]
  @test nchannels(z) == 1
  @test framerate(z) == 100
  @test z isa AbstractMatrix

  x = signal(rand(rng, [-1,1], 1000), 1000.0)
  @test upconvert(x, 8, 2000.0) == upconvert(complex.(x), 8, 2000.0)
  x = signal(rand(rng, [-1,1], 1000, 2), 1000.0)
  @test upconvert(x, 8, 2000.0) == upconvert(complex.(x), 8, 2000.0)
  rng1 = StableRNG(1)
  x = signal(randn(rng1, ComplexF64, 1000), 8000.0)
  @test upconvert(samples(x), 1, 1000.0; fs=8000.0) == upconvert(x, 1, 1000.0)
  x = signal(randn(rng1, 4096), 8000.0)
  @test downconvert(x, 4, 1000.0, nothing) isa AbstractVector
  @test downconvert(x, 4, 1000.0, nothing) == downconvert(x, 1, 1000.0)[1:4:end]
  @test framerate(downconvert(x, 4, 1000.0, nothing)) == 2000
  @test downconvert([x x], 4, 1000.0, nothing) isa AbstractMatrix
  @inferred downconvert(x, 4, 1000.0)
  @inferred downconvert([x x], 4, 1000.0)
  @inferred resample(x, 3//2)

  t = (0:63999) ./ 8000
  for (fm, a) ∈ ((100.0, 0.95), (400.0, 0.0))
    x = signal(randn(rng1, 64000) .* (1 .+ 0.8 .* sin.(2π * fm .* t)), 8000.0)
    y = demon(x; downsample=16, method=:fir)
    @test framerate(y) == 500
    @test 2 * abs(goertzel(y, 100.0)) / length(y) ≈ a atol=0.05
  end

  x = rcosfir(0.25, 10)
  @test length(x) == 221
  @test x[1:10:end] ≈ vcat(zeros(11), 0.326598866403003, zeros(11))
  @test sum(x.^2) ≈ 1.0

  x = rrcosfir(0.25, 10)
  @test length(x) == 221
  y = conv(x, x)[1:10:end]
  @test y ≈ vcat(zeros(22), 1.0, zeros(22)) atol=0.01
  @test sum(x.^2) ≈ 1.0

  x = rand(rng, 256)
  y = rand(rng, 256)
  @test circcorr(x) ≈ circconv(conj.(circshift(reverse(x), 1)), x)
  @test circcorr(x, y) ≈ circconv(conj.(circshift(reverse(x), 1)), y)
  @test circconv(x, y) ≈ circconv(y, x)

  x = rand(rng, ComplexF64, 256)
  y = rand(rng, ComplexF64, 256)
  @test circcorr(x) ≈ circconv(conj.(circshift(reverse(x), 1)), x)
  @test circcorr(x, y) ≈ circconv(conj.(circshift(reverse(x), 1)), y)
  @test circconv(x, y) ≈ circconv(y, x)

  for j ∈ 2:10
    x = mseq(j)
    @test x isa Array{Float64}
    @test length(x) == 2^j-1
    @test all(abs.(x) .== 1)
    y = circcorr(x)
    @test y[1] ≈ length(x)
    @test all(y[2:end] .≈ -1)
    x = gmseq(j)
    @test x isa Array{ComplexF64}
    @test length(x) == 2^j-1
    @test all(abs.(x) .== 1)
    y = circcorr(x)
    @test y[1] ≈ length(x)
    @test rms(y[2:end]) ≈ 0 atol=1e-10
  end

  @test mseq((1,3)) == mseq(3)
  function shiftregister(taps)
    reg = ones(Int, maximum(taps))
    map(1:2^length(reg)-1) do _
      bit = reg[end]
      reg = [reduce(⊻, reg[collect(taps)]); reg[1:end-1]]
      2.0bit - 1.0
    end
  end
  @test mseq(8) == shiftregister((1,2,7,8))
  @test mseq(13) == shiftregister((9,10,12,13))
  @test mseq(15) == shiftregister((14,15))
  @test mseq((2,5)) == mseq([2,5]) == shiftregister((2,5))
  @test mseq((3,10)) == shiftregister((3,10))
  @test mseq(5.0) == mseq(5)
  x = mseq(18)
  @test length(x) == 2^18-1
  @test sum(x) == 1
  @test sum(x .* circshift(x, 1000)) == -1
  @test all(gmseq(3, 0) .== 1.0)

  for j ∈ [1,2,4,8]
    H = hadamard(j)
    @test H isa Matrix{Int}
    @test H' * H == 2^j * I(2^j)
    for i ∈ 0:2^j-1
      @test hadamard(i, j) == H[i+1,:]
    end
  end

  x = cw(10kHz, 0.1𝓈, 80kHz)
  @test abs(goertzel(x, 10kHz)) ≈ length(x) atol=1e-6
  @test abs(goertzel(x, 9kHz)) ≈ 0 atol=1e-6
  @test abs(goertzel(x, 11kHz)) ≈ 0 atol=1e-6
  @test abs.(goertzel(x, 10kHz, 512))[1:end-1] ≈ repeat([512.0], 15) atol=1e-6
  @test abs.(goertzel(x, 9375, 512))[1:end-1] ≈ repeat([0.0], 15) atol=1e-6
  x = hcat(cw(10kHz, 0.1𝓈, 80kHz), cw(11kHz, 0.1𝓈, 80kHz))
  @test abs.(goertzel(x, 10kHz)) ≈ [size(x,1), 0] atol=1e-6
  @test abs.(goertzel(x, 9kHz)) ≈ [0, 0] atol=1e-6
  @test abs.(goertzel(x, 11kHz)) ≈ [0, size(x,1)] atol=1e-6

  x = cw(1kHz, 1𝓈, 80kHz)
  x2 = x .+ 0.25*rand(rng, size(x)...) .+ 0.25im*rand(rng, size(x)...)
  e2 = √mean(abs2.(x[800:end] .- x2[800:end]))
  x3 = pll(x2, 1kHz)
  @test meanfrequency(x3[800:end]) ≈ meanfrequency(x[800:end]) atol=0.1
  e3 = √mean(abs2.(x[800:end] .- x3[800:end]))
  @test e2/e3 > 3

  t = (0:15999) / 16000
  for (a, f0) ∈ ((1.0, 1010.0), (1.0, 1100.0), (100.0, 1010.0), (0.01, 1010.0))
    x = signal(a .* cis.(2π * f0 * t .+ 0.3), 16kHz)
    y = pll(x, 1kHz)
    @test framerate(y) == 16000
    @test samples(y)[end-3999:end] ≈ cis.(2π * f0 * t[end-3999:end] .+ 0.3) atol=1e-3
  end
  x = signal(hcat(cis.(2π * 1010 * t), 5 .* cis.(2π * 990 * t)), 16kHz)
  y = pll(x, 1kHz)
  @test size(y) == size(x)
  @test samples(y)[end-3999:end, :] ≈ samples(x)[end-3999:end, :] ./ [1 5] atol=1e-3
  @test samples(pll(signal(zeros(ComplexF64, 100), 16kHz), 1kHz)) ≈ cis.(2π * 1000 * t[1:100])
  @test eltype(pll(signal(randn(StableRNG(1), Float32, 100), 16kHz), 1kHz)) == ComplexF32
  @test eltype(pll(signal(randn(StableRNG(1), 100), 16kHz), 1kHz)) == ComplexF64

  x = cw(7kHz, 1𝓈, 44.1kHz)
  f = fir(127, 5kHz, 10kHz; fs=44.1kHz)
  x1 = filt(f, x)
  @test framerate(x1) == framerate(x)
  x1 = filt(f, 1, x)
  @test framerate(x1) == framerate(x)
  x1 = filtfilt(f, x)
  @test framerate(x1) == framerate(x)
  x1 = filtfilt(f, [1.0], x)
  @test framerate(x1) == framerate(x)
  @test x1 ≈ filtfilt(f, x)
  x1 = filtfilt(PolynomialRatio(f, [1.0]), x)
  @test framerate(x1) == framerate(x)
  @test x1 ≈ filtfilt(f, x)
  x1 = filtfilt(f, [1.0], [x x])
  @test framerate(x1) == framerate(x)
  @test size(x1) == (nframes(x), 2)

  x = signal(cos.(2π * 10000 .* (0:19999) ./ 96000), 96000)
  x1 = filtfilt(fir(255, 5kHz, 15kHz; fs=96kHz), x)
  @test framerate(x1) == framerate(x)
  @test x1[3000:17000] ≈ x[3000:17000] atol=1e-9

  x = cw(7kHz, 1𝓈, 44.1kHz)
  x1 = resample(x, 3//2)
  @test framerate(x1) == 3 * framerate(x) / 2
  x1 = resample(x, 3//2, [1,1,1])
  @test framerate(x1) == 3 * framerate(x) / 2
  x1 = resample([x x], 3//2)
  @test framerate(x1) == 3 * framerate(x) / 2
  x1 = resample([x x], 3//2, [1,1,1])
  @test framerate(x1) == 3 * framerate(x) / 2

  x = signal(randn(rng, 100), 10kHz)
  x1 = signal(vcat(zeros(1000), x/2, zeros(1000)), 10kHz)
  x2 = mfilter(x, x1)
  @test !isanalytic(x2)
  @test argmax(abs.(x2)) == 1001

  x = analytic(signal(randn(rng, 100), 10kHz))
  x1 = signal(vcat(zeros(1000), x/2, zeros(1000)), 10kHz)
  x2 = mfilter(x, x1)
  @test isanalytic(x2)
  @test argmax(abs.(x2)) == 1001

  x = analytic(signal(randn(rng, 100), 10kHz))
  x1 = signal(randn(rng, 1000), 10kHz)
  x2 = mfilter(x, x1)
  @test isanalytic(x2)

  x = signal(randn(rng, 100), 10kHz)
  x1 = analytic(signal(randn(rng, 1000), 10kHz))
  x2 = mfilter(x, x1)
  @test isanalytic(x2)

  x = signal(randn(rng, 100), 10kHz)
  x1 = signal(randn(rng, 1000), 11kHz)
  @test_throws ArgumentError mfilter(x, x1)

  x = signal(randn(rng, 100), 10kHz)
  x1 = randn(rng, 1000)
  x2 = mfilter(x, x1)
  @test !isanalytic(x2)

  x = randn(rng, 100)
  x1 = signal(randn(rng, 1000), 10kHz)
  x2 = mfilter(x, x1)
  @test !isanalytic(x2)

  x = randn(rng, ComplexF64, 100)
  x1 = signal(randn(rng, 1000, 2), 10kHz)
  x2 = mfilter(x, x1)
  @test isanalytic(x2)
  @test nchannels(x2) == 2

  onesideds = [true, false]
  nfft = 256
  windows = [nothing, rect, tukey(nfft, 0.5), hanning, hamming]
  noverlaps = [0, 0, (15*nfft)÷16, (5*nfft)÷6, (5*nfft)÷6]
  for onesided in onesideds
    if onesided === true
      x = randn(rng, 96000)
    else
      x = randn(rng, 96000) + im .* randn(rng, 96000)
    end
    for (window, noverlap) in zip(windows, noverlaps)
      xstft = stft(x, nfft, noverlap; window=window, onesided=onesided)
      outputtype = isreal(x) ? Real : Complex
      x̂ = istft(outputtype, xstft; nfft=nfft, noverlap=noverlap, window=window)
      outputtype === Complex && (@test x̂ == istft(xstft; nfft=nfft, noverlap=noverlap, window=window))
      @test rms(x[nfft:length(x̂)-nfft]-x̂[nfft:end-nfft]) / rms(x[nfft:length(x̂)-nfft]) ≈ 0. atol=0.001
    end
  end

  fs = 9600
  hpf = fir(9, 1000; fs=fs)
  x = filtfilt(hpf, randn(rng, 96000))
  y = 0.1 .* real(chirp(500, 1000, 1.0, fs))
  x[9600+1:2*9600] .+= y
  nfft = 256
  noverlap = 0
  x̃ = whiten(x; nfft=nfft, noverlap=noverlap, window=nothing)
  ỹ = x̃[9600+1:2*9600]
  @test cor(y, ỹ) > 0.3
  x̃ = whiten(x; nfft=nfft, noverlap=noverlap, window=nothing, γ=0.)
  @test rms(x[1:length(x̃)] - x̃) / rms(x[1:length(x̃)]) ≈ 0. atol=0.0001

  x = chirp(1000, 5000, 0.1, 40960; window=(tukey, 0.05))
  x4 = resample(x, 4)
  y4 = samerateas(x4, zeros(32768))
  y4[128:127+length(x4)] = real(x4)          # time 0.000775s, index 32.75
  y4[254:253+length(x4)] += -0.8 * real(x4)  # time 0.001544s, index 64.25
  y4[513:512+length(x4)] += 0.6 * real(x4)   # time 0.003125s, index 129.0
  y = resample(y4, 1//4)

  z = compose(real(x), time([32.75, 64.25, 129.0], x), [1.0, -0.8, 0.6]; duration=duration(y))
  @test pow2db(energy(y - z)/ energy(y)) < -40.0
  z = compose(x, time([32.75, 64.25, 129.0], x), [1.0, -0.8, 0.6]; duration=duration(y)) |> real
  @test pow2db(energy(y - z)/ energy(y)) < -40.0
  z = compose(x, [-0.5, 0.5], [1.0, 1.0]; duration=0.3)
  @test energy(z) ≈ 0.0
  z = compose(x, [-0.05, 0.25], [1.0, 1.0]; duration=0.3)
  @test energy(z) ≈ energy(x)

  y .+= 0.1 * randn(rng, length(y))
  t, a, m = findsignal(x, y, 3; finetune=0)
  @test t ≈ [0.000775, 0.001544, 0.003125] atol=1e-5
  @test real(a) / real(a[1]) ≈ [1.0, -0.8, 0.6] atol=1e-2
  @test length(m) == 0
  t, a, m = findsignal(x, y, 3; mfo=true)
  @test t ≈ [0.000775, 0.001544, 0.003125] atol=1e-5
  @test real(a) / real(a[1]) ≈ [1.0, -0.8, 0.6] atol=1e-2
  @test length(m) > 0

  y = compose(real(x), time([32.75, 64.25, 129.0], x), [0.8, -0.7, 1.0]; duration=0.2)
  t, a, m = findsignal(x, y, 3; finetune=0)
  @test t ≈ [0.000775, 0.001544, 0.003125] atol=1e-5
  @test real(a) / real(a[3]) ≈ [0.8, -0.7, 1.0] atol=1e-2

  for ft ∈ (0, 2), kwargs ∈ ((prominence=1.1,), (prominence=1.1, mfo=true))
    t, a, m = findsignal(x, y, 3; finetune=ft, kwargs...)
    @test t == Float64[]
    @test a == ComplexF64[]
    @test length(m) == (get(kwargs, :mfo, false) ? length(y) : 0)
  end
  t, a, m = findsignal(x, y, 0)
  @test isempty(t) && isempty(a) && isempty(m)
  @inferred findsignal(x, y, 3; prominence=1.1)

  @test delay!([1,2,3,4], -1) == [2,3,4,0]
  @test delay!([1,2,3,4], 1) == [0,1,2,3]

  pulse = exp.(-((-8:8) ./ 2.5) .^ 2)
  x = signal(vcat(zeros(128), pulse, zeros(128)), 100.0)
  y = copy(samples(x))
  delay!(x, 1)
  @test samples(x) == circshift(y, 1)
  delay!(x, -33.0)
  @test samples(x) == circshift(y, -32)
  delay!(x, 10.7)
  delay!(x, 21.3)
  @test samples(x) ≈ y atol=1e-3

  x = signal(vcat(zeros(128), [1.0, 2.0, 3.0, 2.0, 1.0], zeros(128)), 100.0)
  y = copy(samples(x))
  delay!(x, 0.1𝓈)
  delay!(x, -10)
  @test samples(x) ≈ y atol=1e-3

  x = signal(vcat(zeros(128), ComplexF64.(pulse), zeros(128)), 100.0)
  y = copy(samples(x))
  delay!(x, 1)
  @test samples(x) == circshift(y, 1)
  delay!(x, -33.0)
  @test samples(x) == circshift(y, -32)
  delay!(x, 10.7)
  delay!(x, 21.3)
  @test samples(x) ≈ y atol=1e-3

  x = signal(vcat(zeros(128), ComplexF64[1.0, 2.0, 3.0, 2.0, 1.0], zeros(128)), 100.0)
  y = copy(samples(x))
  delay!(x, 0.1𝓈)
  delay!(x, -10)
  @test samples(x) ≈ y atol=1e-3

  x = signal(vcat(zeros(ComplexF32, 128), ComplexF32.(pulse), zeros(ComplexF32, 128)), 100.0)
  y = copy(samples(x))
  delay!(x, 1)
  @test samples(x) == circshift(y, 1)
  delay!(x, -33.0)
  @test samples(x) == circshift(y, -32)
  delay!(x, 10.7)
  delay!(x, 21.3)
  @test samples(x) ≈ y atol=1e-3

  x = signal(vcat(zeros(ComplexF32, 128), ComplexF32[1.0, 2.0, 3.0, 2.0, 1.0], zeros(ComplexF32, 128)), 100.0)
  y = copy(samples(x))
  delay!(x, 0.1𝓈)
  delay!(x, -10)
  @test samples(x) ≈ y atol=1e-3

  x = signal(Float64[1,2,3,4,5,6,7,0],3)
  y = copy(samples(x))
  delay!(x, 0.9999999)
  delay!(x, -0.9999999)
  @test samples(x) ≈ y atol=1e-3

  x = signal(randn(rng, 500, 3), 1000)
  y = delay(x, 3.7)
  @test samples(y) ≈ x((0:499) ./ 1000 .- 0.0037)
  @test delay(x, 3.7ms) ≈ y
  @test delay(x, 3)[4:end, :] == x[1:end-3, :]
  @test all(delay(x, 3)[1:3, :] .== 0)
  @test delay(x, -3.7) ≈ x((0:499) ./ 1000 .+ 0.0037)
  @test all(delay(x, 600.5) .== 0)
  @test all(delay(x, Inf) .== 0) && all(delay(x, -Inf) .== 0)
  @test all(isnan, delay(x, NaN))
  @test all(z -> isnan(real(z)) && isnan(imag(z)), delay(complex.(x), NaN))
  x = signal(randn(rng, Float32, 100), 10)
  @test @inferred(delay(x, 0.5)) isa typeof(x)

  x = rand(rng, ComplexF64, 4096)
  @test vec(dzt(x, length(x))) == x
  @test dzt(x, 1) ≈ fft(x) / sqrt(length(x))
  Zx = dzt(x, 64)
  @test Zx == dzt(x, 64, 64)
  @test idzt(Zx) ≈ x
  @test sum(abs2, x) ≈ sum(abs2, Zx)
  @test vec(sum(Zx; dims=1)) / sqrt(64) ≈ x[1:64]
  @test dzt(4.2x, 64) ≈ 4.2Zx
  @test abs.(dzt(circshift(x, 10), 64)) ≈ abs.(circshift(Zx, (0, 10)))
  y = rand(rng, ComplexF64, 4096)
  Zy = dzt(y, 64)
  @test vec(Zx)' * vec(Zy) ≈ x' * y
  @test dzt(4.2x + 2.7y, 64) ≈ 4.2Zx + 2.7Zy

  x = compose(mseq(12), [0.1, 0.2], [1.0, 0.7]; duration=1.0, fs=8000)
  x += 0.1 * randn(rng, size(x))
  t, a = decompose(mseq(12), x)
  @test t ≈ [0.1, 0.2]
  @test eltype(a) == Float64
  @test a ≈ [1.0, 0.7] atol=0.01
  t, a = decompose(mseq(12), x; refine=false)
  @test t ≈ [0.1, 0.2]
  @test eltype(a) == Float64
  @test a ≈ [1.0, 0.7] atol=0.01
  t, a = decompose(mseq(12), √2 * analytic(x))
  @test t ≈ [0.1, 0.2]
  @test eltype(a) == ComplexF64
  @test a ≈ [1.0, 0.7] atol=0.01
  t, a = decompose(ComplexF64.(mseq(12)), √2 * analytic(x), 2)
  @test t ≈ [0.1, 0.2]
  @test eltype(a) == ComplexF64
  @test a ≈ [1.0, 0.7] atol=0.1
  t, a, ndx = decompose(mseq(12), samples(x), 2)
  @test t ≈ [800.0, 1600.0]
  @test ndx == [801, 1601]
  @test a ≈ [1.0, 0.7] atol=0.01

end

function test_peaks()

  x = [0, 2, 0, 5, 1, 3, 0]
  @test peaks(x) == [2, 4, 6]
  @test peaks(x, 2) == [4, 6]
  @test peaks(x, 1) == [4]
  @test peaks(x, 0) == Int[]
  @test peaks(x, 10) == [2, 4, 6]
  @test peaks(x; prominence=2) == [2, 4, 6]
  @test peaks(x; prominence=2.5) == [4]
  @test peaks(x; minheight=3) == [4, 6]
  @test peaks(x; minheight=3.5) == [4]
  @test peaks(x; mingap=2) == [4]
  @test peaks(x, 1; mingap=1, minheight=1, prominence=1) == [4]
  @test peaks(-x) == [3, 5]
  @test peaks(signal(Float32.(x), 8000)) == [2, 4, 6]
  @test peaks(abs.(complex.(x))) == [2, 4, 6]

  @test peaks([0, 1, 3, 3, 3, 1, 0]) == [3]
  @test peaks([0, 2, 2, 3, 1, 0]) == [4]
  @test peaks([0, 2, 0, 1, 3, 3]) == [2]
  @test peaks([3, 3, 1, 0, 2, 0]) == [5]
  @test peaks([0, 2, 0, 2, 0]; mingap=2) == [2]
  @test peaks([5, 3, 1, 2, 4, 2, 1, 6]) == [5]
  @test peaks([0, 5, 1, 0, 0, 0, 3, 0]; mingap=3) == [2, 7]
  @test peaks([0, 5, 1, 0, 0, 3, 0, 0]; mingap=4) == [2]
  @test peaks([0, 1, NaN, 2, 0, 3, 1.0]) == [6]
  @test peaks([1, 2, 3, 4]) == Int[]
  @test peaks([1, 1, 1, 1]) == Int[]
  @test peaks(Float64[]) == Int[]
  @test peaks([1.0]) == Int[]
  @test_throws MethodError peaks(complex.(x))

  x = [0, 4, 1, 6, 2, 5, 3, 7, 0, 2, 0.5]
  @test peaks(x) == [2, 4, 6, 8, 10]
  @test [SignalAnalysis._prominence(x, i) for i ∈ peaks(x)] == [3, 4, 2, 7, 1.5]
  @test peaks(x; prominence=3) == [2, 4, 8]
  @test peaks(x; prominence=3.5) == [4, 8]

  t = (0:7999) ./ 8000
  x = signal((1 .- 0.5 .* t) .* sin.(2π * 10 .* t), 8000)
  @test time(peaks(x), x) ≈ 0.025 .+ 0.1 .* (0:9) atol=1e-3
  @test length(peaks(x; minheight=0.75)) == 5
  @test length(peaks(x; prominence=1.5)) == 4
  @test time(peaks(x, 1), x) ≈ [0.025] atol=1e-3
  @test time(peaks(x, 3), x) ≈ [0.025, 0.125, 0.225] atol=1e-3
  @inferred peaks(x)
  @inferred peaks(x, 3; mingap=2, prominence=0.1, minheight=0)

end

function test_rand()

  x = rand(rng, RedGaussian(100000))
  @test length(x) == 100000
  @test mean(x) ≈ 0 atol=1e-1
  @test std(x) ≈ 1 atol=1e-1
  x1 = 0
  x2 = 0
  for j ∈ 1:100
    x1 += abs2(sum(x .* cis.(2π*(100+j) .* (1:100000)./10000)))
    x2 += abs2(sum(x .* cis.(2π*(1000+j) .* (1:100000)./10000)))
  end
  @test 1 < log10(x1/x2) < 3

  x = rand(rng, PinkGaussian(100000))
  @test length(x) == 100000
  @test mean(x) ≈ 0 atol=1e-1
  @test std(x) ≈ 1 atol=1e-1
  x1 = 0
  x2 = 0
  for j ∈ 1:100
    x1 += abs2(sum(x .* cis.(2π*(100+j) .* (1:100000)./10000)))
    x2 += abs2(sum(x .* cis.(2π*(1000+j) .* (1:100000)./10000)))
  end
  @test 0 < log10(x1/x2) < 2

  types = [Float16, Float32, Float64]
  for t ∈ types
    @test eltype(rand(rng, RedGaussian(1000, one(t)))) == t
    @test eltype(rand(rng, PinkGaussian(1000, one(t)))) == t
  end

  for d ∈ (RedGaussian(1000), PinkGaussian(1000))
    @test length(d) == 1000
    @test length(rand(d)) == 1000
    @test size(rand(d, 3)) == (1000, 3)
    A = rand(rng, d, 3)
    @test size(A) == (1000, 3)
    @test std(A) ≈ 1 atol=2e-1
    @test A[:,1] != A[:,2]
    x = zeros(1000)
    @test Random.rand!(d, x) === x
    @test !any(iszero, x)
    @test Random.rand!(rng, d, x) === x
    @test std(x) ≈ 1 atol=2e-1
    B = zeros(1000, 3)
    @test Random.rand!(rng, d, B) === B
    @test B[:,1] != B[:,2]
  end

end

function test_array()

  c = 1500.0
  θ = range(0.0, π; length=181)
  sd1 = steering(0.0:1.0:5.0, c, θ)
  @test size(sd1) == (6, 181)
  @test sd1[:,1] ≈ (2.5:-1.0:-2.5)/c atol=1e-6
  @test sd1[:,91] ≈ zeros(6) atol=1e-6
  @test sd1[:,181] ≈ (-2.5:1.0:2.5)/c atol=1e-6
  sd2 = steering(-2.0:1.0:3.0, c, θ)
  @test sd1 == sd2
  sd2 = steering(vcat((0.0:1.0:5.0)', zeros(1,6)), c, θ)
  @test sd1 == sd2
  sd2 = steering(vcat((0.0:1.0:5.0)', zeros(2,6)), c, θ)
  @test sd1 == sd2
  @test eltype(steering(0f0:1f0:5f0, 1500f0, Float32.(θ))) == Float32
  @test steering(0f0:1f0:5f0, 1500f0, Float32.(θ)) ≈ sd1 atol=1e-6

  θ = range(0.0, 2π; length=9)
  rxpos = [-1.0 0.0 1.0 0.0; 0.0 1.0 0.0 -1.0]
  sd1 = steering(rxpos, c, θ)
  @test size(sd1) == (4, 9)
  @test sd1[:,1] ≈ [1.0, 0.0, -1.0, 0.0]/c atol=1e-6
  @test sd1[:,3] ≈ [0.0, -1.0, 0.0, 1.0]/c atol=1e-6
  @test sd1[:,5] ≈ -[1.0, 0.0, -1.0, 0.0]/c atol=1e-6
  @test sd1[:,7] ≈ -[0.0, -1.0, 0.0, 1.0]/c atol=1e-6
  @test sd1[1,4] ≈ sd1[2,4] atol=1e-6
  @test sd1[3,4] ≈ sd1[4,4] atol=1e-6
  @test sd1[3,4]-sd1[2,4] ≈ √2/c atol=1e-6

  θ = deg2rad.(1:360)
  fc = 500.0
  fs = 44100.0
  sd1 = steering(rxpos, c, θ)
  @test size(sd1) == (4, 360)
  x = cw(fc, 1.0, fs)
  x̄ = padded(x, 0; delay=round(Int, √2/c*fs))
  x4 = [x x x̄ x̄]
  bfo = beamform(x4, fc, 4096, sd1)
  @test argmax(bfo) == 135
  bfo = beamform(samples(x4), fc, 4096, sd1; fs=framerate(x4))
  @test argmax(bfo) == 135
  bfo = beamform(x4, fc, 4096, sd1; method=Bartlett())
  @test argmax(bfo) == 135
  bfo = beamform(x4 .+ 0.001*randn(rng, size(x4)), fc, 4096, sd1; method=Capon())
  @test argmax(bfo) == 135
  bfo = beamform(x4, fc, 4096, sd1; method=Capon(0.1))
  @test argmax(bfo) == 135
  bfo = beamform(x4, fc, 4096, sd1; method=Music())
  @test argmax(bfo) == 135
  bfo = beamform(x4, fc, 4096, sd1; method=Music(1))
  @test argmax(bfo) == 135
  y4 = goertzel(x4, fc, 4096)
  bfo = beamform(y4, fc, sd1)
  @test argmax(bfo) == 135
  bfo = beamform(x4, sd1)
  @test nchannels(bfo) == 360
  e = energy(bfo)
  @test argmax(e) == 135
  @test maximum(e) ≈ 16.0 atol=0.1
  @test meanfrequency(bfo[:,135]) ≈ fc atol=10.0

  x = randn(StableRNG(1), 200, 3)
  sd = [0.0 0.01 -0.02 1.0; 0.0 -0.03 0.005 -1.0; 0.0 0.0 0.02 0.0]
  δ = round.(Int, -sd .* 1000)
  y = [sum(checkbounds(Bool, x, n - δ[j, k], j) ? x[n - δ[j, k], j] : 0.0 for j ∈ 1:3) for n ∈ 1:200, k ∈ 1:4]
  @test samples(beamform(x, sd; fs=1000)) == y
  @test samples(beamform(signal(x, 1000), sd)) == y
  @test framerate(beamform(signal(x, 1000), sd)) == 1000
  @test samples(beamform(x[:, 1], sd[1:1, :]; fs=1000)) == [n - δ[1, k] ∈ 1:200 ? x[n - δ[1, k], 1] : 0.0 for n ∈ 1:200, k ∈ 1:4]
  @test samples(beamform(complex.(x), sd; fs=1000)) == complex.(y)
  @test samples(beamform(x, sd; fs=1000, threads=false)) == y
  @test samples(beamform(x, sd; fs=1000, threads=true)) == y
  x = randn(StableRNG(1), Float32, 20000, 4)
  sd = Float32.(steering(0.1 .* (0:3), 1500.0, range(0, π; length=61)))
  @test beamform(x, sd; fs=48000) == beamform(x, sd; fs=48000, threads=false)
  @test beamform(x, sd; fs=48000, threads=true) == beamform(x, sd; fs=48000, threads=false)
  @inferred beamform(x, sd; fs=48000)
  @inferred beamform(x, sd; fs=48000, threads=true)

end

function test_tfa()

  x = real.(chirp(5kHz, 10kHz, 1𝓈, 44.1kHz))
  y = tfd(x, Spectrogram())
  @test y isa SignalAnalysis.TFD
  @test time(y) ≈ 0.0029024943310657597:0.005804988662131519:0.9955555555555555
  @test freq(y) ≈ range(0.0, 22050.0; length=129)
  @test power(y) isa AbstractMatrix
  @test size(power(y)) == (129, 172)
  @test freq(y)[argmax(power(y)[:,86])] ≈ 7500.0 atol=100.0
  y = tfd(x, Spectrogram(nfft=512, noverlap=256, window=hamming))
  @test y isa SignalAnalysis.TFD
  @test time(y) ≈ 0.005804988662131519:0.005804988662131519:0.9926530612244898
  @test freq(y) ≈ range(0.0, 22050.0; length=257)
  @test power(y) isa AbstractMatrix
  @test size(power(y)) == (257, 171)
  @test freq(y)[argmax(power(y)[:,86])] ≈ 7500.0 atol=10.0

  x = real.(chirp(5kHz, 10kHz, 0.01𝓈, 44.1kHz))
  y = tfd(x, Wigner())
  @test y isa SignalAnalysis.TFD
  @test time(y) ≈ range(0.0, 440/44100; length=441)
  @test freq(y) ≈ range(0.0, 22050.0, length=442)
  @test power(y) isa AbstractMatrix
  @test size(power(y)) == (442, 441)
  @test freq(y)[argmax(power(y)[:,220])] ≈ 7500.0 atol=1.0
  y = tfd(x, Wigner(nfft=512, smooth=10, method=:CM1980, window=hamming))
  @test y isa SignalAnalysis.TFD
  @test time(y) ≈ range(0.0, 440/44100; length=441)
  @test freq(y) ≈ range(0.0, 22050.0, length=257)
  @test power(y) isa AbstractMatrix
  @test size(power(y)) == (257, 441)
  @test freq(y)[argmax(power(y)[:,220])] ≈ 7500.0 atol=100.0

  x = signal(randn(StableRNG(1), 100), 1000)
  xc = signal(randn(StableRNG(2), ComplexF64, 100), 1000)
  one = power(tfd(x, Wigner(nfft=64, smooth=3, window=hamming)))
  two = power(tfd(x, Wigner(nfft=64, smooth=3, window=hamming); onesided=false))
  @test size(two) == (64, 100)
  @test one ≈ two[33:-1:1,:]
  @test two[34:64,:] ≈ two[32:-1:2,:]
  @test freq(tfd(x, Wigner(nfft=64); onesided=false)) == -500:15.625:484.375
  @test power(tfd(xc, Wigner())) isa Matrix{Float64}
  @test power(tfd(ComplexF32.(xc), Wigner())) isa Matrix{Float32}
  @test power(tfd(xc, Wigner(nfft=64))) ≈ power(tfd(samples(xc), Wigner(nfft=64); fs=1000))
  p = power(tfd(x, Wigner(nfft=64)))
  @test power(tfd(x, Wigner(nfft=64, smooth=1))) == p
  @test power(tfd(x, Wigner(nfft=64, smooth=4)))[:,10] ≈ vec(mean(p[:,7:10]; dims=2))
  @test power(tfd(x, Wigner(nfft=64, smooth=4)))[:,2] ≈ vec(sum(p[:,1:2]; dims=2)) / 4
  @test power(tfd(x, Wigner(nfft=64, window=hamming))) ≈ power(tfd(x, Wigner(nfft=64, window=hamming(64))))
  for nfft ∈ (63, 101, 255)
    y = tfd(x, Wigner(nfft=nfft))
    @test size(power(y)) == (min(nfft, 200)÷2+1, 100)
    @test all(isfinite, power(y))
    @test size(power(tfd(xc, Wigner(nfft=nfft)))) == (min(nfft, 200), 100)
  end
  @test size(power(tfd(x[1:0], Wigner()))) == (1, 0)
  @test vec(sum(power(tfd(xc, Wigner())); dims=1)) ≈ 200 .* abs2.(xc) ./ √(2π)
  @test vec(sum(power(tfd(xc, Wigner(nfft=63))); dims=1)) ≈ 63 .* abs2.(xc) ./ √(2π)
  x̂ = repeat(samples(xc); inner=2)
  for nfft ∈ (8, 9, 63, 64)
    lags(j) = -min(2j-2, 201-2j, (nfft-1)÷2):min(2j-2, 201-2j, (nfft-1)÷2)
    p = [real(sum(x̂[2j-1+k] * conj(x̂[2j-1-k]) * cispi(-2 * (r-1-nfft÷2) * k / nfft) for k ∈ lags(j))) / √(2π) for r ∈ 1:nfft, j ∈ 1:100]
    @test power(tfd(xc, Wigner(nfft=nfft))) ≈ p
  end
  y = tfd(cw(1010.0, 0.032, 8000.0), Wigner())
  @test freq(y)[[321, 322]] == [1000.0, 1015.625]
  @test all(>(50), power(y)[[321, 322], 128])
  @test all(<(0), power(y)[[320, 323], 128])
  y = tfd(real(cw(1010.0, 0.032, 8000.0)), Wigner())
  @test all(>(10), power(y)[[65, 66], 128])
  @test power(tfd(signal(1:50, 100), Wigner())) == power(tfd(signal(1.0:50.0, 100), Wigner()))
  @test_throws ArgumentError tfd(x, Wigner(method=:unknown))
  @test_throws ArgumentError tfd(xc, Wigner(); onesided=true)

end

function test_threads()

  x = signal(randn(StableRNG(1), 600), 8000)
  x3 = signal(randn(StableRNG(2), 600, 3), 8000)
  xc = signal(randn(StableRNG(3), ComplexF64, 80, 3), 1000)
  r = randn(StableRNG(4), 32)
  t = 0.07 .* rand(StableRNG(5), 50)
  f = 8000 .* rand(StableRNG(6), 20)
  sd = steering(0.1 .* (0:2), 1500.0, range(0, π; length=7))
  lpf = fir(31, 0, 1kHz; fs=8kHz)
  @test samples(filt(lpf, x3)) ≈ filt(lpf, samples(x3))
  @test samples(filt([1.0, 0.5], [1.0, -0.3], x3)) == filt([1.0, 0.5], [1.0, -0.3], samples(x3))
  for g ∈ (
    th -> x(t; threads=th), th -> x3(t; threads=th), th -> x3(t, 2; threads=th),
    th -> fft(x)(f; threads=th), th -> fft(x3)(f; threads=th), th -> rfft(x3)(f, 3; threads=th),
    th -> pll(x3, 1000.0; threads=th), th -> pll(x, 1000.0; threads=th),
    th -> upconvert(xc, 4, 2000.0; threads=th), th -> upconvert(xc[:,1], 4, 2000.0; threads=th),
    th -> downconvert(x3, 4, 1000.0; threads=th), th -> downconvert(x, 4, 1000.0; threads=th),
    th -> beamform(x3, sd; threads=th),
    th -> filtfilt(lpf, x3; threads=th), th -> filtfilt(lpf, x; threads=th), th -> filtfilt([1.0, 0.5], [1.0, -0.3], x3; threads=th),
    th -> resample(x3, 2; threads=th), th -> resample(x3, 3//2; threads=th), th -> resample(x3, 0.37; threads=th), th -> resample(x, 2; threads=th),
    th -> resample(x3, 1//4, lpf; threads=th), th -> resample(x3, 2, view(lpf, :); threads=th),
    th -> demon(x3; threads=th), th -> demon(x3; method=:fir, downsample=10, threads=th), th -> demon(x3; method=:mean, threads=th),
    th -> demon(x; threads=th), th -> demon(x3; downsample=1, threads=th),
    th -> goertzel(x3, 1000.0, 64; threads=th), th -> goertzel(x3, 1000.0; threads=th), th -> goertzel(x, 1000.0, 64; threads=th),
    th -> delay(x3, 2.5; threads=th), th -> delay(x, -1.25; threads=th), th -> delay(x3, 3; threads=th), th -> delay(x, 0.2ms; threads=th),
    th -> delay(complex.(x3), 0.5; threads=th),
    th -> analytic(x3; threads=th), th -> analytic(x; threads=th), th -> analytic(samples(x3); threads=th),
    th -> filt(lpf, x3; threads=th), th -> filt(lpf, x; threads=th), th -> filt(lpf, complex.(x3); threads=th),
    th -> filt([1.0, 0.5], [1.0, -0.3], x3; threads=th), th -> filt([1.0, 0.5], [1.0, -0.3], x; threads=th), th -> filt([1.0, 0.5], 2.0, x3; threads=th),
    th -> power(tfd(x, Wigner(); threads=th)), th -> power(tfd(xc[:,1], Wigner(nfft=64, smooth=5, window=hamming); threads=th)),
    th -> power(tfd(x[1:3], Wigner(smooth=2); threads=th))
  )
    y = g(false)
    @test g(true) == y
    @test g(nothing) == y
    @test typeof(g(true)) == typeof(y)
  end
  @test x3(t) == [x3(τ, j) for τ ∈ t, j ∈ 1:3]
  @test x(t) == [x(τ) for τ ∈ t]
  @test fft(x3)(f) == [fft(x3)(ν, j) for ν ∈ f, j ∈ 1:3]
  @test framerate(downconvert(x3, 4, 1000.0; threads=true)) == 2000
  @test framerate(upconvert(xc, 4, 2000.0; threads=true)) == 4000
  @test_throws ArgumentError mfilter(signal(r, 4000), x3; threads=true)
  for y ∈ (x, x3, x3[:,1:1], x[1:40], x[1:5], complex.(x), signal(randn(StableRNG(8), 50000), 8000))
    @test mfilter(r, y; threads=true) ≈ mfilter(r, y; threads=false) rtol=1e-12
    @test mfilter(r, y) ≈ mfilter(r, y; threads=false) rtol=1e-12
    @test typeof(mfilter(r, y; threads=true)) == typeof(mfilter(r, y; threads=false))
  end
  @test mfilter(r, x; threads=true) ≈ [sum(r[k] * (j+k-1 ≤ 600 ? x[j+k-1] : 0.0) for k ∈ 1:32) for j ∈ 1:600]
  y = signal(zeros(300000), 8000)
  y[200001:200032] .= r
  @test findsignal(r, y; prominence=0.5, threads=true).time ≈ [25.0] atol=1e-5
  @test findsignal(r, y; prominence=0.5, threads=true).time ≈ findsignal(r, y; prominence=0.5, threads=false).time atol=1e-9
  big = signal(randn(StableRNG(7), 20000, 4), 8000)
  @test mfilter(r, big) ≈ mfilter(r, big; threads=false) rtol=1e-12
  @test pll(big, 1000.0) == pll(big, 1000.0; threads=false)
  @test downconvert(big, 4, 1000.0) == downconvert(big, 4, 1000.0; threads=false)
  @test big(0:1e-3:2) == big(0:1e-3:2; threads=false)

end

function test_gpu()

  x = randn(StableRNG(1), Float32, 500)
  x2 = randn(StableRNG(2), 501, 3)
  xc = randn(StableRNG(3), ComplexF64, 500, 2)
  r = randn(StableRNG(4), Float32, 37)
  rc = randn(StableRNG(5), ComplexF64, 20)
  h = fir(63, 0, 1000; fs=8000)

  ext = Base.get_extension(SignalAnalysis, :GPUArraysCoreExt)
  fftconv = ext._fftconv
  fftanalytic = ext._fftanalytic
  @test ext._like(x, r) == r
  @test ext._like(x, r) !== r
  @test ext._like(JLArray(x), r) isa JLArray{Float32,1}
  @test Array(ext._like(JLArray(x), r)) == r

  g = signal(JLArray(x), 8000)
  g2 = signal(JLArray(Float32.(x2)), 8000)
  definedin(f, args...) = parentmodule(which(f, typeof.(args)))
  for y ∈ (g, g2, samples(g), samples(g2), view(samples(g2), :, 1))
    @test definedin(mfilter, r, y) == ext
    @test definedin(SignalAnalysis._sfilt, h, y, nothing) == ext
    @test definedin(SignalAnalysis._analytic, y, nothing) == ext
    @test definedin(SignalAnalysis._carrier, Float32, 1000, y) == ext
  end
  for y ∈ (signal(x, 8000), signal(x2, 8000), x, x2, view(x2, :, 1))
    @test definedin(mfilter, r, y) == SignalAnalysis
    @test definedin(SignalAnalysis._sfilt, h, y, nothing) == SignalAnalysis
    @test definedin(SignalAnalysis._analytic, y, nothing) == SignalAnalysis
    @test definedin(SignalAnalysis._carrier, Float32, 1000, y) == SignalAnalysis
  end
  @test_throws ArgumentError mfilter(signal(r, 4000), g)
  @test_throws ArgumentError ifrequency(g)
  @test_throws ArgumentError ifrequency(samples(g2); fs=8000)
  @test occursin("copy the data to the CPU", sprint(showerror, try ifrequency(g) catch e; e end))

  fftmfilter(r, s) = fftconv(conj.(reverse(r)), s, length(r):length(r)+size(s, 1)-1)
  for (r1, s) ∈ ((r, x), (r, x2), (rc, xc), (rc, x), (r, xc), (r, x[1:10]))
    y = fftmfilter(r1, s)
    @test y ≈ samples(mfilter(r1, s)) rtol=1e-4
    @test typeof(y) == typeof(samples(mfilter(r1, s)))
    @inferred fftmfilter(r1, s)
  end
  for s ∈ (x, x2, xc)
    y = fftconv(h, s, axes(s, 1))
    @test y ≈ filt(h, s) rtol=1e-4
    @test typeof(y) == typeof(filt(h, s))
    @test samples(filt(h, signal(s, 8000))) ≈ filt(h, s) rtol=1e-4
    @test typeof(samples(filt(h, signal(s, 8000)))) == typeof(filt(h, s))
  end
  for s ∈ (x, x2, x[1:499], x2[1:500,:])
    y = fftanalytic(s)
    @test y ≈ analytic(s) rtol=1e-4
    @test typeof(y) == typeof(analytic(s))
    @inferred fftanalytic(s)
  end

end

function test_precision()

  x = signal(randn(rng, Float32, 4096), 8000)
  x2 = signal(randn(rng, Float32, 4096, 2), 8000)
  xc = signal(randn(rng, ComplexF32, 512), 1000)
  r = randn(rng, Float32, 64)
  sd = Float32[0 0; 1f-4 -1f-4]
  lpf = fir(Float32, 31, 0, 0.5)
  lpf64 = fir(31, 0, 0.5)
  bpf = iir(Float32, 4, 0.2, 0.5)

  for y ∈ (
    removedc(x), ifrequency(x), meantime(x), rmsduration(x), meanfrequency(x), rmsbandwidth(x), energy(x),
    filt(lpf, x), filt(lpf, x2), filtfilt(lpf, x), resample(x, 2), resample(x, 3//2), resample(x, 1//2, lpf),
    filt(bpf, x), filt(bpf, x2), filtfilt(bpf, x), lpf, rrcosfir(Float32, 0.25, 4), rcosfir(Float32, 0.25, 4), mseq(Float32, 5),
    hadamard(Float32, 3), hadamard(Float32, 1, 3), cw(Float32, 1000, 0.1, 8000), chirp(Float32, 1000, 2000, 0.1, 8000),
    upconvert(xc, 8, 2000), upconvert(xc, 1, 200), demon(x; downsample=16), demon(x2; downsample=16, method=:fir),
    mfilter(r, x), mfilter(r, x2), delay(x, 1.5), compose(r, [0.01], [1f0]; duration=0.1, fs=8000),
    decompose(r, samples(x)[1:512], 1).amplitude, whiten(x; nfft=64, noverlap=0), x(0.01), x2(0.01),
    beamform(x2, sd), beamform(x2, 1000, 64, sd), beamform(x2, 1000, 64, sd; method=Capon(0.1)),
    power(tfd(x, Spectrogram())), power(tfd(x[1:256], Wigner())), padded(x, 2)
  )
    @test eltype(y) == Float32
  end

  for y ∈ (
    analytic(x), analytic(samples(x)), downconvert(x, 4, 1000), downconvert(x, 1, 1000), downconvert(x2, 4, 1000),
    pll(x), goertzel(x, 1000), goertzel(x, 1000, 512), goertzel(x2, 1000), goertzel(x2, 1000, 512),
    dzt(samples(xc), 16), idzt(dzt(samples(xc), 16)), circconv(samples(xc), samples(xc)), fft(x), fft(x)(100.0),
    findsignal(r, x, 1).amplitude, findsignal(r, x, 1; mfo=true).mfo, findsignal(r, x, 1; finetune=0).amplitude,
    cw(ComplexF32, 1000, 0.1, 8000), chirp(ComplexF32, 1000, 2000, 0.1, 8000; window=hamming), gmseq(ComplexF32, 5)
  )
    @test eltype(y) == ComplexF32
  end

  for y ∈ (
    filt(lpf64, x), filtfilt(lpf64, x), resample(x, 1//2, lpf64), filt(iir(4, 0.2, 0.5), x), filt(lpf, Float64.(x)),
    upconvert(xc, 8, 2000, rrcosfir(0.25, 8)), filt(lpf64, signal(ones(Int, 64), 8000)), resample(Float64.(x), 2)
  )
    @test eltype(y) == Float64
  end
  @test eltype(downconvert(x, 4, 1000, rrcosfir(0.25, 4))) == ComplexF64
  @test eltype(filt(lpf, signal(ones(Int, 64), 8000))) == Float32
  @test eltype(mfilter([1, 2, 3], [1, 2, 3, 4, 5, 6])) == Int
  @test eltype(hadamard(3)) == Int
  @test eltype(hadamard(Int8, 1, 3)) == Int8
  @test bpf isa SecondOrderSections{:z,Float32,Float32}
  @test_throws MethodError gmseq(Float32, 5)

  @test goertzel(x, 1000) ≈ goertzel(Float64.(x), 1000)
  @test filt(lpf, x) ≈ filt(lpf64, Float64.(x)) rtol=1e-4
  @test filt(bpf, x) ≈ filt(iir(4, 0.2, 0.5), Float64.(x)) rtol=1e-3
  @test upconvert(xc, 8, 2000) ≈ upconvert(ComplexF64.(xc), 8, 2000) rtol=1e-4
  @test lpf ≈ lpf64
  @test rrcosfir(Float32, 0.25, 4) ≈ rrcosfir(0.25, 4)
  @test mseq(Float32, 5) == mseq(5)
  @test gmseq(ComplexF32, 5) ≈ gmseq(5)
  @test hadamard(Float32, 3) == hadamard(3)

  y = cw(5kHz, 0.1𝓈, 44.1kHz; phase=45°, window=hamming)
  @test cw(ComplexF64, 5kHz, 0.1𝓈, 44.1kHz; phase=45°, window=hamming) == y
  @test cw(Float64, 5kHz, 0.1𝓈, 44.1kHz; phase=45°, window=hamming) == real.(y)
  @test cw(ComplexF32, 5kHz, 0.1𝓈, 44.1kHz; phase=45°, window=hamming) ≈ y
  @test cw(Float32, 5kHz, 0.1𝓈, 44.1kHz; phase=45°, window=hamming) ≈ real.(y)
  @test framerate(cw(Float32, 5kHz, 0.1𝓈, 44.1kHz)) == 44100
  @test maximum(abs, cw(Float32, 5kHz, 0.1𝓈, 44.1kHz)) ≈ 1 atol=1e-3
  @test analytic(cw(Float64, 5kHz, 0.1𝓈, 44.1kHz))[1001:3000] ≈ (cw(5kHz, 0.1𝓈, 44.1kHz) ./ √2)[1001:3000] atol=1e-3
  y = chirp(5kHz, 7kHz, 0.1𝓈, 44.1kHz; shape=:hyperbolic)
  @test chirp(Float64, 5kHz, 7kHz, 0.1𝓈, 44.1kHz; shape=:hyperbolic) == real.(y)
  @test chirp(ComplexF32, 5kHz, 7kHz, 0.1𝓈, 44.1kHz; shape=:hyperbolic) ≈ y
  @test framerate(chirp(Float32, 5kHz, 7kHz, 0.1𝓈)) == 2

  @test framerate(x) isa Float64
  @test framerate(fft(x)) isa Float64
  @test framerate(signal(r, 44100/1.001)) == 44100/1.001
  @test time(10^7, signal(r, 44100/1.001)) ≈ (10^7 - 1) * 1.001 / 44100 rtol=1e-12
  @test nframes(signal(Int32(8), 100)) == 8
  @test size(signal(Float32, Int32(8), Int32(2), 100)) == (8, 2)
  @test size(dzt(samples(xc), Int32(16))) == (32, 16)
  @test resample(x, 1//2, view(lpf, :)) == resample(x, 1//2, lpf)

  y = signal(randn(StableRNG(1), 1000), 8000)
  @test resample(y, 1.5) isa SignalAnalysis.SampledSignal
  @test framerate(resample(y, 1.5)) == 12000
  @test samples(resample(y, 1.5)) == resample(samples(y), 1.5)
  @test resample(y, 1.5, resample_filter(1.5)) == resample(y, 1.5)
  @test resample(y, 1.5, view(resample_filter(1.5), :)) == resample(y, 1.5)
  @test framerate(resample([y y], 0.75)) == 6000
  @test size(resample([y y], 0.75)) == (750, 2)
  @test eltype(resample(Float32.(y), 1.5)) == Float32
  @test resample(Float32.(y), 1.5) ≈ resample(y, 1.5) rtol=1e-3
  @inferred resample(y, 1.5)
  @test_throws MethodError mseq(5, π/2)

end

function test_inference()

  x = signal(randn(StableRNG(1), 4096), 8000)
  x2 = signal(randn(StableRNG(2), 4096, 2), 8000)
  xc = signal(randn(StableRNG(3), ComplexF64, 512), 1000)
  r = randn(StableRNG(4), 64)
  sd = [0 0; 1e-4 -1e-4]
  lpf = fir(31, 0, 0.5)
  X = fft(x)

  @inferred energy(x); @inferred energy(x2); @inferred meantime(x); @inferred meantime(x2); @inferred rmsduration(x)
  @inferred ifrequency(x); @inferred ifrequency(x2); @inferred meanfrequency(x); @inferred meanfrequency(x2)
  @inferred rmsbandwidth(x); @inferred rmsbandwidth(x2)
  @inferred fir(31, 0, 0.5); @inferred fir(Float32, 31, 0, 0.5); @inferred iir(4, 0, 0.5); @inferred iir(Float32, 4, 0, 0.5)
  @inferred removedc(x); @inferred demon(x); @inferred demon(x2); @inferred demon(x; method=:fir)
  @inferred upconvert(xc, 8, 2000.0); @inferred upconvert(xc, 1, 200.0); @inferred downconvert(x, 4, 1000.0)
  @inferred downconvert(x2, 4, 1000.0); @inferred rrcosfir(0.25, 4); @inferred rrcosfir(Float32, 0.25, 4); @inferred rcosfir(0.25, 4)
  @inferred mseq(5); @inferred mseq(Float32, 5); @inferred gmseq(5); @inferred gmseq(ComplexF32, 5); @inferred hadamard(3)
  @inferred hadamard(Float32, 3); @inferred hadamard(1, 3); @inferred circconv(r, r); @inferred circcorr(r)
  @inferred goertzel(x, 1000.0); @inferred goertzel(x, 1000.0, 512); @inferred goertzel(x2, 1000.0); @inferred goertzel(x2, 1000.0, 512)
  @inferred pll(x); @inferred pll(x2, 1000.0); @inferred filt(lpf, x); @inferred filt(lpf, x2); @inferred filtfilt(lpf, x)
  @inferred filt(iir(4, 0, 0.5), x); @inferred resample(x, 2); @inferred resample(x, 3//2); @inferred mfilter(r, x); @inferred mfilter(r, x2)
  @inferred istft(Real, stft(samples(x), 64, 0); nfft=64, noverlap=0)
  @inferred istft(Complex, stft(samples(xc), 64, 0); nfft=64, noverlap=0)
  @inferred whiten(x; nfft=64, noverlap=0); @inferred delay(x, 3); @inferred delay(x, 1.5); @inferred delay(x, 1ms)
  @inferred findsignal(r, x, 2); @inferred findsignal(r, x, 2; finetune=0); @inferred findsignal(r, x, 2; mfo=true)
  @inferred compose(r, [0.01], [1.0]; duration=0.1, fs=8000.0); @inferred decompose(r, samples(x)[1:512], 1)
  @inferred dzt(samples(xc), 16); @inferred idzt(dzt(samples(xc), 16))
  @inferred tfd(x, Spectrogram()); @inferred tfd(x[1:256], Wigner()); @inferred tfd(x[1:256], Wigner(nfft=64, smooth=4, window=hamming))
  @inferred tfd(xc, Wigner(method=:CM1980)); @inferred tfd(x[1:256], Wigner(); onesided=false); @inferred tfd(x[1:256], Wigner(); threads=true)
  @inferred x([0.1, 0.2]); @inferred x2([0.1, 0.2]); @inferred x2([0.1, 0.2], 2); @inferred x([0.1, 0.2]; threads=true)
  @inferred x(0:0.001:0.01); @inferred x2(0:0.001:0.01); @inferred x2(0:0.001:0.01, 2); @inferred x(0ms:1ms:10ms)
  @inferred x[1:10]; @inferred x[1:4:4096]; @inferred x[4096:-1:1]; @inferred x[:]; @inferred x[[1, 5, 9]]; @inferred x[x .> 0]; @inferred x[5]
  @inferred x2[1:4:4096, :]; @inferred x2[:, 1]; @inferred x2[5, :]; @inferred x2[5, 2]; @inferred x2[:]; @inferred x[1ms:2ms]
  @inferred view(x, 1:4:100); @inferred view(x, [1, 5, 9]); @inferred view(x2, 5, :); @inferred view(x2, :, 1)
  @inferred vcat(x, x); @inferred hcat(x, x); @inferred vcat(x, randn(3)); @inferred reduce(vcat, [x, x]); @inferred reduce(hcat, [x, x])
  @inferred fft(x)([100.0, 200.0]); @inferred fft(x2)([100.0, 200.0]); @inferred fft(x2)([100.0, 200.0], 2; threads=true)
  @inferred pll(x2, 1000.0; threads=true); @inferred mfilter(r, x2; threads=true); @inferred mfilter(r, x; threads=false); @inferred mfilter(r, x; threads=true); @inferred findsignal(r, x, 2; threads=true)
  @inferred upconvert(hcat(xc, xc), 8, 2000.0; threads=true); @inferred downconvert(x2, 4, 1000.0; threads=true)
  @inferred mseq((1, 3)); @inferred mseq([2, 5])
  @inferred filtfilt(lpf, x2; threads=true); @inferred resample(x2, 2; threads=true); @inferred resample(x2, 3//2; threads=true)
  @inferred resample(x2, 0.37; threads=true); @inferred demon(x2; threads=true); @inferred goertzel(x2, 1000.0, 512; threads=true)
  @inferred goertzel(x2, 1000.0; threads=true); @inferred delay(x2, 1.5; threads=true); @inferred delay(x, 1.5; threads=true)
  @inferred analytic(x2; threads=true); @inferred analytic(x; threads=true); @inferred filt(lpf, x2; threads=true)
  @inferred filt([1.0, 0.5], [1.0, -0.3], x2; threads=true); @inferred filt([1.0, 0.5], [1.0, -0.3], x2)
  @inferred cw(1000.0, 0.1, 8000.0); @inferred cw(1kHz, 0.1𝓈, 8kHz); @inferred cw(1000.0, 0.1, 8000.0; window=hamming)
  @inferred cw(Float32, 1000.0, 0.1, 8000.0); @inferred cw(ComplexF32, 1000.0, 0.1, 8000.0)
  @inferred chirp(1000.0, 2000.0, 0.1, 8000.0); @inferred chirp(Float32, 1000.0, 2000.0, 0.1, 8000.0)
  @inferred steering(0.0:3.0, 1500.0, 0:0.1:1); @inferred beamform(x2, sd); @inferred beamform(x2, 1000.0, 64, sd)
  @inferred beamform(x2, 1000.0, sd); @inferred beamform(x2, 1000.0, 64, sd; method=Capon(0.1))
  @inferred beamform(x2, 1000.0, 64, sd; method=Music(1))
  @inferred rand(RedGaussian(100)); @inferred rand(PinkGaussian(100)); @inferred rand(RedGaussian(100), 2)
  @inferred signal(randn(8), 100.0); @inferred signal(8, 100.0); @inferred signal(sin, 1.0, 100.0)
  @inferred analytic(x); @inferred analytic(x2); @inferred samples(x); @inferred domain(x)
  @inferred padded(x, 2); @inferred padded(x; delay=1); @inferred padded(x, (1, 2))
  @inferred toframe(0.1, x); @inferred toframe((0.1, 0.2), x); @inferred toframe(0.1𝓈, x)
  @inferred getindex(x, 0.1𝓈:0.2𝓈); @inferred getindex(x, 1:10ms); @inferred samerateas(x, r); @inferred time(3, x)
  @inferred collect(partition(x, 512)); @inferred vec(x); @inferred x(0.1); @inferred x2(0.1); @inferred x2(0.1, 2)
  @inferred x([0.1, 0.2]); @inferred framerate(x)
  @inferred fft(x2); @inferred rfft(x); @inferred ifft(X); @inferred irfft(rfft(x)); @inferred spectrum(r, 100.0)
  @inferred spectrum(r, 100.0; onesided=true); @inferred getindex(X, 1kHz:2kHz); @inferred tobin((1kHz, 2kHz), X)
  @inferred freq(3, X); @inferred fftfreq(X); @inferred fftfreq(x); @inferred fftshift(X); @inferred padded(X[1:100], 2)
  @inferred vcat(X[1:10], X[11:20]); @inferred hcat(X, X); @inferred X(100.0); @inferred X([100.0, 200.0])
  @inferred mean(x); @inferred std(x2; dims=1); @inferred maximum(abs, X); @inferred framerate(X)
  @test true

end
