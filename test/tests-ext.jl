@testset "plots" begin

  SignalAnalysis.backend!(:Plots)
  x = chirp(5kHz, 7kHz, 500ms, 44.1kHz)

  # plots may perhaps be tested with VisualRegressionTests.jl
  # for now we just test that the recipes don't die
  p = plot(x)
  @test p isa Plots.Plot
  p = plot(real(x))
  @test p isa Plots.Plot
  p = plot([x -x])
  @test p isa Plots.Plot
  p = plot(real([x -x]))
  @test p isa Plots.Plot
  p = plot(signal(randn(rng, 61040, 2), 1000))
  @test p isa Plots.Plot
  seriestypes(p) = [s[:seriestype] for s in p.series_list]
  markershapes(p) = [s[:markershape] for s in p.series_list]
  npoints(p) = [length(s[:y]) for s in p.series_list]
  y = signal(randn(rng, 100), 1000)
  p = plot(y)
  @test seriestypes(p) == [:path]
  @test markershapes(p) == [:none]
  for p in (plot(y; seriestype=:stem), plot(y; seriestype=:sticks), sticks(y))
    @test p isa Plots.Plot
    @test (:scatter, :circle) in zip(seriestypes(p), markershapes(p))
  end
  p = plot(y; seriestype=:stem, marker=:none)
  @test all(==(:none), markershapes(p))
  p = plot(y; seriestype=:stem, marker=:rect)
  @test (:scatter, :rect) in zip(seriestypes(p), markershapes(p))
  p = scatter(y)
  @test seriestypes(p) == [:scatter]
  @test npoints(p) == [100]
  p = scatter([y -y])
  @test seriestypes(p) == [:scatter, :scatter]
  y = signal(randn(rng, 20000), 1000)
  @test npoints(plot(y)) == [10000]
  @test npoints(scatter(y)) == [5000]
  @test npoints(scatter(y; pooling=:minmax)) == [10000]
  @test npoints(scatter(y; pooling=:mean)) == [5000]
  @test npoints(scatter(y; downsample=1)) == [20000]
  p = psd(x)
  @test p isa Plots.Plot
  p = psd(real(x))
  @test p isa Plots.Plot
  p = psd(real(x); xscale=:log10)
  @test p isa Plots.Plot
  p = psd([x -x])
  @test p isa Plots.Plot
  p = psd(real([x -x]))
  @test p isa Plots.Plot
  p = psd(x; ylims=20)
  @test Plots.ylims(p[1])[2] - Plots.ylims(p[1])[1] ≤ 20
  p = psd(x; yrange=20)
  @test Plots.ylims(p[1])[2] - Plots.ylims(p[1])[1] ≤ 20
  p = psd(x; ylims=(-100, 0))
  @test Plots.ylims(p[1]) == (-100, 0)
  p = psd(real([x -x]); xscale=:log10)
  @test p isa Plots.Plot
  p = psd(samples(x); fs=framerate(x))
  @test p isa Plots.Plot
  p = psd(samples([x -x]); fs=framerate(x))
  @test p isa Plots.Plot
  p = specgram(x)
  @test p isa Plots.Plot
  p = specgram(x; pooling=nothing)
  @test p isa Plots.Plot
  p = specgram(samples(x); fs=framerate(x))
  @test p isa Plots.Plot
  p = plot(fft(x))
  @test p isa Plots.Plot
  @test p[1][:yaxis][:guide] == "Magnitude (dB)"
  @test Plots.ylims(p[1])[2] ≥ maximum(p[1][1][:y])
  @test Plots.ylims(p[1])[2] - Plots.ylims(p[1])[1] ≤ 50
  p = plot(fft(x); ylims=20)
  @test Plots.ylims(p[1])[2] - Plots.ylims(p[1])[1] ≤ 20
  p = plot(fft(x); db=false)
  @test p[1][:yaxis][:guide] == "Magnitude"
  @test p[1][1][:x] ≈ fftshift(fftfreq(fft(x)))
  @test p[1][1][:y] ≈ fftshift(abs.(samples(fft(x))))
  p = plot(fft(x); db=false, wrap=false)
  @test p[1][1][:x] ≈ domain(fft(x))
  @test p[1][1][:y] ≈ abs.(samples(fft(x)))
  p = plot(fftshift(fft(x)); db=false)
  @test p[1][1][:x] ≈ domain(fftshift(fft(x)))
  p = plot(padded(fft(x)[100:200]))
  @test length(p[1][1][:x]) == 101
  p = plot(fft(x); ylims=(-20, 10))
  @test Plots.ylims(p[1]) == (-20, 10)
  @test_throws ArgumentError plot(fft(x); db=false, ylims=20)
  p = plot(fft(x); db=false, ylims=(0, 1))
  @test Plots.ylims(p[1]) == (0, 1)
  p = plot(fft(signal(ones(64), 1000)))
  @test all(isfinite, Plots.ylims(p[1]))
  p = plot(fft(signal(zeros(64), 8000)))
  @test Plots.ylims(p[1]) == (-50, 0)
  p = plot(rfft(signal(zeros(64), 8000)); ylims=30)
  @test Plots.ylims(p[1]) == (-30, 0)
  p = psd(signal(zeros(4096), 8000))
  @test Plots.ylims(p[1]) == (-50, 0)
  p = plot(rfft(real(x)))
  @test p isa Plots.Plot
  p = plot(fftshift(fft([x -x])))
  @test p isa Plots.Plot
  p = freqz([0.0])
  @test Plots.ylims(p[1]) == (-50, 0)
  f = fir(127, 15kHz; fs=44.1kHz)
  p = freqz(f)
  @test p isa Plots.Plot
  @test length(p.subplots) == 2
  p = freqz(f; xscale=:log10)
  @test p isa Plots.Plot
  p = freqz(f, [1])
  @test p isa Plots.Plot
  p = freqz(f; fs=44.1kHz)
  @test p isa Plots.Plot
  maxdb = maximum(p[1][1][:y])
  @test all(Plots.ylims(p[1]) .≈ (maxdb - 50, maxdb + 3))
  p = freqz(f; ylims=60)
  @test Plots.ylims(p[1])[2] - Plots.ylims(p[1])[1] ≈ 63
  @test Plots.ylims(p[2])[1] ≤ minimum(p[2][1][:y])
  p = freqz(f; ylims=:auto)
  @test Plots.ylims(p[1])[1] < maximum(p[1][1][:y]) - 63
  p = freqz(f; show=:phase, ylims=60)
  @test Plots.ylims(p[1])[1] ≤ minimum(p[1][1][:y])
  p = freqz(f; show=:mag)
  @test length(p.subplots) == 1
  @test p[1][:yaxis][:guide] == "Response (dB)"
  p = freqz(f; show=:phase)
  @test length(p.subplots) == 1
  @test p[1][:yaxis][:guide] == "Phase (radians)"
  @test all(abs.(diff(p[1][1][:y])) .< π)
  p = freqz(f; show=:phase, unwrap=false)
  @test all(-π .<= p[1][1][:y] .<= π)
  @test_throws ArgumentError freqz(f; show=:foo)
  p = freqz(iir(4, 0, 5kHz; fs=44.1kHz); fs=44.1kHz, ylims=[(-60, 5) (-10, 0)])
  @test Plots.ylims(p[1]) == (-60, 5)
  @test Plots.ylims(p[2]) == (-10, 0)
  p = freqz(iir(Elliptic(4, 0.5, 40), 5kHz, 10kHz; fs=44.1kHz, bandstop=true); fs=44.1kHz)
  @test p isa Plots.Plot
  p = @test_logs (:warn, r"deprecated") plotfreqresp(f)
  @test p isa Plots.Plot
  @test psd(signal(randn(rng, 100), 1000)) isa Plots.Plot
  @test specgram(signal(randn(rng, 100), 1000)) isa Plots.Plot
  p = freqz(f)
  @test_logs (:warn, r"deprecated") plotfreqresp!(f)
  @test length(p.series_list) == 4
  ticklabels(p, axis) = Plots.get_ticks(p[1], p[1][axis])[2]
  p = plot(signal(randn(rng, 100), 1000))
  @test p[1][:xaxis][:guide] == "Time"
  @test p[1][1][:x] ≈ (0:99) ./ 1000
  @test all(endswith(" ms"), ticklabels(p, :xaxis))
  p = plot(signal(randn(rng, 5000), 1000); t0=5.0)
  @test extrema(p[1][1][:x]) == (5.0, 9.999)
  @test all(endswith(" s"), ticklabels(p, :xaxis))
  p = plot(signal(randn(rng, 100), 1000); xlims=(0, 0.05))
  @test Plots.xlims(p[1]) == (0, 0.05)
  p = plot(fft(x))
  @test p[1][:xaxis][:guide] == "Frequency"
  @test all(endswith(" kHz"), ticklabels(p, :xaxis))
  @test all(endswith(" Hz"), ticklabels(plot(fft(signal(randn(rng, 64), 8000))), :xaxis))
  p = psd(x; xlims=(4000, 8000))
  @test Plots.xlims(p[1]) == (4000, 8000)
  @test all(endswith(" kHz"), ticklabels(p, :xaxis))
  @test maximum(p[1][1][:x]) ≈ 22050 - 44100/512
  p = psd(real(x); xscale=:log10)
  @test "1 kHz" in ticklabels(p, :xaxis) || "10 kHz" in ticklabels(p, :xaxis)
  p = specgram(x)
  @test p[1][:xaxis][:guide] == "Time"
  @test p[1][:yaxis][:guide] == "Frequency"
  @test all(endswith(" ms"), ticklabels(p, :xaxis))
  @test all(endswith(" kHz"), ticklabels(p, :yaxis))
  p = plot(tfd(real(x), Spectrogram(nfft=512, noverlap=256)))
  @test all(endswith(" ms"), ticklabels(p, :xaxis))
  @test all(endswith(" kHz"), ticklabels(p, :yaxis))
  p = freqz(f; fs=44.1kHz)
  @test maximum(p[1][1][:x]) == 22050
  @test all(endswith(" kHz"), ticklabels(p, :xaxis))
  p = plot(signal(randn(rng, 500), 1000))
  plot!(signal(randn(rng, 2000), 1000))
  @test maximum(p[1][1][:x]) ≈ 0.499
  @test maximum(p[1][2][:x]) ≈ 1.999

end
