@testset "makie" begin

  M = CairoMakie
  ext = Base.get_extension(SignalAnalysis, :MakieExt)
  rng = StableRNG(0)
  x = chirp(5kHz, 7kHz, 500ms, 44.1kHz)
  axes_of(fig) = filter(c -> c isa M.Axis, fig.content)
  function ylims_of(ax)
    M.reset_limits!(ax)
    lims = ax.finallimits[]
    (minimum(lims)[2], maximum(lims)[2])
  end
  function xlims_of(ax)
    M.reset_limits!(ax)
    lims = ax.finallimits[]
    (minimum(lims)[1], maximum(lims)[1])
  end

  @testset "backend" begin
    @test :Plots ∈ SignalAnalysis.BACKENDS
    @test :Makie ∈ SignalAnalysis.BACKENDS
    @test_throws ArgumentError SignalAnalysis.backend!(:foo)
    @test SignalAnalysis.backend!(:Plots) == :Plots
    @test psd(x) isa Plots.Plot
    @test psd(x; backend=:Makie) isa M.Makie.FigureAxisPlot
    @test SignalAnalysis.backend!(:Makie) == :Makie
    @test psd(x) isa M.Makie.FigureAxisPlot
    @test psd(x; backend=:Plots) isa Plots.Plot
    @test specgram(x; backend=:Plots) isa Plots.Plot
    @test freqz([1, 2, 1]; backend=:Plots) isa Plots.Plot
    @test_throws ArgumentError psd(x; backend=:foo)
    SignalAnalysis.ACTIVE_BACKEND[] = nothing
    @test_throws ArgumentError psd(x)
    @test psd(x; backend=:data) isa SignalAnalysis.PSD
    SignalAnalysis.backend!(:Makie)
  end

  @testset "data" begin
    p = psd(real(x); backend=:data)
    @test p isa SignalAnalysis.PSD{Float64}
    q = welch_pgram(samples(real(x)), 512, 256; fs=44100, window=hamming(512))
    @test p.f ≈ freq(q)
    @test vec(p.power) ≈ power(q)
    p = psd(x; backend=:data)
    @test issorted(p.f)
    @test p.f[1] < 0
    @test size(psd([x -x]; backend=:data).power) == (512, 2)
    @test psd(samples(x); fs=44100, backend=:data).f == p.f
    p = specgram(real(x); backend=:data, t0=1.0)
    @test p isa SignalAnalysis.Specgram{Float64}
    q = spectrogram(samples(real(x)), 256, 128; fs=44100, window=hamming(256))
    @test p.t ≈ time(q) .+ 1
    @test p.f ≈ freq(q)
    @test p.power ≈ power(q)
    @test issorted(specgram(x; backend=:data).f)
    @test_throws ArgumentError specgram([x -x]; backend=:data)
    f = fir(127, 15kHz; fs=44.1kHz)
    p = freqz(f; fs=44.1kHz, nfreq=128, backend=:data)
    @test p isa SignalAnalysis.FreqZ{ComplexF64}
    @test p.f ≈ range(0, 22050; length=128)
    @test p.h ≈ freqresp(PolynomialRatio(f, [1.0]), 2π .* p.f ./ 44100)
    @test freqz(f, [1.0]; backend=:data).h ≈ freqz(f; backend=:data).h
    p = freqz(1, [1, -0.5]; nfreq=3, backend=:data)
    @test p.h ≈ [2, 1 / (1 + 0.5im), 2 / 3]
    @test freqz(2; nfreq=3, backend=:data).h == [2, 2, 2]
    y = signal(randn(rng, 100), 1000)
    p = psd(y; backend=:data)
    q = welch_pgram(samples(y), 64, 32; fs=1000, window=hamming(64))
    @test p.f ≈ freq(q)
    @test vec(p.power) ≈ power(q)
    p = specgram(y; backend=:data)
    q = spectrogram(samples(y), 64, 32; fs=1000, window=hamming(64))
    @test p.t ≈ time(q)
    @test p.power ≈ power(q)
    @test size(psd(y; noverlap=16, backend=:data).power) == (33, 1)
    @test vec(psd(y; window=nothing, backend=:data).power) ≈ power(welch_pgram(samples(y), 64, 32; fs=1000))
    @test_throws ArgumentError psd(x; backend=:data, color=:red)
    @test_throws ArgumentError psd!(x; backend=:data)
    @test_throws ArgumentError psd(1)
    @test_throws ArgumentError psd(x, x)
    @test_throws ArgumentError freqz()
    @test_throws ArgumentError freqz(f, f, f)
  end

  @testset "reduction" begin
    y = randn(rng, 200_000)
    y[70_000] = 10
    y[130_000] = -10
    tr = ext.Trace(y, 1000.0, 0.0)
    view = ext.View(M.Rect2d(0, -12, 200, 24), M.Vec2(500, 400))
    pts = ext._linepoints(tr, view)
    @test length(pts) == 1000
    @test issorted(first.(pts))
    @test extrema(last.(pts)) == (-10, 10)
    @test all(p -> y[round(Int, p[1] * 1000) + 1] == p[2], pts)
    @test ext._linepoints(tr, view; threads=true) == ext._linepoints(tr, view; threads=false)
    zoomed = ext.View(M.Rect2d(70, -12, 0.2, 24), M.Vec2(500, 400))
    pts = ext._linepoints(tr, zoomed)
    @test last.(pts) == y[69801:70401]
    @test first.(pts) ≈ (69800:70400) ./ 1000
    pts = ext._scatterpoints(tr, view)
    @test length(pts) < length(y) ÷ 2
    @test maximum(last.(pts)) ≈ 10 atol=24/400
    @test minimum(last.(pts)) ≈ -10 atol=24/400
    @test allunique(pts)
    @test ext._scatterpoints(tr, view; threads=true) == ext._scatterpoints(tr, view; threads=false)
    @test last.(ext._scatterpoints(tr, zoomed)) == y[69801:70401]
    pts = ext._stempoints(tr, view, 0)
    @test length(pts) == 1000
    @test extrema(last.(pts)) == (-10, 10)
    @test all(p -> p[2] >= 0, pts[2:2:end])
    @test all(p -> p[2] <= 0, pts[1:2:end])
    @test ext._stempoints(tr, view, 0; threads=true) == ext._stempoints(tr, view, 0; threads=false)
    pts = ext._stempoints(tr, zoomed, 0)
    @test last.(pts[2:2:end]) == y[69801:70401]
    @test all(p -> p[2] == 0, pts[1:2:end])
    @test ext._timeticks([0.0, 0.25, 0.5]) == ["0 ms", "250 ms", "500 ms"]
    @test ext._timeticks([0.0101, 0.0102]) == ["10.1 ms", "10.2 ms"]
    @test ext._timeticks([0.0, 50.0, 100.0]) == ["0 s", "50 s", "100 s"]
    @test ext._freqticks([0.0, 2000.0, 4000.0]) == ["0 Hz", "2000 Hz", "4000 Hz"]
    @test ext._freqticks([-20000.0, 0.0, 20000.0]) == ["−20 kHz", "0 kHz", "20 kHz"]
    @test ext._logfreqticks([100.0, 316.22776, 1000.0, 3162.2776, 10000.0]) ==
      ["100 Hz", "316 Hz", "1 kHz", "3.16 kHz", "10 kHz"]
    z = Float32.(randn(rng, 1000, 300))
    z[417, 123] = 100
    pooled = ext.MaxPooled(z)(range(1, 1000; length=50), range(1, 300; length=40))
    @test size(pooled) == (50, 40)
    @test maximum(pooled) == 100
    @test count(==(100), pooled) == 1
    @test ext.MaxPooled(z)(1:1000, 1:300) == z
  end

  @testset "signals" begin
    y = signal(randn(rng, 200_000), 1000)
    f = M.lines(y)
    @test f.plot isa M.Lines
    @test f.axis.xlabel[] == "Time"
    M.reset_limits!(f.axis)
    n = length(f.plot.reduced[])
    @test 100 < n < 5000
    @test extrema(last.(f.plot.reduced[])) == extrema(samples(y))
    M.xlims!(f.axis, 10, 10.2)
    @test 200 < length(f.plot.reduced[]) <= 603
    M.autolimits!(f.axis)
    @test length(f.plot.reduced[]) == n
    @test M.plot(y).plot isa M.Lines
    @test M.scatter(y).plot isa M.Scatter
    f = M.stem(y)
    @test f.plot isa M.Stem
    M.reset_limits!(f.axis)
    @test length(f.plot.stems[]) < 5000
    f = M.lines(y; t0=5.0, color=:red)
    M.reset_limits!(f.axis)
    @test minimum(f.axis.finallimits[])[1] < 5 < minimum(f.axis.finallimits[])[1] + 20
    f = M.lines(signal(randn(rng, 100), 1000))
    M.reset_limits!(f.axis)
    @test length(f.plot.reduced[]) == 100
    @test maximum(first.(f.plot.reduced[])) ≈ 0.099
    f = M.lines(x)
    M.reset_limits!(f.axis)
    @test all(p -> p[2] ≈ 1, f.plot.reduced[])
    f = M.plot(signal(randn(rng, 1000, 3), 1000))
    @test length(f.axis.scene.plots[1].plots) == 3
    fig = M.Figure()
    ax = M.Axis(fig[1,1])
    @test M.lines!(ax, y) isa M.Lines
    @test M.scatter!(ax, y) isa M.Scatter
    @test M.stem!(ax, y) isa M.Stem
    @test M.lines!(M.Scene(), y) isa M.Lines
    @test M.lines(signal(randn(rng, Float32, 1000), 1000)).plot isa M.Lines
    f = M.lines(signal(randn(rng, 1000), 1000))
    f.plot[1] = signal(10 .* randn(rng, 5000), 1000)
    M.autolimits!(f.axis)
    @test maximum(f.axis.finallimits[])[1] > 4.9
    @test length(f.plot.reduced[]) > 1000
    f = M.stem(signal(rand(rng, 20), 1000); offset=-1.0)
    @test ylims_of(f.axis)[1] < -1
    for plotfn ∈ (M.plot, M.lines, M.scatter, M.stem)
      f = plotfn(y; xlims=(10, 20), ylims=(-1, 1))
      @test xlims_of(f.axis) == (10, 20)
      @test ylims_of(f.axis) == (-1, 1)
    end
    f = M.lines(signal(randn(rng, 1000, 2), 1000); xlims=(0, 500))
    @test xlims_of(f.axis) == (0, 500)
    @test M.lines!(M.Axis(M.Figure()[1,1]), y; xlims=(10, 20)) isa M.Lines
  end

  @testset "spectra" begin
    f = M.plot(fft(x))
    @test f.plot isa M.Lines
    @test f.axis.xlabel[] == "Frequency"
    @test f.axis.ylabel[] == "Magnitude (dB)"
    lo, hi = ylims_of(f.axis)
    @test hi - lo ≈ 50
    @test hi >= maximum(amp2db.(abs.(samples(fft(x)))))
    lo, hi = ylims_of(M.plot(fft(x); ylims=20).axis)
    @test hi - lo ≈ 20
    @test ylims_of(M.plot(fft(x); ylims=(-20, 10)).axis) == (-20, 10)
    @test xlims_of(M.plot(fft(x); xlims=(4000, 8000)).axis) == (4000, 8000)
    f = M.plot(fft(x); db=false)
    @test f.axis.ylabel[] == "Magnitude"
    @test first.(f.plot.positions[]) ≈ fftshift(fftfreq(fft(x)))
    @test last.(f.plot.positions[]) ≈ fftshift(abs.(samples(fft(x))))
    f = M.plot(fft(x); db=false, wrap=false)
    @test first.(f.plot.positions[]) ≈ domain(fft(x))
    @test_throws ArgumentError M.plot(fft(x); db=false, ylims=20)
    @test ylims_of(M.plot(fft(signal(zeros(64), 8000))).axis) == (-50, 0)
    @test M.plot(rfft(real(x))).plot isa M.Lines
    f = M.plot(fftshift(fft([x -x])))
    @test length(f.axis.scene.plots[1].plots) == 2
    @test M.scatter(fft(x)).plot isa M.Scatter
  end

  @testset "psd" begin
    f = psd(x)
    @test f isa M.Makie.FigureAxisPlot
    @test f.plot isa M.Lines
    @test f.axis.xlabel[] == "Frequency"
    @test f.axis.ylabel[] == "Power spectral density (dB/Hz)"
    lo, hi = ylims_of(f.axis)
    @test hi - lo ≤ 50
    lo, hi = ylims_of(psd(x; ylims=20).axis)
    @test hi - lo ≤ 20
    @test ylims_of(psd(x; ylims=(-100, 0)).axis) == (-100, 0)
    @test xlims_of(psd(x; xlims=(4000, 8000)).axis) == (4000, 8000)
    @test xlims_of(psd(real(x); xscale=:log10, xlims=(1000, 10000)).axis) == (1000, 10000)
    @test ylims_of(psd(signal(zeros(4096), 8000)).axis) == (-50, 0)
    f = psd(real(x); xscale=:log10, color=:red)
    @test f.axis.xscale[] === log10
        f = psd(real(x))
    @test psd!(2 .* real(x)) isa M.Lines
    @test length(f.axis.scene.plots) == 2
    f = psd(real([x -x]))
    @test length(f.axis.scene.plots[1].plots) == 2
    fig = M.Figure()
    @test psd(fig[1,2], x) isa M.Makie.AxisPlot
    ax = M.Axis(fig[1,1])
    @test psd!(ax, x) isa M.Lines
    @test psd(samples(x); fs=framerate(x)).plot isa M.Lines
    f = M.plot(psd(x; backend=:data))
    @test f.axis.ylabel[] == "Power spectral density (dB/Hz)"
  end

  @testset "specgram" begin
    f = specgram(x)
    @test f isa M.Makie.FigureAxisPlot
    @test f.plot isa M.Heatmap
    @test f.axis.xlabel[] == "Time"
    @test f.axis.ylabel[] == "Frequency"
    @test any(c -> c isa M.Colorbar, f.figure.content)
    z = pow2db.(specgram(x; backend=:data).power)
    cmax = ceil(maximum(z) / 5) * 5
    @test f.plot.tfcolorrange[] == M.Vec2f(cmax - 50, cmax)
    @test specgram(x; crange=30).plot.tfcolorrange[] == M.Vec2f(cmax - 30, cmax)
    @test Tuple(specgram(x; colorrange=(-80, -20)).plot.tfcolorrange[]) == (-80, -20)
    @test specgram(samples(real(x)); fs=framerate(x), colormap=:magma).plot isa M.Heatmap
    fig = M.Figure()
    @test specgram(fig[1,1], x) isa M.Makie.AxisPlot
    @test !any(c -> c isa M.Colorbar, fig.content)
    @test specgram!(M.Axis(fig[1,2]), x) isa M.Heatmap
    f = M.plot(specgram(x; backend=:data))
    @test f.plot isa M.Heatmap
    @test f.axis.xlabel[] == "Time"
    f = M.plot(tfd(real(x), Spectrogram(nfft=512, noverlap=256)); crange=40)
    @test f.plot isa M.Heatmap
    @test f.axis.ylabel[] == "Frequency"
    @test f.plot.tfcolorrange[][2] - f.plot.tfcolorrange[][1] ≤ 40
    f = M.plot(tfd(real(x), Spectrogram(nfft=512, noverlap=256)); cscale=:linear)
    @test f.plot.tfcolorrange[] === M.Makie.automatic
    f = specgram(x; xlims=(0, 0.1), ylims=(4000, 8000))
    @test xlims_of(f.axis)[1] == 0
    @test xlims_of(f.axis)[2] ≈ 0.1
    @test ylims_of(f.axis) == (4000, 8000)
    f = M.plot(tfd(real(x), Spectrogram(nfft=512, noverlap=256)); xlims=(0, 0.1), ylims=(4000, 8000))
    @test xlims_of(f.axis)[1] == 0
    @test xlims_of(f.axis)[2] ≈ 0.1
    @test ylims_of(f.axis) == (4000, 8000)
    @test specgram!(M.Axis(M.Figure()[1,1]), x; ylims=(4000, 8000)) isa M.Heatmap
    M.save(joinpath(mktempdir(), "specgram.png"), specgram(x))
  end

  @testset "freqz" begin
    flt = fir(127, 15kHz; fs=44.1kHz)
    f = freqz(flt; fs=44.1kHz)
    @test f isa M.Makie.FigureAxisPlot
    mag, phase = axes_of(f.figure)
    @test mag.ylabel[] == "Response (dB)"
    @test phase.ylabel[] == "Phase (radians)"
    @test phase.xlabel[] == "Frequency"
    lo, hi = ylims_of(mag)
    @test (lo, hi) .+ 0.0 == (hi - 53, hi)
    @test hi ≈ maximum(amp2db.(abs.(freqz(flt; backend=:data).h))) + 3
    freqz!(fir(63, 10kHz; fs=44.1kHz); fs=44.1kHz, color=:red)
    @test length(mag.scene.plots) == 2
    @test length(phase.scene.plots) == 2
    freqz!(f.figure, flt; fs=44.1kHz)
    @test length(phase.scene.plots) == 3
    freqz!((mag, phase), flt; fs=44.1kHz)
    @test length(mag.scene.plots) == 4
    freqz!(phase, flt; fs=44.1kHz, show=:phase, unwrap=false)
    @test length(phase.scene.plots) == 5
    @test all(p -> -π <= p[2] <= π, phase.scene.plots[5].positions[])
    @test_throws ArgumentError freqz!(phase, flt)
    @test_throws ArgumentError freqz!((mag, phase), flt; show=:mag)
    f = freqz(flt; show=:mag, xscale=:log10, fs=44.1kHz, ylims=(-60, 5))
    ax = only(axes_of(f.figure))
    @test ax.ylabel[] == "Response (dB)"
    @test ax.xscale[] === log10
    @test ylims_of(ax) == (-60, 5)
    freqz!(flt; show=:mag, xscale=:log10, fs=44.1kHz)
    @test length(ax.scene.plots) == 2
    f = freqz(flt; fs=16000, ylims=(-30, 3), xlims=(0, 3000), axis=(title="Filter",))
    mag, phase = axes_of(f.figure)
    @test xlims_of(mag) == (0, 3000)
    @test xlims_of(phase) == (0, 3000)
    @test ylims_of(mag) == (-30, 3)
    @test phase.title[] == "Filter"
    M.xlims!(phase, 500, 2500)
    @test xlims_of(mag) == (500, 2500)
    M.xlims!(mag, 1000, 2000)
    @test xlims_of(phase) == (1000, 2000)
    freqz!(flt; fs=16000, xlims=(0, 3000))
    @test length(mag.scene.plots) == 2
    f = freqz(flt; show=:phase)
    @test only(axes_of(f.figure)).ylabel[] == "Phase (radians)"
    @test_throws ArgumentError freqz(flt; show=:foo)
    @test_throws ArgumentError freqz!(M.Figure(), flt)
    fig = M.Figure()
    freqz(fig[1,2], flt, [1.0])
    @test length(axes_of(fig)) == 2
    @test length(axes_of(M.plot(freqz(flt; backend=:data)).figure)) == 2
    @test length(axes_of(freqz(iir(4, 0, 5kHz; fs=44.1kHz); fs=44.1kHz).figure)) == 2
    @test ylims_of(axes_of(freqz([0.0]).figure)[1]) == (-50, 0)
    M.save(joinpath(mktempdir(), "freqz.png"), freqz(flt))
  end

end
