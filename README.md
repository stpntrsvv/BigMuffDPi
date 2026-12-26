# Single-Rate Virtual Analog Modeling of Four-Stage Guitar Distortion in Real Time on a Cortex-M4F

Stepan Tarasov, ITMO University

## Audio

Run `python3 paper/taslp/listen.py` and play `paper/taslp/audio/Comparison.wav` for a sample-aligned comparison of the same four-second E-major chord in seven versions. Each playback is followed by 0.5 seconds of silence before the next one. The individual files are 48-kHz, 16-bit mono PCM. The six output files share one gain factor. The dry input is peak scaled separately. No amplifier, cabinet simulation or postprocessing effect was applied. Levels and checksums are in `paper/taslp/audio/levels.csv`.

| Start (s) | File | Source |
|---:|---|---|
| 0.0 | Dry.wav | Centered chord, normalized for playback |
| 4.5 | Joint100.wav | Coupled six-variable solver, 100 mV peak |
| 9.0 | Frozen100.wav | STM32G474 kernel with frozen offset, 100 mV |
| 13.5 | Tracked100.wav | STM32G474 kernel with history correction, 100 mV |
| 18.0 | Joint200.wav | Coupled six-variable solver, 200 mV peak |
| 22.5 | Frozen200.wav | STM32G474 kernel with frozen offset, 200 mV |
| 27.0 | Tracked200.wav | STM32G474 kernel with history correction, 200 mV |

The source notes are from [cluesurf/wavebase](https://github.com/cluesurf/wavebase), identified as public domain by the collection. The dry chord is in `simulation/samples/e_major_chord`. The STM32 signals are digital waveform captures of the kernel in Section VI. They retain the differences in processor arithmetic. The separate continuous streaming tests measure time and buffer delivery.

## Run the audio tests

Use Python 3.11 or later with a C11 compiler and the packages in requirements.txt. The recorded environment was Python 3.14 on macOS arm64. Run from the repository root. Verify SHA256SUMS before regenerating files.

```sh
shasum -a 256 -c SHA256SUMS
python3 -m pip install -r requirements.txt
python3 paper/muff/audit.py
python3 paper/taslp/music.py --public-only > chord.csv
python3 paper/taslp/imd.py
python3 paper/taslp/folding.py
python3 paper/taslp/listen.py
python3 paper/taslp/plot_audio.py
python3 paper/taslp/check_audio.py
```

The last four source recordings in Table V are private. Their SHA-256 hashes and per-band measurements are included. For an exact rerun of those rows, set MUFF_STEMS and MUFF_DI as described in Baseline.md and run music.py without --public-only. The public-only option recomputes the first row of Table V and the three associated subbands. It leaves the archived full CSV intact. The plotted private points use those archived measurements.

## Evidence map

| Article | Inputs and calculation |
|---|---|
| Sections II–IV, Tables I–II | simulation/ngspice/big_muff_v3.inc, simulation/generate_composed_frontend_fixture.py, src/composed_frontend_benchmark.c |
| Table III and Fig. 3 | paper/muff/data/grid.csv, derivatives.csv |
| Table IV | paper/muff/data/guitars.csv |
| Table V and Fig. 4(a) | paper/taslp/data/music.csv. The magnitude error is 100 times the square root of numerator divided by denominator. Upper band edges are excluded. |
| Section V, two-tone test | paper/taslp/data/imd.csv. For each order, model and level, take the square root of half the sum of squared peak errors. |
| Fig. 4(b) | paper/taslp/data/folding.csv. Each tone is sampled at its own simulation rate. The tracked host uses one step at 48 kHz. Factors 1, 2, 4 and 16 are offline coupled calculations. The field level_dbc is the aggregate line level after any decimation. The field native_dbc measures the same frequencies at the solver rate before decimation. The earlier_dbc control uses 300–400 ms. |
| Fig. 5 | paper/muff/data/refine.csv |
| Table VI | paper/muff/data/spice.csv, spice_convergence.csv |
| Tables VII–VIII and Fig. 6 | simulation/experiments/g474_dwt and paper/muff/data/physical_reduction.csv |
| Tables IX–X and Figs. 7–8 in the accompanying Timing.pdf | simulation/experiments/muff_stream and simulation/experiments/muff_long |

The baseline firmware and measurements are from [revision bb754c1b1743](https://github.com/stpntrsvv/BigMuffDPi/tree/bb754c1b17430bce80d2a2b09136787d7fa40605). Baseline.md records commands and numbering for that earlier set of experiments. Use the map above for the revised manuscript. New code and data are in paper/taslp. The model running on the microcontroller always uses one step per audio sample.
