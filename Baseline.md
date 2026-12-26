# Numerical and timing data for the Big Muff Pi V3 study

The tables below refer to the English IEEE-format manuscript. Paths are
relative to the extracted directory. The data analysis does not require a board.
The hardware is needed only to obtain new measurements.

## Working environment

The numerical scripts were run with Python 3.14, NumPy 2.5.3, SciPy 1.18.1,
Matplotlib 3.11.1 and Apple Clang 17 on arm64. Use a C11 compiler available
as cc. The scripts use Unix shared libraries. Run from a working copy
of the extracted archive because several commands regenerate CSV files.

```sh
python3 -m pip install -r requirements.txt
python3 simulation/experiments/muff_boundary/check.py
python3 paper/muff/study.py
python3 paper/muff/validate.py
python3 paper/muff/spectrum.py
python3 simulation/experiments/muff_stream/summarize.py --replay-only
python3 paper/muff/plots.py
python3 simulation/experiments/muff_long/analysis.py
python3 simulation/experiments/muff_long/queue_checks.py
python3 simulation/experiments/muff_long/manuscript.py
python3 paper/muff/audit.py
```

## Evidence map

| Item | Inputs and files |
|---|---|
| Circuit and schedule | simulation/ngspice/big_muff_v3.inc gives the passive topology. The numerical device laws are in simulation/q3_model.py, simulation/muff_frontend_model.py and simulation/muff_complete_model.py. The embedded calculation is in src/composed_frontend_benchmark.c. |
| Table III and Fig. 3 | paper/muff/data/grid.csv. The joint reference is implicit. The seven alternatives are listed below. |
| Coefficient check | paper/muff/data/derivatives.csv. The four history columns are in siemens and ordered C9, C8, C3 and C2. |
| Table IV | paper/muff/data/guitars.csv contains the numerical output summary and SHA-256 identifiers. The three virtual-instrument tracks and separate guitar take are not redistributed. |
| Table V | paper/muff/data/spice.csv and spice_convergence.csv. The suffix 16 or 32 on an ngspice result denotes the maximum internal step as a fraction of one nominal sample period. The candidate labels ten and six denote the coupled references. |
| Fig. 4 | paper/muff/data/refine.csv. Integer tags are time-step refinement factors. The comparison column specifies the reference factor. |
| Table VI and Fig. 5 | simulation/experiments/g474_dwt/metrics.csv and cycles.csv. Use the capture rows. linear is frozen, dynamic is tracked, and ccm is tracked with code and constants in CCM. |
| Table VII | paper/muff/data/physical_reduction.csv. Six is the coupled reduced model, ten restores all transistor junctions. |
| Table VIII and Fig. 6 | simulation/experiments/muff_stream/replay.csv and the six io_100 and io_200 traces. |
| Table IX and Fig. 7 | simulation/experiments/muff_long contains per-window timings, counters, input hashes and replay instructions in reproducibility.md. The upper rows use left200, right200 and answer200. The lower rows use qleft, qright and qanswer. |
| Table X | paper/muff/data/spectrum.csv contains the output line amplitudes and ratios for the two single-tone tests. The tracked column uses the host firmware kernel. The other columns use the coupled six-variable solver. |
| Processor captures | simulation/raw/g474_dwt/complete and simulation/raw/muff_stream. Checksum verification is included in audit.py. |

The input chord is a 48-kHz, 16-bit, mono file. The six source notes and
attribution are described in simulation/samples/e_major_chord/README.md.
The separate 10,643,479-sample guitar take is not distributed. The provided
double_di.csv and candidate_di.csv are the measurements for that take.
The file SHA-256 is
1dd853a97bd799ca7ba3ff24510a2bd9000fc8166e55e8dce9e36f2ba4fb9954.
It does not enter the 162-case grid, the refinement test or any processor test.
With a local copy of that file the two host commands are

```sh
python3 simulation/experiments/muff_boundary/reference.py /path/to/dry_48k_mono.wav
python3 simulation/experiments/muff_boundary/candidate.py /path/to/dry_48k_mono.wav
```

## Spectral folding

Run `python3 paper/muff/spectrum.py` to regenerate Table X. At each rate
the input is a sampled 100-mV peak sinusoid lasting 600 ms. The controls
are 0.5, 0.5 and 0.8. The sinusoids drive the solver directly.
The coupled solver recomputes the BDF2 conductances for each rate.
At factors 2, 4 and 16 the output passes through SciPy resample_poly
with a Kaiser window (beta 8.6) before measurement at 48 kHz.

A 100-ms periodic Hann window starting at 400 ms gives a 10-Hz bin
spacing. The amplitude ratio uses the output fundamental of the same
run. The field line_dbc equals 20 log10(line_v / fundamental_v).
The field native16_dbc records the original harmonic before decimation
at 768 kHz. The CSV also contains the intermediate fourfold calculation.
The levels apply to the selected bins. They do not sum to a broadband
aliasing estimate.

## Firmware coefficients and netlists

The sample loop is in src/composed_frontend_benchmark.c. The tracked
build defines MUFF_DYNAMIC_LOAD. To regenerate the Sustain 0.5, Tone 0.5,
Volume 0.8 coefficients in a working copy, run

```sh
python3 simulation/generate_composed_frontend_fixture.py --weact-mid
```

The generated header is include/composed_frontend_fixture_weact_mid.h.
Its composed_port_history array contains the bias followed by the four
history weights. The last weight rounds to zero in binary32.

Two standalone ngspice decks contain the 1-kHz, 100-mV test at the finer
step limit. Run each from a separate working directory to keep result.raw.

```sh
root="$PWD"
for model in matched native; do
    mkdir -p "build/$model"
    (cd "build/$model" && ngspice -n -b "$root/simulation/ngspice/muff_1khz_${model}.cir")
done
```

## Independent circuit simulation

Use ngspice 47 in batch mode. These commands reproduce the eight sinusoidal
inputs without external audio. They write tones.csv and tones_convergence.csv
next to the archived results. Compare rows for the same stimulus and peak.
The matched netlist uses explicit Ebers--Moll and antiparallel diode
equations. The native netlist uses the BC239 and D1N914 cards in models.lib.
Keep this distinction when interpreting the errors.

```sh
python3 paper/muff/spice.py --tones-only
python3 paper/muff/refine_spice.py --tones-only
```

For the private-input rows, set MUFF_STEMS to the local folder with
LP-l-v05.wav, LP-r-v05.wav and LP-answer-v05.wav. Set MUFF_DI to the
separate 48-kHz mono take. Use the files identified in guitars.csv.
Run guitars.py, spice.py and refine_spice.py from paper/muff, in that
order, without --tones-only. The three highest-energy windows start at the
zero-based 48-kHz sample indices given in the offset column. Guitar
source material, intermediate netlists containing waveform samples, and
rendered music are excluded from this archive except for the previously
identified test chord.

## Decoding the seven grid rows per condition

| Tag | Q2 base | Output port |
|---|---|---|
| frozen | Joint | Frozen offset |
| direct_load_only | Joint | Direct history |
| load_only | Joint | Total derivative |
| predicted | Extrapolated | Joint |
| both | Extrapolated | Frozen offset |
| direct | Extrapolated | Direct history |
| tracked | Extrapolated | Total derivative |

## Rebuilding the hardware targets

Use CMake 3.21 or later, Ninja, GNU Arm Embedded 12.3.1 with newlib-nano
and STM32CubeG4 1.6.1 with the device and HAL header submodules. Set
ARM_GCC_ROOT to the toolchain root if needed. From the project root run

```sh
cmake --preset g474 -DSTM32CUBE_G4=/path/to/STM32CubeG4
cmake --build --preset g474 --target capture_linear capture_dynamic capture_ccm muff_stream muff_long muff_early muff_queue
```

The relevant targets execute in volatile memory. A physical rerun resets the
processor and interrupts its current task. Timing commands for a connected
STM32G474 with ST-Link and OpenOCD 0.12.0 are in scripts/port_cycles.py and
simulation/experiments/muff_stream/stream.py. The stream test requires fresh
run directories. Keep the archived measurements separate. It uses internal
DAC routing. It does not measure the external analog output.

For the two primary kernel input levels, run the following only on a
dedicated bench. These commands do not write flash.

```sh
for mode in linear dynamic ccm; do
    for mv in 100 200; do
        python3 scripts/port_cycles.py "$mode" --mv "$mv" --capture --run || exit 1
    done
done
```
