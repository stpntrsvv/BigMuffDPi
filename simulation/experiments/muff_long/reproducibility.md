# Extended streaming test

This test is separate from the earlier repeated attack. It uses the same
three external renders as the long host experiment. No external recording,
sample payload or personal project file is included here.

## Files

For each of left200, right200 and answer200 the input was a continuous
13,760,000-sample stream. Each row in the corresponding chunks table covers
16,000 samples or 500 half-buffers. The fields are the CRC-32 of the packed
input bytes, the maximum recorded processing time, the sum of the times
and the cumulative number of processing intervals over 113,312 cycles.
All times are processor cycles. The summaries also give the source file hash,
the hash of the 12-bit codes stored as little-endian unsigned 16-bit words,
and the hash of the image run from volatile memory.

The callback reads each physical ADC word. It then substitutes the stored
input code before the synchronous interference filter. The DAC connection
is internal. The timed interval includes replay decoding, ADC reads, filtering,
DSP and DAC buffer writes. Bookkeeping and CRC updates run afterward. Timing
includes any bus interference caused by SWD. A missed interval and finding
the DMA pointer in the destination half after the write are different
observations. Neither is an acoustic dropout count.

## Reproduction

Run analysis.py from this folder with NumPy and Matplotlib to rebuild the plot.
Use manuscript.py to recreate the LaTeX rows. To repeat measurements on
dedicated hardware, set MUFF_STEMS to the source folder and configure CMake
from the project root. Archive existing raw run directories separately before
repeating a test. One board connected to ST-Link is required. The experiment
resets that board and uses volatile memory only.

```sh
python3 run.py prepare left200 --stem l --mv 200
(cd ../../raw/muff_long/left200 && openocd -f bench.cfg)
python3 run.py collect left200
python3 verify.py left200
```

For the other tracks use right200 with --stem r and answer200 with
--stem answer. Each run begins at rest and has no pause for a host refill.
A queue underrun, bad CRC or an incomplete run invalidates that run.
The lower panel of Table IX uses the four-slot DAC queue described below.

## Controls and phase measurements

The fixed excerpt starts at sample 4,320,000 of the left track at 48 kHz.
Use control.py with --start in samples, --stem and --mv as in controls.csv.
The 12,000 codes have the gain of the full track. Each trial uses the same
muff_stream binary as the short attack. Its input is loaded before the
timer starts. For example, from this folder run

```sh
python3 control.py fixed200 --stem l --start 4320000 --mv 200
(cd ../../raw/muff_stream/fixed200 && openocd -f bench.cfg)
python3 ../muff_stream/stream.py collect fixed200
```

Repeat for the other rows and run controls.py after all eight captures.
Run verify.py controls to check the original inputs and firmware images.
The hot excerpts are exploratory. For each part, profile_host.py finds
counts of adaptive decisions in a separate host model. The selected window
maximizes the 200-mV count of damped solves (other) over 16,000 samples.
The test uses the first 12,000 samples of that window at both gains.

The experimental muff_early target uses the same 32-sample ADC half-buffer
and computes and stores four groups of eight successive outputs. To repeat
the full left run use run.py prepare earlyleft --stem l --mv 200 --early,
then use earlyleft in the OpenOCD, collect and verify steps. Repeat with
earlyright and --stem r, then earlyanswer and --stem answer. The two pilots
use --start 270 --count 20 and --start 505 --count 24. Here the start and
length are in units of 16,000 samples.

The DWT origin precedes the TIM6 enable. For zero-based block k and offset
j in {0, 8, 16, 24}, the firmware checks completion against the conservative
cycle boundary (32(k+2)+j) times 3541, relative to this origin. This is one
sample period before the corresponding nominal DMA request. Differences
use modular 32-bit cycle arithmetic. A nonpositive margin counts as late.
The two phase counters measure the end of all input reads and the end
of each group of DAC buffer stores, respectively. The usual whole-block
counter still measures the complete 32-sample callback. Its budget is
unchanged. No waveform was acquired at the output pin.

## Synchronization failure on the answering part

A matching input CRC certifies the replay sequence, not the DMA schedule.
The earlyanswer run lost synchronization. Both flags were pending in four
interrupts and the accumulated period excess was 113,312 cycles. Once the
observed destination half no longer matches block parity, the original phase
deadlines are invalid. The raw phase counts remain in the CSV for diagnosis.
Table IX uses the two schedules that write 32 samples per block.

To reproduce the short test, use --stem answer --mv 200 --start 450 --count 16.
Use --early for stress1 and stress2, and omit it for stressbase. Each trial
starts from reset on the same 256,000 input codes. The first two runs lost
synchronization. The third retained the expected ordering.

## Buffered output and DMA regression

The muff_queue target uses four 32-sample DAC slots. The ADC still fills
alternating 32-sample halves. At each ADC interrupt, the firmware checks
the expected flag and both DMA positions, copies 32 ADC words to a private
slot and pends a lower-priority PendSV exception. PendSV processes pending
blocks in arrival order, with the same digital substitution as before.
The DAC slot for block k is k modulo four. Its previous contents have
already been transferred when the ADC finishes block k.

The first copy and output boundaries are 2 and 4 block periods after the
timer origin. Both advance by 113,312 cycles per block. The DAC request
for the first output word of block k is nominally one sample after the
output boundary. These checks include waiting behind earlier blocks.
A nonpositive margin stops the run. The queue counter includes any block
in service. Four extra interrupts drain the DAC ring at the end. The
checked_slots count tracks the slot boundaries observed during DMA.
It does not verify an external analog waveform.

The durations in *_chunks.csv for this target cover the PendSV processing
of one block, including any interruption during that interval. The short
ADC handler is timed separately through min_copy_margin. The irq_delta
field measures accumulated ADC interrupt drift in cycles using modular
subtraction. The period_delta field still concerns processing starts,
which now occur in PendSV. The queue CRC covers the eleven words from
produced through queue_depth in the order given in the summary header.

Run the processor-independent test from simulation/experiments/muff_long.

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror queue_test.c -o queue_test
./queue_test
```

On a dedicated board repeat the 256,000-sample control as follows.

```sh
python3 run.py prepare qtest1 --queued --stem answer --mv 200 --start 450 --count 16
(cd ../../raw/muff_long/qtest1 && openocd -f bench.cfg)
python3 run.py collect qtest1
python3 verify.py qtest1
python3 queue_checks.py qtest1
```

Repeat under tag qtest2. The comparison recheck uses --early in place
of --queued. For full runs use qanswer, qleft and qright with --queued,
--stem answer, l and r respectively, omitting --start and --count.
The full runs begin from rest. queue_checks.py without arguments compares
the five buffered runs with the corresponding earlier input streams.
