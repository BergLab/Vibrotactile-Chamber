# Vibrotactile chamber

Hardware files and accelerometer analysis code for a vibrotactile stimulation chamber for awake rats.

- [hardware/cad/AFIT-DMK-001776.stp](hardware/cad/AFIT-DMK-001776.stp): STEP assembly of the chamber, 17 distinct parts in 44 placements. Open it as an assembly in a CAD program to select individual parts.
- [hardware/README.md](hardware/README.md): commercial components and signal assignments.
- `hardware/firmware/`: Arduino sketches for the stimulation controller (`ChamberCalibrationCode`) and a compatible ADXL357 logger (`Vibrotactilechamber_ADXL357`).
- [main.m](main.m) and `analysis/`: MATLAB code for the accelerometer results in the manuscript (Tables 1 and 2, the accelerometer data in Figures 1-3, and the 64, 128 and 250 Hz calibration results).

The recordings are not included. 

## Running the analysis

Run `main.m` in MATLAB, or run the sections in order with Ctrl+Enter. The script prompts for the two recording folders. To run without dialogs, set `rawDir` and `liveDir` in the workspace first. Outputs go to `output/` unless you set `out`. The code uses Signal Processing Toolbox and Statistics and Machine Learning Toolbox and was tested with MATLAB R2026b.

| Section | Function | Inputs | Gives |
|---|---|---|---|
| 1 | `calibration` | `rawDir`: `Pos1_Accelerometers.bin` to `Pos5_Accelerometers.bin` (cadaver calibration, one file per position) | Table 1 (`table1.csv`), position means for Figures 1d and 2 (`position_means.csv`), 64/128/250 Hz summaries and across-position waveform RMS differences (`frequency_summary.csv`), burst-train residual ratios for Figure 3b-c and their consistency across drive settings and positions (`residual_consistency.csv`) |
| 2 | `lateral_motion` | `rawDir`, section 1 | Lateral relative to vertical displacement (`lateral_xy_summary.csv`) |
| 3 | `live_motion` | `liveDir`: `ProcessedData.mat` and the combined triaxial accelerometer, time and TTL streams of the awake-rat session; section 1 | Table 2 (`table2.csv`), data for Figure 3d, and matched live/cadaver comparisons (`matched_platform_motion.csv` and `matched_recovery.csv`) |
| 4 | `plot_figure1` | section 1 | Figure 1d drawn from the data |
| 5 | `plot_figure2` | `rawDir`, section 1 | Figure 2 drawn from the data |
| 6 | `plot_figure3` | `rawDir`, sections 1 and 3 | Figure 3 drawn from the data |
| 7 | `render_figures` | `layoutDir`: author-held `Figure1.fig` and `Figure2.fig` | Manuscript Figures 1 and 2 as PNG |

Set `layoutDir` to run optional section 7. The author-held layouts of Figures 1 and 2 hold the photograph, CAD rendering, signal-flow diagram, and panel arrangement. Sections 1 to 6 compute the accelerometer results and draw Figure 1d and Figures 2 and 3 using the recording inputs alone.

## Analysis functions

| File | Role |
|---|---|
| `read_accelerometer.m` | Reads CRC-checked ADXL357 packets (time, X, Y, Z, TTL) |
| `segment_protocol.m` | Finds the 105 one-second bursts and 60 burst trains in a calibration file |
| `measure_burst.m` | Displacement, harmonic coefficients, mechanical delay and rise time of one burst |
| `coherent_thd.m` | THD from repeat-averaged harmonics, with a noise-limited upper bound |
| `rms_settling.m`, `rms_decay.m`, `rms_envelope.m`, `carrier_amplitude.m` | Settling time, RMS decay constant and the amplitude envelopes they use |
| `measure_train.m` | Residual ratio across the gap between bursts 5 and 6 of a train |
| `harmonic_displacement_um.m` | Peak-to-peak displacement from fitted acceleration harmonics |
| `plot_figure1.m`, `plot_figure2.m`, `plot_figure3.m` | Figure 1d and Figures 2 and 3 drawn from the data |
| `figure2_*.m` | Data preparation, spectrogram, layout and colorbar label for Figure 2 |
