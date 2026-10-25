# NEC5 Runner and Results Visualizer

**By Walter Dittel Mora (KC1ZQR)**

A MATLAB toolkit for running **NEC-5** antenna models straight from a spreadsheet and exploring the results in a modern interface. It is based on the workflow of the legacy EZNEC application, with faster processing and a refreshed UI.

The majority of the code in this repository was written during mid-Summer 2026. 

> ## ⚠️ NEC-5 is not included in this repository
>
> This repository does **not** contain Lawrence Livermore National Laboratory's (LLNL) NEC-5 engine or its technical manuals. That software is available only under license from LLNL and is subject to strict export-control restrictions. Redistributing it here would violate the license agreement.
>
> To use this toolkit you must obtain your own NEC-5 license and executable from LLNL (see [Acknowledgments](#acknowledgments)) and point the software at it.

---

## Contents

| File | Purpose |
|---|---|
| `nec5Handler.m` | Core class: reads the spreadsheet, writes the NEC deck, runs NEC-5, parses the output, and produces plots and files |
| `app1.mlapp` | Main interface app: run models, view results, update the spreadsheet |
| `optimizationTuner.m` | Genetic algorithm for tuning a fan dipole (or any antenna system made of thin-wire elements) to resonate on its design bands |

## Features

- **Spreadsheet-driven models.** Define geometry and run settings in a Google Sheet or a local `.xlsx` file.
- **Units in the headers.** Write `X1(mm)`, `Diameter(mm)`, `Z2(ft)` and so on. Lengths are converted to meters before NEC sees them. Supported units: `m`, `cm`, `mm`, `in`, `ft`.
- **Real ground.** Soil conductivity and dielectric constant are read from the Run sheet and written as a Sommerfeld/Norton ground. Perfect ground and free space are also supported.
- **Voltage or current source.** Use a `FeedCurrent` (A) or `FeedVoltage` (V) column. The source is placed at the center of the chosen segment.
- **Far-field viewer.**
  - 3D wireframe pattern, color-coded by gain, with the ground plane.
  - Azimuth and elevation cuts shown one at a time, with 5° sliders for both angles.
  - A trace point with a readout of the gain at that direction.
  - A compressed dB scale in the style of EZNEC, with the polar rings labeled in dBi.
- **View Antenna tab.** 3D wireframe of the structure with the ground plane and the feed point.
- **Parallel SWR sweep.** The sweep is split across workers. The SWR plot has a fixed scale and a draggable trace point that shows SWR, impedance (R + jX, |Z|) and return loss.
- **Wire currents.** Print the current on every segment, or on selected wires, and save it to CSV.
- **Run folders.** Every run gets its own folder with the deck, NEC output, results and plots.
- **Local spreadsheet copy.** The sheet is stored locally and refreshed only when you press the update button, so runs no longer wait on the network.

## Requirements

- **MATLAB** (developed on R2026).
- **Parallel Computing Toolbox** for parallel SWR sweeps (optional; sweeps run serially without it).
- **A licensed NEC-5 executable**, obtained separately from LLNL.
- **Google Sheets access through MATLAB**, or a local `.xlsx` file. The spreadsheet should be set up according to the guidelines.
- Developed and tested on **Windows**.

## Getting started

1. Obtain a NEC-5 license and executable from LLNL.
2. Clone this repository and add it to your MATLAB path.
3. Create a spreadsheet as described under [Spreadsheet format](#spreadsheet-format).
4. Run a model:

```matlab
r = nec5Handler("https://docs.google.com/spreadsheets/d/<SHEET_ID>/edit", ...
                "C:\path\to\NEC5CL_x13.exe", ...      % your licensed NEC-5 executable
                fullfile(pwd, "Runs"));               % parent folder for run folders

r.RunName = "Run1";
r.run();                       % model, far-field plots, saved results

r.printWireCurrents();         % currents on every segment

r.SweepWorkers = 0;            % pool size for the sweep (0 = MATLAB default, highly reccomended)
r.sweepSwr(7.0, 7.3, 0.005);   % start, stop, step in MHz
```

Or use the main interface app, `app1.mlapp`.

## Spreadsheet format

The workbook needs two sheets, named exactly **Geometry** and **Run**.

### Geometry sheet

One row per wire. The row order is the NEC tag number, so the feed wire is identified by its row number.

| Wire | Segments | X1(mm) | Y1(mm) | Z1(mm) | X2(mm) | Y2(mm) | Z2(mm) | Diameter(mm) | Name |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 11 | … | … | … | … | … | … | 2 | Element 1 |

- Put the unit in parentheses after the column name. A header without a unit is read as meters.
- The sheet gives the wire **diameter**; the radius NEC needs is computed for you.
- `Name` is optional.

### Run sheet

| Column | Meaning |
|---|---|
| `FeedWire` | Tag number (Geometry row) of the source wire |
| `FeedSegment` | Segment on that wire that holds the source |
| `FeedCurrent` | Source current in amps (use this **or** `FeedVoltage`; current wins if both are filled) |
| `FeedVoltage` | Source voltage in volts |
| `StartMHz` | Frequency for the single-frequency run, and the start of a sweep |
| `StepMHz` | Frequency step for sweeps |
| `GroundType` | `Real`, `Perfect` or `Free space` |
| `Conductivity` | Soil conductivity in S/m (a header containing `mS` is read as mS/m) |
| `DielectricConstant` | Relative dielectric constant of the soil |

Soil columns are found by name, so `Soil Conductivity (S/m)` works as well as `Conductivity`. If conductivity and dielectric constant are present and there is no type column, the ground is treated as real. If no ground columns are found, the model runs in free space.

## Output

Each run creates a folder under the parent folder you chose:

```
Runs/<RunName>/
    model.nec                  NEC input deck
    nec.out                    NEC-5 output
    results.mat                Results
    farfield.csv               Far-field gain table
    farfield_3d.png            3D pattern
    farfield_azimuth_cut.png   Azimuth cut
    farfield_elevation_cut.png Elevation cut
    geometry_3d.png            View Antenna image
    farfield_pattern.fig       Interactive far-field window
    wire_currents.csv          Written by printWireCurrents
    swr.csv, swr_plot.png      Written by sweepSwr
    swr_plot.fig
    swr/chunk_NN/              Per-worker sweep decks and outputs
```

## Updating the spreadsheet

The sheet is read from the web once and stored locally. Every run after that uses the stored copy and does not touch the network. After editing the online sheet, update the stored copy:

```matlab
r.updateSpreadsheet();                                  % from code
nec5Handler.updateSpreadsheetCache(sheetUrl);           % without a runner
```

The interface app has an update button that does the same thing. The new data applies to every run from that point on.

## Antenna tuning: `optimizationTuner.m`

`optimizationTuner.m` is a genetic algorithm that tunes a fan dipole, or any other antenna system built from thin-wire elements, so that it resonates on its designed bands.

<!-- TODO: add usage details for optimizationTuner.m: what it optimizes (element lengths?), the fitness function, population/generation settings, and an example call. -->

## Acknowledgments

This project would not exist without the people who built the Numerical Electromagnetics Code and the institutions that keep it available.

- **Gerald J. Burke and Andrew J. Poggio**, who created NEC at Lawrence Livermore National Laboratory. Their method-of-moments code has been the foundation of antenna modeling for decades.
- **The scientists and engineers of the U.S. Department of Energy and Lawrence Livermore National Laboratory** who developed, validated and maintained NEC through each of its versions, up to NEC-5.
- **LLNL's Innovation and Partnerships Office (IPO)**, for making NEC-5 available for licensing so that individual users like me in academia and from the general public can use it for advanced electromagnetics simulation.
- **Roy Lewallen, W7EL**, whose EZNEC set the standard for a friendly NEC interface and inspired this one.

------------------------------------------------------------------------------------------------------------------------------------------


## Disclaimer

This is an independent project. It is not affiliated with, endorsed by, or supported by LLNL, the U.S. Department of Energy, or the authors of EZNEC. Results come from NEC-5 and depend on how the model is built, so check them against measurements and your own judgment before relying on them.

## License

<!-- TODO: add a LICENSE file and name it here. -->
The code in this repository is released under the license in the `LICENSE` file. That license covers only the code in this repository. NEC-5 is licensed separately by LLNL and is not part of it.
## Because this repo is private, there is no license as of now.

---

