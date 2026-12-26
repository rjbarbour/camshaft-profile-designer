# Changelog

Each release has a tag that matches its version. "Interface and results" lists anything that could change what a program using the library does or gets, including a figure that moves while the code that calls it still works.

## Unreleased

### Interface and results

- `solve` and `duration_at` give slightly different figures. Duration is now measured between samples, so a lobe has the duration asked for; it used to come out up to about 0.03° long. On `examples/flat.json` the opening main angle goes from 74.5195° to 74.5107°, peak acceleration from 14.3054 to 14.3089 µm/deg², and the least convex radius from 5.0499 to 5.0462 mm.
- `nose_stress_when_slow_mpa` uses your spring's force at full lift if the specification gives a spring. Without one it is unchanged.
- The command line exits with 141 when whatever reads its output stops early. It used to print a traceback.
- A report always has `not_checked`. Other new parts of a report appear only if the specification asks for them.

### Added

- A spring check over the whole lift curve, with `spring_force_shut_n` and `spring_rate_n_per_mm`, and `loads.spring_margin` for any lift curve.
- Contact stress along the whole lobe, with an optional limit of your own.
- A screen for contact loss with flexible valve gear, with `valve_gear`, and `valve_motion.csv`.
- `job-sheet.txt` and `lift-table.csv` for a cam grinder, and a check that the grinding wheel fits a hollow flank.
- `limits`, for limits of your own on the sharpest radius, seating velocity and ramp height.
- A list of the functions that other programs can rely on, in the README, with tests that guard them.

## 0.1.0

First version: lift curves, flat and roller followers, first sums on spring force and contact stress, DXF and CSV files, and the command line.
