# camshaft-profile-designer

Design a camshaft lobe from the command line or Python, and check that a flat or roller follower can run on it. You give lift, duration, base circle and follower size. You get the lift curve with velocity, acceleration and jerk, the lobe's outline as DXF and CSV, and first sums on spring force and contact stress.

It is a draft. No lobe from it has been made or run. Its sums agree with published worked examples, and on one engine cam it gives a lobe about as sharp as the published one; see [Compared with published cams](#compared-with-published-cams). It takes the valve gear as rigid, so it says nothing about spring surge, valve bounce or bending. Have a cam grinder check any lobe before it is cut.

## What do you want to do?

Install it first; it needs Python 3.10 or later and NumPy.

```sh
git clone https://github.com/rjbarbour/camshaft-profile-designer
cd camshaft-profile-designer
pip install .
```

### How do I design a camshaft profile?

Write an example specification, change its figures to yours, and design the lobe:

```sh
camshaft-profile-designer example > lobe.json
camshaft-profile-designer design lobe.json --out result
```

The second command prints a summary and writes `report.json`, `lift.csv`, `lift-table.csv`, `outline.csv`, `outline.dxf` and `job-sheet.txt` to `result`. The fields are listed under [Specification](#specification). You choose the lift, duration and ramps: the tool does not work out which ones suit your engine.

### Is my cam lobe too sharp for a flat follower?

```sh
camshaft-profile-designer design examples/too-sharp.json
```

This example opens 9 mm in 100 cam degrees on a 17 mm base circle. It fails both checks and says why:

```text
FAIL  lobe exists: the lobe would cross itself: lengthen the duration, lower the lift, enlarge the base circle or make the roller smaller
FAIL  contact stays on the follower: travels 16.37 mm from the centre of a 16.00 mm radius face
```

A lobe can pass and still be sharp. Read `Sharpest convex radius` in the summary. If you give your valve spring, as below, the summary also has the greatest contact stress and where it falls. On `examples/weak-spring.json` that is 377 MPa at 46° before the nose, where the lobe is sharpest. The tool has no limit of its own for either, because the limit depends on your materials and oil; set `contact_stress_limit_mpa` if you have one. It checks a lobe that it designs from your figures; it cannot yet read a cam you have measured. A limit on the radius goes under [`limits`](#how-do-i-set-my-own-limits).

### Will my valve springs control this cam?

```sh
camshaft-profile-designer design examples/weak-spring.json
```

Under `running`, set `cam_rpm`, `moving_mass_kg` and `spring_margin`, then your spring's force with the valve shut and its rate. `cam_rpm` is half the crank speed on a four-stroke; include any overspeed you want covered. The tool compares the spring's force with the force needed to hold the follower on the cam, wherever the valve is open and slowing down. This example has a 200 N, 20 N/mm spring:

```text
FAIL  spring holds the follower: least margin 1.29 against 1.30, at 3500 cam rpm, 46.4 deg before the nose at 3.81 mm lift
```

It would pass at the nose, where the margin is 1.77. It fails before the nose, because there the deceleration is already at its full value and the spring is less compressed. If you have not chosen a spring, leave its two fields out: the summary gives the least force needed at the nose for each speed, but a spring that meets it can still fail elsewhere. Neither figure covers spring surge or valve bounce.

### How do I set my own limits?

The tool has few limits of its own, because they depend on your materials, oil, springs and grinder. Add the ones you have under `limits`:

```json
"limits": {"min_convex_radius_mm": 4.0, "max_seating_velocity_m_s": 0.3, "max_clearance_mm": 0.15, "deflection_mm": 0.03}
```

A lobe that breaks one fails, with exit code 1. The last two go together: each ramp must be higher than the greatest clearance plus the deflection of the valve gear, or the valve would leave its seat on the main part of the lobe and not on the ramp.

The summary and the report end with every check that had no figure to work with:

```text
Not checked, for want of a figure from you:
  sharpest radius (limits: min_convex_radius_mm)
  seating velocity (limits: max_seating_velocity_m_s, with running)
```

So a pass covers only the checks shown as passed. The tool recommends no values. Ask your grinder, your spring maker, or an engine that is known to last.

### Will the valve float if the valve gear flexes?

```sh
camshaft-profile-designer design examples/flexible.json
```

The spring check takes the valve gear as rigid. Real valve gear is a stiff spring, and a short opening acceleration sets it ringing. Add `valve_gear` under `running`, with a list of stiffnesses and a list of damping values. For every pair the tool drives the moving mass through a spring and damper and gives the least contact force at each speed, and the speed at which contact is first lost:

```text
With 10000 N/mm valve gear, damping 0.05: contact first lost near 2625 cam rpm
With 20000 N/mm valve gear, damping 0.05: contact first lost near 3450 cam rpm
With 50000 N/mm valve gear, damping 0.05: contact first lost near 4125 cam rpm
```

This example has a spring margin of 2.55 when the valve gear is rigid, against 1.30 asked for, and still fails at 3,000 cam rpm with the softest gear. **It is a screen, not a prediction.** The answer depends on two figures that are seldom known, so give a range and treat it as settled only if the whole range agrees. With `--out`, `valve_motion.csv` holds the valve's lift and contact force for each case, for example to check piston clearance.

### How do I export a cam lobe to DXF?

```sh
camshaft-profile-designer design examples/roller.json --out roller
```

Import `roller/outline.dxf` into your CAD program as millimetres. `outline.csv` holds the same closed loop as x, y points. No outline is written for a lobe that would cross itself.

### What do I send to a cam grinder?

Start with `job-sheet.txt` and `lift-table.csv` from the same folder. A lift table means nothing without the follower, base circle and angles that go with it, so the sheet states them: units, follower type and radius, base circle, rotation and the side it is seen from, where zero is and which way angles run, duration with its reference lift, and the least convex and hollow radii. The table gives lift for a full turn of the cam, every degree unless you set `table_step_deg`.

Material, heat treatment, tolerances and the end of the shaft the rotation is seen from appear as you give them under `grinding`, or as "not stated". The sheet ends with what to confirm. No grinder has yet been asked what they need, so ask yours before relying on these files. They describe one lobe, not a whole camshaft.

A grinding wheel cannot reach into a hollow tighter than itself. Give `wheel_radius_mm` and the lobe fails its checks if the tightest hollow is not larger.

### How do I get velocity, acceleration and jerk from a cam's lift curve?

`lift.csv` from either command above holds lift and its first six derivatives against cam angle, for the curve the tool designed. It cannot yet do this for a lift table of yours.

### Can an AI assistant use it?

Yes. The specification and the report are plain JSON, and the exit code says whether the lobe passed. [`AGENTS.md`](AGENTS.md) is a short guide for Claude, ChatGPT, Codex and similar tools.

## Planned

1. **Check a measured cam.** Read a lift table from a dial gauge and degree wheel, or a published one, and report the same derivatives and limits. Not possible yet.
2. An installable package on PyPI, so that cloning is not needed.

## Command line and Python

`design` prints a summary and, with `--out`, writes `report.json`, `lift.csv`, `outline.csv` and `outline.dxf` to the folder. Add `--json` to print the report as JSON, or give `-` as the file to read the specification from standard input. The exit code is 0 if the lobe passes its checks, 1 if it breaks a limit and 2 if there is no result because the specification or a file is wrong. It is 141 if whatever reads the printed output stops before the end, as `head` can; files asked for with `--out` are still complete.

The folder also gets `lift-table.csv` and `job-sheet.txt`, and `valve_motion.csv` if you give `valve_gear`. If the lobe would cross itself, only `report.json` and `lift.csv` are written.

From Python:

```python
from camshaft_profile_designer import design

lobe = design(spec)          # spec is a dictionary with the fields below
lobe.ok                      # whether it passed
lobe.report                  # the same as report.json
lobe.curve.theta, lobe.curve.f   # cam angle, and seven rows from lift to pop, in radians
lobe.outline                 # closed loop of x, y points
```

The spring check also works on a lift curve from elsewhere, such as one from your own rocker geometry:

```python
from camshaft_profile_designer import loads

# arrays of valve lift, mm, and acceleration, mm per radian squared; infinite where the spring is not needed
margin = loads.spring_margin(lift, acceleration, loads.cam_speed(3500), mass_kg, force_shut_n, rate_n_per_mm, clearance_mm)
```

An app or a program in another language can run the command with `--json`, or take the specification and report as they are and call the library. The library does no printing, plotting or file writing. `export.py` returns file contents as text.

## Supported interface

A program can rely on `design()`, the specification and the report, and on these six. A change to one of them, or to the figures it returns, is listed in [`CHANGELOG.md`](CHANGELOG.md) under "Interface and results". To avoid surprises, install a fixed version or commit.

| Name | Takes | Returns |
|---|---|---|
| `lift.Side` | The shape of one side: angles in radians, ramp velocity in mm per radian, and shares | A side to give to `solve` |
| `lift.solve` | Lift, reference lift, duration in radians, the opening side and, if it differs, the closing side | A `LiftCurve`. `theta` is the cam angle from the nose, and `f` has seven rows from lift to pop. It also has `opening_main`, `closing_main`, `peak_opening`, `peak_closing` and `nose` |
| `lift.three_arc` | Angles, the base, flank and nose radius, and the lift | Seven rows as above, the half angle of the lobe and the half angle of its nose arc |
| `lift.duration_at` | Angles, lift and a level | The angle for which the lobe is open at that lift, in radians, or 0 if it never reaches it |
| `loads.hertz_line` | Force in N, combined radius and width in mm, and optionally the materials' combined modulus in Pa | Peak contact pressure in MPa |
| `loads.cam_speed` | Camshaft rpm | Radians a second |

Lengths are millimetres and angles are radians. Anything else in the modules may change without notice.

## Specification

Lengths are millimetres and angles are degrees of cam rotation, which on a four-stroke is half the crank's. [`examples/`](examples/) has one for a flat follower, one for a roller, and three that fail. Every figure in them is assumed, for illustration. Names that begin with `_` are ignored, so they can hold notes.

| Field | Meaning |
|---|---|
| `lift_mm` | Greatest lift at the follower |
| `base_radius_mm` | Radius of the base circle |
| `reference_lift_mm`, `duration_deg` | The lobe is open for this angle, measured at this lift |
| `opening` | Shape of the opening side, below |
| `closing` | Shape of the closing side. Leave it out for a symmetrical lobe |
| `follower` | `{"type": "flat", "radius_mm": …}` or `{"type": "roller", "radius_mm": …, "max_pressure_angle_deg": …}`. A flat follower's radius and a roller's angle limit are optional; without them that check is not made |
| `rotation` | `clockwise` or `anticlockwise`: the way the cam turns, seen in the outline's x, y view. Clockwise if left out. It matters only when the sides differ |
| `running` | Optional: `cam_rpm` (a list), `moving_mass_kg`, `spring_margin`, `clearance_mm`, `lobe_width_mm`, and `e_star_gpa` for the pair of materials (steel on steel if left out). For a check of the spring, also give both `spring_force_shut_n`, its force with the valve shut, and `spring_rate_n_per_mm`. With a spring, `contact_stress_limit_mpa` is an optional limit of your own, and `valve_gear` checks contact with flexible valve gear: `{"stiffness_n_per_mm": […], "damping": […]}`, where stiffness is measured at the valve and damping is a share of critical |
| `grinding` | Optional, and everything in it is too: `wheel_radius_mm`; `table_step_deg` for `lift-table.csv`, from 0.01 to 10 and dividing a full turn exactly; and one line of text each for `material`, `heat_treatment`, `tolerances` and `viewed_from`, the end of the shaft from which `rotation` is seen |
| `limits` | Optional limits of your own: `min_convex_radius_mm`; `max_seating_velocity_m_s`, which needs `running`; and `max_clearance_mm` with `deflection_mm`, which each ramp's height must exceed together |

Each side has:

| Field | Meaning |
|---|---|
| `ramp_blend_deg` | Angle over which the clearance ramp's velocity builds from rest |
| `ramp_hold_deg` | Angle at constant ramp velocity |
| `ramp_velocity_mm_per_deg` | That velocity |
| `rise_share`, `hold_share`, `fall_share` | Shares of the side's main angle over which the opening acceleration builds, holds and falls away |
| `nose_build_share` | Optional: share over which the deceleration builds, starting where the acceleration starts to fall. The same as `fall_share` if left out. A larger share, such as 0.5 or 0.6, usually gives a less sharp lobe |

The first two shares and the larger of the last two must add up to less than 1. The deceleration is constant over what is left, up to the nose.

In the outline the cam's centre is at 0, 0 and the nose is on the x axis. DXF release 12 has no field for units, so tell the program that opens the file that it is in millimetres.

## How it works

Each side is a ramp at constant velocity, one pulse of positive acceleration, and a deceleration that builds up to a constant value over the nose. Every change follows a polynomial step whose first four derivatives are zero at both ends, so the acceleration and its first four derivatives have no jumps. The heights of the pulse and the deceleration are solved so that the follower reaches full lift at rest. The main angle is solved so that the duration is the one asked for, to within 0.001°.

When the two sides differ, the tool chooses how the duration is split between them. Only one split gives both sides the same deceleration at the nose, and any other would leave a step in acceleration there.

A flat follower needs a lobe that is convex everywhere. Its contact point moves across the face by the velocity per radian. A roller can run on a hollow flank, and the report gives the hollow's radius, because a grinding wheel larger than that cannot reach into it.

The force between lobe and follower is the spring's plus the moving mass times its acceleration, divided by the cosine of the pressure angle. The stress uses the lobe's own radius for a flat follower, and the lobe's and roller's curvatures added together for a roller; a hollow flank's counts as negative. Running slowly is usually the worst case at the sharpest place, because inertia relieves the spring there.

## Limits

- The follower must move in a straight line through the cam's centre. An offset follower or a swinging rocker needs other geometry. A curved pad counts as a roller of the same radius if its arc is centred on the line of travel.
- There is one family of lift curve. It cannot yet read a measured or published lift table.
- Contact stress is that of a line contact between smooth, dry parts. It is given only where the valve is open and the follower loaded, from `loaded_from_deg` to `loaded_to_deg`, and at a speed only if the follower stays on the cam throughout. It takes no account of friction, oil film, wear or loading at the edges, and a lower figure alone does not mean a longer life.
- `nose_stress_when_slow_mpa` is for the nose only and for slow running: under your spring if you give one, and otherwise under the least spring force that would hold the follower there at that speed. `contact_stress` covers the whole lobe.
- The spring check is not a spring design. It takes the valve gear as rigid, the spring as moving in a straight line with the valve, and all the moving mass as moving with the follower.
- The flexible valve gear check has one moving mass on one spring and damper. It leaves out spring surge, which can move the answer either way, bending of the camshaft, and the motion after contact is lost. It judges contact above the reference lift. Below that, on the clearance ramps, the valve gear rings as the valve leaves its rigid seat, which the model exaggerates. The report gives that force separately, as `least_contact_force_near_seat_n`, and does not judge it.

## Compared with published cams

Done on 2026-12-23. The published figures are documented, and were read from the text of each source, not from its drawings. The library's figures are calculated. [`tests/test_published.py`](tests/test_published.py) repeats every comparison here.

**Worked examples agree.** *Theory of Machines*, [chapter 20](https://lecture-notes.tiu.edu.iq/wp-content/uploads/2023/05/Ch-20-Cams.pdf), examples 20.13 to 20.18, covers two lobes with straight flanks on a roller and four lobes made of arcs on a flat follower. The library's accelerations are within 0.5% of the book's, which rounds its angles and radii. Given the book's lift, the roller sums return an outline with straight flanks and the book's nose radius.

**Undercutting agrees for a flat follower. For a roller, the paper sets a limit that the library does not.** Hoorfar, Najjaran and Cleghorn, [*A Teaching Tool for Design and Analysis of Cam and Follower Mechanisms*](https://peer.asee.org/a-teaching-tool-for-design-and-analysis-of-cam-and-follower-mechanisms.pdf) (2008), give the smallest base circle that avoids it, in two examples:

| Example | Published least diameter | Library |
|---|---|---|
| 1, flat follower | 4.30 | 4.30 when worked every 1°, 4.36 when worked finely |
| 2, roller | 5.56 | 4.56; 5.56 with the paper's limit on hollows |

The paper does not say what steps it used. On the roller, its figures come out if the path of the roller's centre may not have a hollow tighter than the roller's radius. That gives 5.56 here, and 0.03 for its other figure, the largest roller on a base circle of 1.0. The paper does not state this in the text that could be read, so it is inferred from the two figures. The library sets no such limit, because the lobe lies on the inner side of the path: a hollow in the path is wider on the lobe by the roller's radius, so the lobe does not cross itself. On the outward bends, where it can, the least diameter is 4.56. Only the example's rise was worked, because the paper does not define its return motion.

**On an engine cam, the library's lobe is about as sharp.** Ball, [*A Tribological Study of the Design and Performance of Automotive Cams*](https://etheses.whiterose.ac.uk/id/eprint/11306/1/566055.pdf) (PhD thesis, University of Leeds, 1988), page 73, gives the equation of a cam for a flat follower: 18 mm base circle, 9.4 mm lift and ramps of 0.02 mm/deg. The library was given the same lift, base circle and ramp velocity, and the same duration at 1 mm lift, 108.4°. The shares were chosen by trial. The last column is the best found when the deceleration had to build over the same angle as the acceleration falls, which was the library's only shape at first.

| Calculated from | Thesis equation | Library | Library, `nose_build_share` left out |
|---|---|---|---|
| Least radius of curvature | 4.41 mm | 4.40 mm | 2.03 mm |
| Contact travel from the follower's centre | 14.33 mm | 14.14 mm | 15.34 mm |
| Peak opening acceleration | 30.8 µm/deg² | 34.1 µm/deg² | 19.9 µm/deg² |
| Peak deceleration | 6.5 µm/deg² | 6.4 µm/deg² | 6.4 µm/deg² |

A smaller radius raises the contact stress, and more travel needs a wider follower. Building the deceleration sooner and more slowly keeps it low where the lift is low, which is where the lobe is sharpest. The price here is a higher opening acceleration.

## Tests

```sh
python3 -m unittest discover -s tests
```

They check each derivative against the slope of the one before, that nothing jumps, and that the outline gives back the lift when a follower is run round it. Two lobes with known answers are also checked: a circle turning about a point off its centre, for both followers, and a lobe made of three arcs.

## Origin and licence

This began as a tool in [aprilia-450](https://github.com/rjbarbour/aprilia-450), an engine design study that now uses it as a dependency. It holds no data from any engine maker. [MIT licence](LICENSE).
