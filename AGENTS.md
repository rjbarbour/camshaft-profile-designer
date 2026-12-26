# Using camshaft-profile-designer from an AI assistant

Guide for an agent that has been asked to design or check a camshaft lobe. The fields and their meanings are in [`README.md`](README.md#specification).

## Steps

1. Run `camshaft-profile-designer example` for a complete specification. Change its values; do not invent field names, because an unknown field is refused. A name that begins with `_` is ignored and can hold a note.
2. Send the specification on standard input and read the report from standard output:

   ```sh
   camshaft-profile-designer example | camshaft-profile-designer design - --json
   ```

3. Read the exit code before the report.

   | Code | Meaning | What to do |
   |---|---|---|
   | 0 | The lobe passes the checks that were made | Read `limits`, `running` and `not_checked` |
   | 1 | The lobe breaks a limit | Read `checks`; each failed one has `ok: false` and a `detail` |
   | 2 | No result | Standard error names the field or file that is wrong |
   | 141 | The printed output was cut short, for example by `head` | Read all of it, or use the files from `--out`, which are complete |

4. Add `--out FOLDER` to write `report.json`, `lift.csv`, `lift-table.csv`, `outline.csv`, `outline.dxf` and `job-sheet.txt`. Only the first two are written if the lobe would cross itself. The job sheet says "not stated" for anything missing from `grinding`; fill those fields only with what the person tells you.

## Units

Lengths are millimetres. Angles are degrees of **cam** rotation and speeds are **cam** rpm. On a four-stroke, halve crank degrees and crank rpm first. Duration means nothing without the lift it is measured at, `reference_lift_mm`.

## The report

| Key | Holds |
|---|---|
| `format` | Report version; it rises when a field changes meaning or goes |
| `shape` | Lift, duration and angles as designed |
| `peaks_per_deg` | Greatest size of lift and each of its six derivatives, per cam degree |
| `limits` | `contact_travel_mm`, `max_pressure_angle_deg`, `least_convex_radius_mm`, `least_hollow_radius_mm`. A radius is `null` if the lobe crosses itself or has no such place |
| `checks` | `name`, `ok` and `detail` for each check |
| `not_checked` | Each check that had no figure to work with: its `name`, and the fields it `needs`. Empty when nothing was left out |
| `running` | One entry for each speed: accelerations, least spring force at the nose, seating velocity and slow-running contact stress. Present only if the specification has `running`. With a spring given, also `least_spring_margin` over the whole lift curve, with its cam angle from the nose (negative on the opening side) and lift, and `peak_stress_mpa`, which is `null` if the follower leaves the cam at that speed |
| `contact_stress` | Present only with a spring: greatest stress when running slowly, `slow_peak_mpa`, with its cam angle and lift, and the angles between which the follower is loaded |
| `flexible_valve_gear` | One entry for each stiffness and damping: natural frequency, contact force at each speed, the opening build-up in vibration periods, and `contact_lost_from_cam_rpm`, which is `null` if contact held up to `searched_to_cam_rpm`. Present only if `running` has `valve_gear` |

## What to tell the person

- What was not checked. Pass on the `not_checked` list in full. Do not fill in a limit from memory to shorten it; ask the person for the figure, and say whose it is.
- Which figures they gave you and which you assumed. The example's figures are for illustration and suit no particular engine.
- That passing means only that the follower can follow the lobe, within the limits given. It does not mean that the cam suits the engine, clears the piston, or will last. Check valve-to-piston clearance separately.
- Whether you gave a spring. Without one, the report has only the least force needed at the nose, and a spring that meets it can still lose the follower elsewhere. Do not invent a spring's figures; ask for them.
- That the tool has no contact stress limit of its own. Do not supply one from memory; ask for one, and set `contact_stress_limit_mpa`.
- That the spring check takes the valve gear as rigid. It does not cover surge or bounce.
- That the flexible valve gear check is a screen. Its stiffness and damping must come from the person; do not invent them. If they are guesses, say so, give a range, and do not report the speed at which contact is lost as a limit for the engine.
- That a cam grinder should check any lobe before it is cut, and that `job-sheet.txt` ends with what to confirm. Do not state tolerances or a grinder's requirements that nobody has given you.

## What it cannot do

It cannot read a measured cam or a lift table, choose lift and duration for an engine, handle a swinging rocker or offset follower, or predict power. If asked for one of these, say so.
