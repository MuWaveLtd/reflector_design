# GUI library groups

The design library (left column of the GUI) shows two scoping groups on top, then everything else:

| Group | What it holds | Matches (relative to the GUI `--root`) |
|---|---|---|
| **Phase 3 scoping** | type and dish-diameter review, optimiser runs for the four antennas, OC35 heat-map runs | `designs/oc35_*`, `designs/design_review_opt*`, `designs/phase3_scoping/`, `designs/offset_cassegrain_35m` |
| **Phase 1 scoping** | largest-dish sweep and earlier phase 1 sweep | `designs/phase1_scoping/`, `designs/phase1_sweep*` |
| **Archive** (collapsed) | all older results | `designs/archive/` plus the old study folders listed in the file |

The rules live in `beamdesign/gui/library_groups.json` (tracked, so they follow the repo to another PC). A copy at
`<root>/designs/library_groups.json` overrides it. First match wins: scoping, then archive, then the normal groups
(study folders, My designs, frozen catalogue). Only folders holding a `design.json` appear; summary JSON/PNG output
(e.g. `design_review_opt/summary.json`) is not a library design.

Archiving means moving into `designs/archive/`, never deleting. Folders that git still tracks (most old studies) are
not moved, because some tests read them; they are grouped into Archive by the manifest instead.

## Still to add when the running jobs finish
* Phase 1 sweep (`D:\rd-phase1-out\<tag>\design.json`, written when each `.done` file appears): copy (do not move)
  each `<tag>` folder into `<root>/designs/phase1_scoping/`. It then shows under Phase 1 scoping automatically.
* Best-of-three review (`design_review_opt` in the rd-opt-runs root): already matched; new `design.json` files appear
  on refresh.
