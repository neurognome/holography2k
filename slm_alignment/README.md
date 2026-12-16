# slm_alignment — SLM ↔ camera ↔ ScanImage alignment

Measures where the SLM puts light (in camera space and in ScanImage space) and
writes the calibration (`CoC`) the holo listener uses to turn a ScanImage click
into an SLM target. It replaces `alignment/alignSLMtoCam/align_slm_to_camera_scope2k.m`,
its six sub-scripts, and the two scripts that had to be run by hand on the other
machines (`alignCodeDAQ2K` on the DAQ, `autoCalibSI` on the ScanImage computer).
The old `alignment/` folder is untouched and still works.

## What runs where

| computer | run | answers the alignment |
|---|---|---|
| DAQ | `ScopeController` (as usual) | its `AlignPowerService`: beam on/off at a power, DAQ-timed burn pulses, a 5 s beam watchdog |
| ScanImage | `start_si_listener` (as usual) | its `SIAlignService`: image a plane, set up and grab the burn stacks, **put ScanImage's settings back** at the end |
| holography | `SLMAlignmentApp` | camera, Sutter, SLM, every stage, the fits, the save |

Start them in that order. Both services sit idle until the holography computer
opens a session, so they can stay running all day. Both need
`holodaq` on `feat/align-services` or later; `ExperimentLauncher` cannot be open at the same
time as `ScopeController` (it never could).

The rig file must have `paths.calib_dir`, `paths.holo_scratch` (a folder BOTH the
ScanImage and holography computers can reach — the burn stacks travel through it)
and `serial.sutter`. Re-run `publish_rig_config()` on the DAQ after changing them.

## Running it

On the holography computer, after `holo_paths`:

```matlab
SLMAlignmentApp                     % 1100 nm by default
SLMAlignmentApp('Wavelength', 900)
```

If `start_holo_listener` is running in the same MATLAB, the SLM is borrowed from it
(its timer is paused and restarted when the window closes). If it is running in
another MATLAB, stop it first: a Meadowlark board cannot be opened twice.

1. **Connect all.** One lamp per device. A red lamp says why in the log; fix it
   and press that device's button again. "No answer from the DAQ power service"
   means ScopeController is not running (or is on another holochat broker).
2. **SETUP**, top to bottom — the manual part of the old script:
   - **Live view**: find the objective in 1-photon.
   - **Test spot**: SLM `[0.55 0.55 -0.01]` at the probe power. Aim for a peak of
     roughly 80% of the camera's max; change the mW and press it again, then
     **Use as probe power**. Every power in the run scales from this one (fine ×2
     per target, superfine ×5, burns ×12 / DE^1.25 at 1100 nm).
   - Focus on the slide at the ScanImage imaging plane, zoom 1, then **Set Sutter
     reference here**. Every depth in the calibration is measured from this
     position. **Test +100 µm** / **Back to reference** checks the Sutter moves.
   - The checklist is a reminder (gel on the objective, both lasers on,
     ScanImage idle with the gain set, mouse monitor off); it does not gate anything.
3. **STAGES.** **Run remaining** runs everything not yet done, in order; a stage's
   **Run** button runs just that one, and its title shows it on the right (what it
   does, its key parameters — double-click to edit — and its result). Each stage
   draws its figures into its own tab.

| # | stage | at the defaults | old code |
|---|---|---|---|
| 1 | Compile probe holograms | 250 single-target holograms (parallel pool) | `create_holograms` |
| 2 | Background frames | 10 frames, lasers dark | Background |
| 3 | ScanImage depth sweep | 15 optotune planes x 30 Sutter steps x 6 frames | SI Depth calibration |
| 4 | Fit optotune <-> camera | `camToOpto`, `OptZToCam`, the SI field | `process_optotune` |
| 5 | Coarse spot search | 9 depths x 250 probes x 10 frames | Coarse Data |
| 6 | Fine multi-target search | ~50 holograms x 13 depths x 10 frames | `create_multiholograms` + second pass |
| 7 | Fit SLM <-> camera (first) | first fits | `process_holograms` |
| 8 | Superfine search | 70 holograms of 20 targets x 13 depths x 5 frames | `superfine_holograms` |
| 9 | Fit SLM <-> camera (final) | the fits that are saved | end of `superfine_holograms` |
| 10 | Plan and compile hole burns | up to 8 x 8 holes per plane x 15 planes | FOV boundary + burn compile |
| 11 | Burn holes | per hole: burn, wait 2 s, grab a 15-plane x 5-volume stack ("about an hour" in the old script) | Burn |
| 12 | Find the holes | one difference image per plane per hole | `process_holeburns_claude` |
| 13 | Fit ScanImage <-> camera/SLM | `SItoCam`, `CamToSI`, `SItoSLM`, `SLMtoSI` | (same) |
| 14 | Save calibration | `<date>_Calib_<nm>.mat` + `ActiveCalib.mat` | Save |

The progress line under the stage list gives an estimate of the time left during the burn.

4. **Close the window.** That closes the DAQ session (all safe) and the ScanImage
   session — which **restores every ScanImage setting the alignment changed**
   (beam power, stack, planes, logging, trigger) — and releases the camera, the
   Sutter port and the SLM. The next prime of the holo listener picks up the new
   calibration through `find_latest_calib`.

### When something goes wrong

- **ABORT** stops the running stage at its next grab and leaves the beam off, the
  Sutter at its reference and the SLM blank. Pressed during a long compile, it
  lands when that stage finishes, and the next stage does not start. Run the
  stage again when ready.
- **Every finished stage is saved** in the run folder
  (`<calib_dir>/alignment_runs/<date>_<time>_<nm>nm/`, shown at the top of the
  window). After a crash: `SLMAlignmentApp('Resume', '<run folder>')` (or **Resume
  run...**), set the Sutter reference again, and **Run remaining**. A stage that is
  re-run marks the stages that used its result **stale** (amber); re-run those too.
- **ScanImage left in alignment settings** (the holography side died, or closing
  said some settings did not come back): on the SI computer,
  `r.services{1}.restore()`. It reads every write back, and anything that still
  will not return stays held (and is named) until it does, or until
  `r.services{1}.forget()` drops it. With nothing held it does nothing at all.
- **Resuming a run at another wavelength** closes the connected SLM (its board
  is the wrong arm); connect the SLM again. Every stage that uses the SLM checks
  this, scripted runs included.
- **A stage shown amber (stale) still holds its result**: something it used was
  re-run since. Re-running `burn_plan` does not invalidate a burn you already
  did -- the hole analysis always uses the plan the burn executed -- it only
  means a new plan exists that has not been burned.
- **"below the calibrated minimum"**: the probe power is under the power LUT's
  range. The DAQ will not round it up (that would deliver more light than asked).
  Lower the camera exposure and raise the probe power, or recalibrate the LUT.
- **"CLAMPED to the calibrated max"** in the log: a burn or superfine power hit the
  LUT's top. The holes/spots will be fainter than planned.
- `run.log` in the run folder has everything the log pane showed.

## Without the window

```matlab
s = run_slm_alignment('Wavelength', 1100, 'SetReference', true);   % focus first!
s = run_slm_alignment('Resume', '<run folder>', 'SetReference', true);
s = run_slm_alignment(..., 'Upto', 'fit_superfine');               % stop after a stage
s = run_slm_alignment(..., 'Config', struct('probes', struct('n', 400)));
s.close();                                                          % hand everything back
```

## Comparing with the old code, on real data

`replay_slm_alignment` re-runs the analysis on saved measurements — acquiring
nothing, writing nothing to the calibration folder — and says how far apart the
two calibrations would put the same ScanImage targets:

```matlab
[s, cmp] = replay_slm_alignment('C:\...\calibs\CalibWorkspace_1100.mat');   % an OLD run
disp(cmp.summary)
[s, cmp] = replay_slm_alignment('<new run folder>', ...
    'Config', struct('holes', struct('plane_mode', 'mean_all', 'search', 'global')));
```

Do this with an old `CalibWorkspace_<nm>.mat` before trusting the new analysis.

## What changed from the old code

Defaults are the values the old scripts **ran** with (`slmalign.defaults`). These
behaviours changed; each old one is still available through `cfg`:

| old | now | old behaviour |
|---|---|---|
| hole detection averaged all 15 planes of each stack (a hole is sharp on one) and threw away the first hole of every plane | each plane differenced against the previous grab's same plane, strongest wins; a reference grab per plane gives the first hole a before-image | `holes.plane_mode = 'mean_all'`; `burn.reference_per_plane = false` (no reference grab, and -- as before -- the first hole of each plane is not detected) |
| hole search over the whole frame | a window around a running camera→SI prediction; anything weaker than the fit gate there is retried over the whole frame | `holes.search = 'global'` |
| background frames taken with whatever ScanImage was doing | ScanImage stopped first (the old script's `[0 0]`) | — |
| SI→SLM fit excluded holes within 5 px of the frame edge, SI→camera within 9 | 9 px for both (`holes.edge_si_px`) | set it to 5 |
| superfine spacing checked on the wrong points (never enforced) | enforced, in camera xy, sets built greedily | — (the old check was a bug) |
| superfine spot xy one pixel down-right | exact | — |
| fine pass skipped every 2-target hologram; settle pause keyed on the wrong index | all measured; settle on each sweep's first step | `fine.skip_two_target = true` |
| two `function_3DCoCIterative` copies, path order picked | one, `fit.outlier_mode` | `'one_at_a_time'` is the other copy |
| holdout 50 / 750 fixed points | `fit.holdout_frac` (15%), seeded | set the fraction |
| low-DE holes burned at zero power and still grabbed | skipped at planning | — |
| burn timed by a busy-wait between two network messages | timed on the DAQ | — |
| power below the LUT sent NaN; above clamped silently | below refused, above clamped **and reported** | — |
| Sutter on COM3 (hardcoded), never closed | `rig.serial.sutter`, closed on exit | — |
| tiffs staged on SI's D:, analysis read K: with the copy commented out; files matched to holes by directory order | each stack moved to `paths.holo_scratch/<run>/hole_NNNN.tif` | — |
| ScanImage left at beam 15 %, stack on, planes set | restored on close | — |
| 25 GB `-v7.3` workspace dump | per-stage checkpoints + `calibration_report.txt` | — |
| SI frame 512 px and µm/px hardcoded (two different values) | frame size from ScanImage; one `camera.px_per_um` (reporting only) | — |

The ScanImage depth sweep is autoCalibSI's call for call (one arbitrary-Z plane,
10000 volumes, `pzAdjust` None, `startGrab`; `abort` to stop), with logging off
for it (it is 10000 volumes) — see `SIAlignService.focus_plane` in holodaq.

**900 nm values are unconfirmed.** The 900 nm SLM ranges, probe power and burn
factors come from comments in the old script; the window logs this at the start
of a 900 nm run.

## Layout

```
SLMAlignmentApp.m         the window (a thin layer over slmalign.Session)
run_slm_alignment.m       the same run without the window
replay_slm_alignment.m    re-run the analysis on saved data and compare
+slmalign/
  defaults.m              every tunable, with units
  Session.m               one run: devices, results, checkpoints, abort, safety
  stage_list.m            the stages, their inputs and devices
  +stages/                one function per stage
  +fit/ +detect/ +plan/   the math (pure functions, unit-tested)
  +hw/                    real devices and their simulated twins (SimWorld)
  +plot/  +io/            figures; tiffs, reports, the old-workspace converter
tests/                    offline tests (below)
```

## Tests (off-rig)

```matlab
cd slm_alignment/tests
test_slmalign_core        % the math, on synthetic data with known answers
test_sim_end_to_end       % every stage on a simulated rig; resume; abort (~3 min)
test_replay               % replay, and the old-workspace converter (~1 min)
test_gui_sim              % the window, driven through its own actions (~1 min)
```

The holodaq side has `test_holo_rpc`, `test_receiver_services`,
`test_si_align_service` and `test_align_power_service`.

On the simulated rig, a ScanImage target sent through the saved calibration by
`function_SItoSLM` lands 0.2 px from where ScanImage looked. The simulated rig is
deliberately smooth, so that number says the pipeline is wired correctly, not what
accuracy the real rig reaches.

**Not yet run on hardware:** the Basler / Sutter / SLM wrappers, the DAQ power
service against the real shutters, gate and ELL14 (including whether the gate
should toggle per grab: `AlignPowerService.use_gate`), the ScanImage service
against real ScanImage (`focus_plane`, the stack read-back, the move to the
share), and `replay_slm_alignment` on a real old workspace.
