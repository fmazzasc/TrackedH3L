# Tracking efficiency and hypertriton spectra

## Layout

```
tracking_efficiency.py       Xi/Omega tracking efficiency
tracking_efficiency_h3l.py   hypertriton tracking efficiency (data vs MC)
cross_section_h3l.py         hypertriton corrected spectrum, tracked and all found
utils.py                     shared tree-reading / RooFit helpers (imported by all three)
configs/                     YAML configs; their paths are relative to configs/
inputs/                      AO2D + AnalysisResults (xi_omega/, h3l/data/, h3l/mc/)  [git-ignored]
results/                     ROOT files, PNGs, logs (xi_omega/, h3l/)                 [git-ignored]
```

Every script defaults to its config in `configs/`; pass `--config` to use another.

## Cascade tracking efficiency

The shared `utils.py` module provides `make_chain`, `fit_mass`, and
`read_event_count`. Both `tracking_efficiency.py` (Xi/Omega) and
`tracking_efficiency_h3l.py` import their tree-reading and RooFit helpers
from this module. Species-specific selections, efficiency definitions, and
plotting remain in the analysis scripts.

Run with PyROOT and PyYAML available:

```bash
source /home/fmazzasc/root/bin/thisroot.sh
python3 tracking_efficiency.py   # configs/tracking_efficiency.yaml
```

The script chains `DF_*/O2npcasctable` (tracked) and
`DF_*/O2npcasctablent` (nontracked), following the `TChain` convention in
`../non-prompt-analysis/createSnapshots.cc`. It applies the same common
topological cuts to both samples, plus the species cuts in the YAML file.
Every pT bin is fitted independently with a binned, extended RooFit
Crystal Ball signal and exponential background. The Crystal Ball tail
parameters are fixed to the values in the script to stabilize low-statistics
fits. The efficiency is the fitted tracked yield divided by the sum of the
fitted tracked and nontracked yields. Errors propagate the two independent
fit-yield errors. The nontracked fitted yield and its error are divided by
`nontracked_sampling_fraction` before forming the denominator. The default
configuration sets this fraction to `0.01`.

The output file has `xi/` and `omega/` directories. Each contains
`hTrackingEff`, `hFitValid`, the fitted-yield histograms, and a `fit/`
directory with mass spectra, fit frames, and `RooFitResult` objects.
`hFitValid` is 1 only where both fits passed their status and covariance
checks; otherwise the corresponding efficiency bin remains empty.

The top-level `cTrackingEff` canvas overlays Xi and Omega efficiencies and
is also exported as `results/xi_omega/tracking_efficiency.png`. Its accepted-collision count
comes from the configurable `event_counter` histogram in `AnalysisResults.root`.

## Hypertriton tracking efficiency

From the top-level directory:

```bash
source /home/fmazzasc/root/bin/thisroot.sh
python3 tracking_efficiency_h3l.py
```

Requires PyROOT and PyYAML. One run reads both `inputs/h3l/data/AO2D.root`
(`DF_*/O2hypcands`) and `inputs/h3l/mc/AO2D.root` (`DF_*/O2mchypcands`), fits their
mass spectra, and writes `results/h3l/tracking_efficiency.root` and
`results/h3l/tracking_efficiency.png`. It also writes
`results/h3l/tracking_efficiency_mc_generated.png` for the MC found/generated and
tracked/generated efficiencies. The ROOT file has `data/` and `mc/` directories
with yield and efficiency histograms, mass spectra, fit frames, RooFit results,
and configuration metadata. Its top-level `cTrackingEff` canvas overlays the
two efficiency graphs and a lower panel with their data / MC ratio. The
ratio is written as `gDataOverMCEff` at the ROOT file top level. It uses
independent-error propagation and omits bins with an invalid fit or zero
efficiency in either sample. The separate files previously written under `data/`
and `mc/` are not updated by this combined run; the old data-only output is kept in `results/h3l/old_data_only/`.

Each pT bin also has a two-panel fit canvas under `data/fit/` or `mc/fit/` in
the ROOT file. PNG copies are saved as `results/h3l/fit_panels/data_pt1.png`, etc. Every
fit panel reports the fitted signal count S, background count B, S/B, and
S/√(S+B). MC uses a signal-only fit, so B = 0 and S/B is shown as “n/a.”

All settings are in `configs/tracking_efficiency_h3l.yaml`. The top level contains
the shared pT edges, candidate cuts, tracked column, and output path. The
`data:` and `mc:` sections contain their input trees, branch names, and fit
models. Set `legend_label` in either section to name its production on the
comparison canvas. Pass a different combined file with `--config`, or override its output
path with `--output`. Use `--redraw-comparison` to update only the
comparison canvas and PNG from the saved histograms without rereading the
input trees.

Both samples use the cuts in the YAML config, including the pointing-angle,
He3 TPC PID, and mean ITS cluster-size selections. The mean He3 ITS
cluster-size column is `fAvgClusterSizeHe`; it follows
`HyperRoutine/utils/utils.py`: unpack seven four-bit layer sizes, sum them,
and divide by the number of layers with a nonzero size. Both data and MC use the `fItsClusterSizesHe` branch. Only MC has
the additional `fIsReco` filter to remove generated-only rows. Both matter and
antimatter are included.

The data QA plots `results/h3l/qa/data_nSigmaTPC_vs_pt.png` and
`results/h3l/qa/data_clusterSize_vs_pt.png` show the He3 TPC PID response and mean ITS
cluster size against reconstructed hypertriton pT. Each plot compares all
nontracked candidates, nontracked mass sidebands, and tracked candidates.
The red line marks the upper edge of the first pT bin. The sidebands cover
the fitted mass range excluding 2.992 +/- 0.015 GeV/c^2; their distributions
provide a background comparison. The six source histograms and two canvases
are saved in `data/qa/` in the combined ROOT file.

Mass and pT are reconstructed from the He3 and pion momenta. The helium pT
already includes its charge correction. For each pT bin, the script fits the
tracked subset (`fTrackedClSize > 0`) and all found candidates. It computes
efficiency as fitted tracked yield divided by directly fitted found yield.
There is no nontracked fit. Data uses a Crystal Ball signal plus a positive
quadratic Bernstein background (`pol2`). The MC mass spectra are nearly pure
signal and use an extended Crystal Ball signal-only fit. The fixed Crystal Ball
tails are inherited from the cascade helper (alphaL=alphaR=1.5, nL=nR=3).

For data, the fitted signal mean is restricted to 2.992 ± 0.003 GeV/c² and the
width to 0.0005–0.003 GeV/c². A fitted yield at or below twice its fitted error
is reported as zero; the original fit result remains in `fit/`. If either yield
is zero, the plotted ratio and error are zero. A bin with a failed fit has
`hFitValid=0` and is omitted from the plot; a bin with a successful fit but a
reported zero yield, or with zero entries in one spectrum, has `hFitValid=1`
and appears at zero. Exit code 2 reports failed bins after saving the output.

For nonzero ratios, the statistical error uses the effective binomial sample
size `(F/errF)^2`, where F is the fitted found yield. This is approximate:
the separately fitted tracked and found yields are correlated, and their exact
covariance is not available. The two-standard-error zeroing rule is a reporting
threshold, not a signal significance measurement or an upper limit.

The additional MC generated-efficiency plot uses truth counts. It selects
`fIsSignal && fIsTwoBodyDecay` with `|y_gen| < 1` as the generated population.
Rapidity is computed from `abs(fGenPt)`, `fGenEta`, and the configured
hypertriton mass. The same rapidity requirement applies to the found and
tracked numerators. The plot bins every row by `abs(fGenPt)` and counts each
generated mother once using its run number and
generated kinematics/decay vertex. This includes matter and antimatter; the
signed `fGenPt` is not treated as ordinary nonnegative pT. A generated mother
counts as found if at least one reconstructed truth-matched candidate survives
the configured candidate cuts, and as tracked if such a candidate also has
`fTrackedClSize > 0`. The numerator and denominator use generated pT bins.
Uncertainties are binomial, `sqrt(e(1-e)/G)` for G generated mothers. No
generated-collision or event-selection filter is applied to the denominator.
This truth-based plot is separate from the fitted-yield tracking-efficiency
comparison. The `mc/` directory stores `hGeneratedTwoBody`, separate matter
and antimatter counts, found and tracked truth counts, their efficiency
histograms and graphs, and the `cMCEffGenerated` canvas is at the file top level.

The row layout, signed generated pT, and two-body flag follow the
[O2Physics HyperRecoTask](https://github.com/AliceO2Group/O2Physics/blob/master/PWGLF/TableProducer/Nuspex/hyperRecoTask.cxx).
In the supplied MC, all 11,349 unique two-body mothers already satisfy
`|y_gen| < 1` (maximum observed `|y_gen|` is about 0.99998), so this cut does
not change the efficiency. Within 2–10 GeV/c, 9,223 are generated, 1,447
have a reconstructed candidate before the configured candidate cuts, and
460 remain found after those cuts. The plotted quantity includes reconstruction
and candidate-selection losses.

On the supplied files, the selected samples contain 45,292 data candidates
(484 tracked) and 462 MC candidates (198 tracked). The output graph contains
five points for each sample. The last data ratio is zero under the configured
two-standard-error reporting threshold.

## Hypertriton corrected spectrum (tracked and all found)

```bash
python3 cross_section_h3l.py                                            # 0-10%: configs/cross_section_h3l.yaml
python3 cross_section_h3l.py --config configs/cross_section_h3l_0_90.yaml  # 0-90%
```

`cross_section_h3l.yaml` follows the `tracking_efficiency_h3l.yaml` template,
with two new sections, `centrality:` and `corrections:`. The data signal comes from the
same fits as the tracking-efficiency script (`fit_sample`), with the additional cut
`fCentralityFT0C` in [0, 10). For each class c (tracked, all found):

    1/N_ev d2N/(dy dpT) = S_c / (N_ev * BR * Dy * DpT * eff_c * 2)

| Correction | Value | Source |
|---|---|---|
| N_ev | 1.14075e9 (0–10%) | integral of `hyper-reco-task/hCentFT0C` bins [0,10) in `inputs/h3l/data/AnalysisResults.root` (filled after the full event selection) |
| BR | 0.25 | config |
| Dy | 2 | \|y_gen\| < 1 |
| DpT | bin width | `pt_edges` |
| eff_c | reco_c / generated | MC truth counting (see below) |
| 2 | matter + antimatter | data and MC sum both: the result is the per-species yield |

Efficiency: generated = unique `fIsSignal && fIsTwoBodyDecay` mothers with
\|y_gen\| < 1, `fIsSurvEvSel`, and centrality of their reconstructed collision in 0–10%.
Mothers whose collision was not reconstructed (centrality −1) are therefore excluded.
This assumes full collision-reconstruction efficiency in 0–10%. Reco_c = those
mothers with at least one truth-matched candidate passing the cuts (tracked: with
`fTrackedClSize > 0`). Numerator and denominator are binned in |gen pT|.
Errors combine the fit-yield and binomial efficiency errors in quadrature. The
tracked/all ratio treats the two spectra as independent (they are correlated).

Outputs (per class, named after the config `output`, e.g. `cross_section_cent0_10`): `results/h3l/cross_section_cent0_10.root` (`hSpectrum_tracked`, `hSpectrum_all`,
`hRatioTrackedOverAll`, `corrections/` with every factor and the raw signals and efficiencies, `mc/` truth
counts, `data/fit/`), `results/h3l/cross_section_cent0_10.png`,
`results/h3l/cross_section_cent0_10.txt` (per-bin correction table) and fit panels in
`results/h3l/cross_section_cent0_10_fit_panels/`. For another class, copy the config and change `centrality.range` and `output`.

Caveat for wide classes (0-90%): the efficiency is averaged with the MC centrality distribution of
generated mothers, which is much more peripheral than the data signal (3% vs ~30% in 0-10%).
Since the efficiency drops towards central events, the 0-90% efficiency is biased high and the yield low.

`utils.fit_mass` now also refits (Strategy 2 + Hesse) when MINUIT reports
EDM > 1e-3. Before this change, the 6–10 GeV/c all-found fit stopped with
EDM = 0.09, and its yield error was unreliable (500 ± 350 instead of ± 66).
