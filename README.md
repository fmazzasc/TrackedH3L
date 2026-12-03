# Tracking efficiency and hypertriton spectra

```
tracking_efficiency.py       Xi/Omega tracking efficiency
tracking_efficiency_h3l.py   hypertriton tracking efficiency (data vs MC)
cross_section_h3l.py         hypertriton corrected spectrum, tracked and all found
utils.py                     shared helpers: make_chain, fit_mass, read_event_count
configs/                     YAML configs (paths relative to configs/)
inputs/                      AO2D + AnalysisResults: xi_omega/, h3l/data/, h3l/mc/   [git-ignored]
results/                     ROOT files, PNGs, logs: xi_omega/, h3l/                 [git-ignored]
```

Requires PyROOT and PyYAML. Each script defaults to its config in `configs/`; use `--config` to override.

```bash
python3 tracking_efficiency.py
python3 tracking_efficiency_h3l.py            # --redraw-comparison: redraw from saved output only
python3 cross_section_h3l.py                  # 0-10%
python3 cross_section_h3l.py --config configs/cross_section_h3l_0_90.yaml   # 0-90%, finer pT bins
```

## Signal extraction

Each pT bin gets a binned extended RooFit fit, with a Crystal Ball signal (tails fixed:
alpha = 1.5, n = 3). The background is exponential for Xi/Omega and a pol2 Bernstein for
h3l data; h3l MC is fitted with signal only. A fit is redone with Strategy 2 + Hesse if its
status, covariance or EDM (> 1e-3) is bad. For h3l data, yields at or below 2 sigma are
reported as zero. Fit frames and results are saved under `<sample>/fit/`, with PNG panels
next to the output.

## Tracking efficiency

- **Xi/Omega:** tracked / (tracked + nontracked / `nontracked_sampling_fraction`), from fitted yields.
- **h3l:** fitted tracked (`fTrackedClSize > 0`) / fitted all found, for data and MC, plus their
  data/MC ratio. Mass and pT are rebuilt from the He3 and pi momenta. `fAvgClusterSizeHe` is the
  mean of the nonzero He3 ITS cluster sizes. The script also makes a truth-based MC plot of
  found/generated and tracked/generated, counting each generated two-body mother once
  (|y_gen| < 1, matter + antimatter). It also writes He3 QA plots to `results/h3l/qa/`.

## Hypertriton corrected spectrum

    1/N_ev d2N/(dy dpT) = S / (N_ev * BR * Dy * DpT * eff * 2)

| Factor | Value |
|---|---|
| S | fitted data yield, tracked or all found, in the centrality class (`fCentralityFT0C`) |
| N_ev | integral of `hyper-reco-task/hCentFT0C` over the class (after full event selection) |
| BR | 0.25 |
| Dy | 2 (\|y_gen\| < 1) |
| eff | MC reco (truth matched, after cuts) / generated, in \|gen pT\| bins. Generated = unique two-body mothers with \|y_gen\| < 1, `fIsSurvEvSel`, and the centrality of the reconstructed collision in the class |
| 2 | matter + antimatter, giving the per-species yield |

Errors add the fit and binomial efficiency errors in quadrature. The tracked/all ratio treats the
two spectra as independent. Every factor is saved in `corrections/`, and the per-bin table goes to
`<output>.txt`. To add a class, copy a config and change `centrality.range` and `output`.

Caveat: in wide classes such as 0-90%, the efficiency follows the MC centrality distribution,
which is much more peripheral than the data signal. The efficiency is therefore biased high and
the yield low.
