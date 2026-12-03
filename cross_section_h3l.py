#!/usr/bin/env python3
"""Hypertriton corrected pT spectrum for tracked and all-found candidates.

For each pT bin and candidate class c (tracked, all found):

    d2N/(dy dpT) = S_c / (N_ev * BR * Dy * DpT * eff_c * f_matter+antimatter)

  S_c     fitted data signal (same signal extraction as tracking_efficiency_h3l.py)
  N_ev    selected events in the centrality class (AnalysisResults)
  BR      branching ratio of H3L -> 3He pi (two body)
  Dy      rapidity window, 2 * |y_gen|max
  DpT     pT bin width
  eff_c   MC (reconstructed c, truth matched, after cuts) / generated, |y_gen| < max
  f       2: data and MC sum matter and antimatter -> per-species yield
"""
import argparse
import copy
import math
from array import array
from pathlib import Path

import ROOT
import yaml

ROOT.gROOT.SetBatch(True)

from tracking_efficiency_h3l import read_config, fit_sample, draw_fit_panels, prepare_frame
from utils import make_chain

CLASSES = (("tracked", "hSignalTracked", "Tracked"),
           ("all", "hSignalAll", "All found"))


def centrality_cut(cent_cfg):
    low, high = map(float, cent_cfg["range"])
    return f"{cent_cfg['column']} >= {low} && {cent_cfg['column']} < {high}"


def read_events(analysis_results, histogram_path, cent_cfg):
    """Integrate the event-centrality histogram over [low, high)."""
    source = ROOT.TFile.Open(str(analysis_results))
    if not source or source.IsZombie():
        raise OSError(f"Cannot open {analysis_results}")
    histogram = source.Get(histogram_path)
    if not histogram or not histogram.InheritsFrom("TH1"):
        raise ValueError(f"Missing {histogram_path} in {analysis_results}")
    low, high = map(float, cent_cfg["range"])
    axis = histogram.GetXaxis()
    first, last = axis.FindBin(low), axis.FindBin(high) - 1
    if not (math.isclose(axis.GetBinLowEdge(first), low)
            and math.isclose(axis.GetBinUpEdge(last), high)):
        raise ValueError(f"Centrality range {low}-{high} not aligned with {histogram_path} binning")
    count = histogram.Integral(first, last)
    source.Close()
    return count


def mc_efficiency(cfg, input_path, edges, cent_cfg, rapidity_max):
    """Count each generated two-body mother once (matter + antimatter).

    Generated: fIsSignal && fIsTwoBodyDecay, |y_gen| < max, event selection and
    centrality of the (reconstructed) collision in the class.
    Reconstructed: same mothers with >= 1 truth-matched candidate passing the cuts
    (tracked: such a candidate with fTrackedClSize > 0). All binned in |gen pT|.
    """
    chain = make_chain(input_path, cfg["tree"])
    pt = cfg["generated_pt_column"]
    mass = float(cfg["generated_mass"])
    truth = f"{cfg['signal_column']} && {cfg['two_body_column']}"
    event = f"{cfg['event_selection_column']} && {centrality_cut(cent_cfg)}"
    # fGenPt carries the charge sign; rapidity needs |pT|.
    rapidity = (f"asinh(abs(double({pt}))*sinh(double(fGenEta))"
                f"/sqrt({mass}*{mass}+double({pt})*double({pt})))")
    identity = ("fRunNumber", pt, "fGenPhi", "fGenEta", "fGenXDecVtx", "fGenYDecVtx", "fGenZDecVtx")

    def truth_frame(df):
        return (df.Filter(truth).Filter(event)
                .Define("yGen", rapidity).Filter(f"abs(yGen) < {rapidity_max}"))

    gen_rows = truth_frame(ROOT.RDataFrame(chain)).AsNumpy(list(identity))
    reco_rows = truth_frame(prepare_frame(ROOT.RDataFrame(chain), cfg)).AsNumpy(
        [*identity, cfg["tracked_column"]])

    def keys(rows):
        return list(zip(*(rows[c].tolist() for c in identity)))

    generated = {key: abs(key[1]) for key in keys(gen_rows)}
    found, tracked = set(), set()
    for key, tracked_size in zip(keys(reco_rows), reco_rows[cfg["tracked_column"]].tolist()):
        if key not in generated:
            raise ValueError("Selected MC candidate has no generated two-body mother")
        found.add(key)
        if tracked_size > 0:
            tracked.add(key)
    print(f"MC {cent_cfg['range']} %: generated={len(generated)}, found={len(found)}, "
          f"tracked={len(tracked)}", flush=True)

    histograms = {name: ROOT.TH1D(name, ";p_{T}^{gen} (GeV/c);Counts", len(edges) - 1, edges)
                  for name in ("hGenerated", "hRecoAll", "hRecoTracked")}
    for key, gen_pt in generated.items():
        histograms["hGenerated"].Fill(gen_pt)
        if key in found:
            histograms["hRecoAll"].Fill(gen_pt)
        if key in tracked:
            histograms["hRecoTracked"].Fill(gen_pt)
    for sample, name in (("all", "hRecoAll"), ("tracked", "hRecoTracked")):
        eff = ROOT.TH1D(f"hEff_{sample}", f";p_{{T}} (GeV/c);#varepsilon_{{{sample}}} = reco / generated",
                        len(edges) - 1, edges)
        for i in range(1, len(edges)):
            g = histograms["hGenerated"].GetBinContent(i)
            if g > 0:
                e = histograms[name].GetBinContent(i) / g
                eff.SetBinContent(i, e)
                eff.SetBinError(i, math.sqrt(e * (1 - e) / g))
        histograms[eff.GetName()] = eff
    return histograms


def draw_spectra(output, spectra, edges, cent_cfg, label, png_path):
    ROOT.gStyle.SetOptStat(0)
    canvas = ROOT.TCanvas("cSpectrum", "Hypertriton corrected spectrum", 900, 850)
    upper = ROOT.TPad("specUpper", "", 0., 0.32, 1., 1.)
    lower = ROOT.TPad("specLower", "", 0., 0., 1., 0.32)
    for pad in (upper, lower):
        pad.SetLeftMargin(0.18)
        pad.SetRightMargin(0.05)
    upper.SetBottomMargin(0.02)
    lower.SetTopMargin(0.03)
    lower.SetBottomMargin(0.30)
    upper.SetLogy()
    upper.Draw()
    lower.Draw()

    upper.cd()
    values = [spectra[s].GetBinContent(i) for s, _, _ in CLASSES for i in range(1, len(edges))]
    positive = [v for v in values if v > 0]
    axis = ROOT.TH1D("spectrumAxis",
                     ";;#frac{1}{N_{ev}} #frac{d^{2}N}{dy dp_{T}} (GeV/c)^{-1}",
                     len(edges) - 1, edges)
    axis.SetMinimum(min(positive) / 10 if positive else 1e-9)
    axis.SetMaximum(max(positive) * 10 if positive else 1.)
    axis.GetYaxis().SetTitleOffset(1.9)
    axis.GetXaxis().SetLabelSize(0.)
    axis.SetStats(0)
    axis.Draw("AXIS")
    legend = ROOT.TLegend(0.50, 0.68, 0.90, 0.88)
    legend.SetBorderSize(0)
    legend.SetTextSize(0.034)
    low, high = cent_cfg["range"]
    legend.SetHeader(f"{label}, {low:g}-{high:g}% FT0C, (H+#bar{{H}})/2", "C")
    styles = {"tracked": (ROOT.kRed + 1, 24), "all": (ROOT.kAzure + 2, 20)}
    keep = []
    for sample, _, title in CLASSES:
        color, marker = styles[sample]
        histogram = spectra[sample]
        histogram.SetMarkerStyle(marker)
        histogram.SetMarkerColor(color)
        histogram.SetLineColor(color)
        histogram.SetLineWidth(2)
        histogram.SetStats(0)
        histogram.Draw("E1 SAME")
        legend.AddEntry(histogram, title, "lep")
    legend.Draw()

    lower.cd()
    ratio = spectra["tracked"].Clone("hRatioTrackedOverAll")
    ratio.Divide(spectra["all"])  # errors treated as independent (they are correlated)
    ratio.SetTitle(";p_{T} (GeV/c);Tracked / All")
    ratio.SetMarkerColor(ROOT.kBlack)
    ratio.SetLineColor(ROOT.kBlack)
    ratio.SetMarkerStyle(20)
    peak = max([ratio.GetBinContent(i) + ratio.GetBinError(i) for i in range(1, len(edges))] + [1.])
    ratio.SetMinimum(0.)
    ratio.SetMaximum(1.25 * peak)
    for ax, title_size, label_size in ((ratio.GetYaxis(), 0.09, 0.08), (ratio.GetXaxis(), 0.11, 0.09)):
        ax.SetTitleSize(title_size)
        ax.SetLabelSize(label_size)
    ratio.GetYaxis().SetTitleOffset(0.85)
    ratio.GetYaxis().SetNdivisions(505)
    ratio.SetStats(0)
    ratio.Draw("E1")
    unity = ROOT.TLine(edges[0], 1., edges[-1], 1.)
    unity.SetLineStyle(2)
    unity.SetLineColor(ROOT.kGray + 2)
    unity.Draw()
    keep.extend([ratio, unity])
    output.cd()
    ratio.Write()
    canvas.Write()
    canvas.SaveAs(str(png_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    default_config = Path(__file__).resolve().parent / "configs" / "cross_section_h3l.yaml"
    parser.add_argument("--config", default=str(default_config))
    parser.add_argument("--output", help="Override the output path in the config")
    args = parser.parse_args()
    config_path = Path(args.config).resolve()
    configs, output_path = read_config(config_path)
    with config_path.open() as stream:
        raw = yaml.safe_load(stream)
    if args.output:
        output_path = Path(args.output).resolve()
    cent_cfg = raw["centrality"]
    corr = raw["corrections"]
    edges = configs["data"][2]
    branching_ratio = float(corr["branching_ratio"])
    rapidity_max = float(corr["rapidity_max"])
    delta_y = 2 * rapidity_max
    matter_antimatter = float(corr["matter_antimatter_factor"])
    n_events = read_events((config_path.parent / corr["event_counter_file"]).resolve(),
                           corr["event_counter"], cent_cfg)
    low, high = cent_cfg["range"]

    ROOT.TH1.AddDirectory(False)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output = ROOT.TFile.Open(str(output_path), "RECREATE")
    if not output or output.IsZombie():
        raise OSError(f"Cannot create {output_path}")
    try:
        # Data signal: identical fits to tracking_efficiency_h3l.py, plus centrality cut.
        data_cfg, data_input, _, min_significance = configs["data"]
        data_cfg = copy.deepcopy(data_cfg)
        data_cfg["cuts"] = [*data_cfg["cuts"], centrality_cut(cent_cfg)]
        signals, invalid = fit_sample("data", data_cfg, data_input, edges, min_significance, output)
        draw_fit_panels(output, "data", edges, output_path.with_name(f"{output_path.stem}_fit_panels"))

        # MC efficiency, centrality and event selection applied to the generated mothers.
        mc_cfg = copy.deepcopy(configs["mc"][0])
        mc_cfg["cuts"] = [*mc_cfg["cuts"], centrality_cut(cent_cfg)]
        efficiency = mc_efficiency(mc_cfg, configs["mc"][1], edges, cent_cfg, rapidity_max)
        mc_directory = output.mkdir("mc")
        mc_directory.cd()
        for histogram in efficiency.values():
            histogram.Write()

        spectra = {}
        lines = [
            f"Hypertriton corrected spectrum, {cent_cfg['column']} {low:g}-{high:g}%",
            "d2N/(dy dpT) = S / (N_ev * BR * Dy * DpT * eff * f_m+am)",
            f"  N_ev   = {n_events:.6g}   ({corr['event_counter']}, bins {low:g}-{high:g}%)",
            f"  BR     = {branching_ratio:g}",
            f"  Dy     = {delta_y:g}   (|y_gen| < {rapidity_max:g})",
            f"  f_m+am = {matter_antimatter:g}   (matter + antimatter summed -> divide by {matter_antimatter:g})",
            "  eff    = MC reco (truth matched, after cuts) / MC generated, binned in |gen pT|",
            "  error  = fit-yield (stat) and MC-efficiency errors added in quadrature",
            "",
        ]
        header = (f"{'class':8s} {'pT bin':>9s} {'S':>14s} {'DpT':>5s} {'eff':>16s} "
                  f"{'1/N d2N/dydpT':>26s}")
        lines.append(header)
        common_factor = n_events * branching_ratio * delta_y * matter_antimatter
        for sample, signal_name, _ in CLASSES:
            spectrum = ROOT.TH1D(f"hSpectrum_{sample}",
                                 ";p_{T} (GeV/c);1/N_{ev} d^{2}N/(dy dp_{T}) (GeV/c)^{-1}",
                                 len(edges) - 1, edges)
            spectrum.SetStats(0)
            eff_hist = efficiency[f"hEff_{sample}"]
            for i in range(1, len(edges)):
                s = signals[signal_name].GetBinContent(i)
                s_err = signals[signal_name].GetBinError(i)
                e = eff_hist.GetBinContent(i)
                e_err = eff_hist.GetBinError(i)
                width = spectrum.GetBinWidth(i)
                value = error = 0.
                if s > 0 and e > 0:
                    value = s / (common_factor * width * e)
                    error = value * math.hypot(s_err / s, e_err / e)
                spectrum.SetBinContent(i, value)
                spectrum.SetBinError(i, error)
                lines.append(f"{sample:8s} {edges[i-1]:4g}-{edges[i]:<4g} {s:8.1f}+-{s_err:<5.1f} "
                             f"{width:5g} {e:.4f}+-{e_err:.4f} {value:12.4e}+-{error:.3e}")
            spectra[sample] = spectrum

        # Store every correction explicitly.
        output.cd()
        factors = output.mkdir("corrections")
        factors.cd()
        for name, value in (("nEvents", n_events), ("branchingRatio", branching_ratio),
                            ("deltaY", delta_y), ("matterAntimatterFactor", matter_antimatter)):
            ROOT.TParameter("double")(name, value).Write()
        for sample, signal_name, _ in CLASSES:
            signals[signal_name].Clone(f"hRawSignal_{sample}").Write()
            efficiency[f"hEff_{sample}"].Write()
        output.cd()
        for spectrum in spectra.values():
            spectrum.Write()
        summary = "\n".join(lines)
        ROOT.TObjString(summary).Write("correctionSummary")
        ROOT.TObjString(yaml.safe_dump(raw)).Write("configuration")
        draw_spectra(output, spectra, edges, cent_cfg, configs["data"][0].get("legend_label", "Data"),
                     output_path.with_suffix(".png"))
    finally:
        output.Close()
    print("\n" + summary, flush=True)
    output_path.with_suffix(".txt").write_text(summary + "\n")
    print(f"Saved {output_path}; invalid data fit bins: {invalid}", flush=True)
    return 2 if invalid else 0


if __name__ == "__main__":
    raise SystemExit(main())
