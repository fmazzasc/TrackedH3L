#!/usr/bin/env python3
"""Hypertriton tracking efficiency from tracked and all-found mass spectra."""
import argparse
import math
from array import array
from pathlib import Path

import ROOT
import yaml

ROOT.EnableImplicitMT()
ROOT.gROOT.SetBatch(True)

# Shared tree-reading and RooFit helpers; selections remain species-specific.
from utils import make_chain, fit_mass


def prepare_frame(df, cfg):
    if cfg.get("reco_column"):
        df = df.Filter(cfg["reco_column"])
    # The producer stores physical He3 momentum (already charge corrected).
    definitions = {
        "hePx": "double(fPtHe3)*cos(fPhiHe3)",
        "hePy": "double(fPtHe3)*sin(fPhiHe3)",
        "hePz": "double(fPtHe3)*sinh(fEtaHe3)",
        "piPx": "double(fPtPi)*cos(fPhiPi)",
        "piPy": "double(fPtPi)*sin(fPhiPi)",
        "piPz": "double(fPtPi)*sinh(fEtaPi)",
        "heE": "sqrt(hePx*hePx+hePy*hePy+hePz*hePz+2.808391607*2.808391607)",
        "piE": "sqrt(piPx*piPx+piPy*piPy+piPz*piPz+0.13957039*0.13957039)",
        "hypPx": "hePx+piPx",
        "hypPy": "hePy+piPy",
        "hypPz": "hePz+piPz",
        "hypP": "sqrt(hypPx*hypPx+hypPy*hypPy+hypPz*hypPz)",
        "hypPt": "hypot(hypPx,hypPy)",
        "hypMass": "sqrt(std::max(0.,(heE+piE)*(heE+piE)-hypP*hypP))",
        "dx": "double(fXDecVtx)",
        "dy": "double(fYDecVtx)",
        "dz": "double(fZDecVtx)",
        "decayLength": "sqrt(dx*dx+dy*dy+dz*dz)",
        "hypRadius": "hypot(dx,dy)",
        "hypCosPA": "decayLength*hypP > 0 ? (dx*hypPx+dy*hypPy+dz*hypPz)/(decayLength*hypP) : -2.",
    }
    for name, expression in definitions.items():
        df = df.Define(name, expression)
    if cfg.get("he3_cluster_sizes_column"):
        # Match HyperRoutine's fAvgClusterSizeHe: mean of nonzero ITS layer sizes.
        column = cfg["he3_cluster_sizes_column"]
        ROOT.gInterpreter.Declare("""
            #ifndef H3L_MEAN_ITS_CLUSTER_SIZE_DEFINED
            #define H3L_MEAN_ITS_CLUSTER_SIZE_DEFINED
            double h3lMeanITSClusterSize(unsigned int packed) {
                unsigned int sum = 0, layers = 0;
                for (int layer = 0; layer < 7; ++layer) {
                    unsigned int size = (packed >> (4 * layer)) & 0xf;
                    if (size) { sum += size; ++layers; }
                }
                return layers ? double(sum) / layers : 0.;
            }
            #endif
        """)
        df = df.Define("fAvgClusterSizeHe", f"h3lMeanITSClusterSize({column})")
    for cut in cfg.get("cuts", []):
        df = df.Filter(cut)
    return df


def read_config(config_path):
    with config_path.open() as stream:
        cfg = yaml.safe_load(stream)
    edges = array("d", map(float, cfg["pt_edges"]))
    if len(edges) < 2 or any(not math.isfinite(x) for x in edges) or any(
            b <= a for a, b in zip(edges, edges[1:])):
        raise ValueError("Invalid pT edges")
    common = {key: cfg[key] for key in ("tracked_column", "cuts")}
    configs = {}
    for label in ("data", "mc"):
        sample_cfg = {**common, **cfg[label]}
        fit_cfg = sample_cfg["fit"]
        if (fit_cfg["mass_bins"] < 1 or not fit_cfg["mass_range"][0]
                < fit_cfg["mass"] < fit_cfg["mass_range"][1]):
            raise ValueError(f"Invalid {label} mass fit range or binning")
        mean_half_width = float(fit_cfg.get("mean_half_width", 0.008))
        if not 0 < mean_half_width < min(fit_cfg["mass"] - fit_cfg["mass_range"][0],
                                          fit_cfg["mass_range"][1] - fit_cfg["mass"]):
            raise ValueError(f"Invalid {label} signal mean window")
        min_significance = float(fit_cfg.get("min_signal_significance", 0))
        if not math.isfinite(min_significance) or min_significance < 0:
            raise ValueError(f"Invalid {label} min_signal_significance")
        input_path = (config_path.parent / sample_cfg["input"]).resolve()
        configs[label] = (sample_cfg, input_path, edges, min_significance)
    output_path = (config_path.parent / cfg["output"]).resolve()
    return configs, output_path


def fit_sample(label, cfg, input_path, edges, min_significance, output):
    fit_cfg = cfg["fit"]
    chain = make_chain(input_path, cfg["tree"])
    df = prepare_frame(ROOT.RDataFrame(chain), cfg)
    tracked = cfg["tracked_column"]
    samples = {"all": df,
               "tracked": df.Filter(f"{tracked} > 0")}
    counts = {sample: frame.Count() for sample, frame in samples.items()}
    booked = {}
    for i, (low, high) in enumerate(zip(edges, edges[1:]), 1):
        for sample, frame in samples.items():
            selected = frame.Filter(f"hypPt >= {low} && hypPt < {high}")
            name = f"hMass_{label}_{sample}_pt{i}"
            booked[i, sample] = selected.Histo1D(
                (name, f"{sample}, {low:g} <= pT < {high:g};Mass (GeV/c^{{2}});Candidates",
                 fit_cfg["mass_bins"], *fit_cfg["mass_range"]), "hypMass")
    # All actions booked before the single tree scan.
    for handle in booked.values():
        handle.GetValue()
    print(f"{label} selected candidates:", {k: v.GetValue() for k, v in counts.items()}, flush=True)

    invalid = []
    directory = output.mkdir(label)
    fit_directory = directory.mkdir("fit")
    histograms = {
        name: ROOT.TH1D(name, f";p_{{T}} (GeV/c);{name}", len(edges) - 1, edges)
        for name in ("hTrackingEff", "hSignalTracked", "hSignalAll", "hFitValid")
    }
    for i in range(1, len(edges)):
        yields = {sample: fit_mass(booked[i, sample].GetValue(), fit_cfg,
                                  f"{label}_{sample}_pt{i}", fit_directory)
                  for sample in samples}
        for sample, result in yields.items():
            if result is None and booked[i, sample].GetValue().Integral() == 0:
                yields[sample] = (0., 0.)
        for sample, result in yields.items():
            if result is not None and result[0] <= min_significance * result[1]:
                print(f"{label}_{sample}_pt{i}: signal below {min_significance:g} sigma; using zero", flush=True)
                yields[sample] = (0., 0.)
        for sample, name in (("tracked", "hSignalTracked"), ("all", "hSignalAll")):
            value, error = yields[sample] if yields[sample] is not None else (0., 0.)
            histograms[name].SetBinContent(i, value)
            histograms[name].SetBinError(i, error)
        efficiency, error = 0., 0.
        if yields["tracked"] is not None and yields["all"] is not None:
            t, _ = yields["tracked"]
            found, found_error = yields["all"]
            if t == 0 or found == 0:
                histograms["hFitValid"].SetBinContent(i, 1)
            elif 0 < t <= found:
                efficiency = t / found
                # The tracked sample is contained in found. Use the fitted
                # found yield/error as an effective binomial sample size.
                error = math.sqrt(efficiency * (1 - efficiency)) * found_error / found
                histograms["hFitValid"].SetBinContent(i, 1)
        histograms["hTrackingEff"].SetBinContent(i, efficiency)
        histograms["hTrackingEff"].SetBinError(i, error)
        print(f"{label} pT bin {i}: efficiency = {efficiency:.5g} +/- {error:.5g}", flush=True)
        if not histograms["hFitValid"].GetBinContent(i):
            invalid.append(i)
    directory.cd()
    for histogram in histograms.values():
        histogram.Write()
    ROOT.TObjString(yaml.safe_dump(cfg)).Write("configuration")
    return histograms, invalid


def draw_fit_panels(output, label, edges, png_directory):
    fit_directory = output.Get(label).Get("fit")
    png_directory.mkdir(parents=True, exist_ok=True)
    for i, (low, high) in enumerate(zip(edges, edges[1:]), 1):
        canvas = ROOT.TCanvas(f"cFit_{label}_pt{i}", f"{label}: {low:g}-{high:g} GeV/c",
                              1100, 500)
        canvas.Divide(2, 1)
        keep_alive = []
        for pad_number, sample in enumerate(("all", "tracked"), 1):
            pad = canvas.cd(pad_number)
            pad.SetLeftMargin(0.12)
            pad.SetBottomMargin(0.12)
            frame = fit_directory.Get(f"frame_{label}_{sample}_pt{i}")
            if frame:
                frame.SetTitle(f"{label.upper()} {sample}: {low:g} < p_{{T}} < {high:g} GeV/c")
                frame.Draw()
                keep_alive.append(frame)
            else:
                label_text = ROOT.TLatex()
                label_text.SetNDC(True)
                label_text.DrawLatex(0.25, 0.5, f"{sample}: no entries")
                keep_alive.append(label_text)
        canvas.Update()
        fit_directory.cd()
        canvas.Write()
        canvas.SaveAs(str(png_directory / f"{label}_pt{i}.png"))
        canvas.Close()


def draw_data_qa(cfg, input_path, edges, output, png_directory):
    """He3 QA for nontracked, sideband, and tracked data candidates."""
    df = prepare_frame(ROOT.RDataFrame(make_chain(input_path, cfg["tree"])), cfg)
    nontracked = df.Filter(f"{cfg['tracked_column']} <= 0")
    mass = cfg["fit"]["mass"]
    mass_low, mass_high = cfg["fit"]["mass_range"]
    sideband = nontracked.Filter(
        f"hypMass >= {mass_low} && hypMass < {mass_high} && abs(hypMass - {mass}) >= 0.015")
    frames = (("nontracked", nontracked, "Nontracked, all masses"),
              ("sideband", sideband, "Nontracked, mass sidebands"),
              ("tracked", df.Filter(f"{cfg['tracked_column']} > 0"), "Tracked, all masses"))
    observables = (("nSigmaTPC", "fNSigmaHe", "He3 TPC n#sigma", 100, -10., 10.),
                   ("clusterSize", "fAvgClusterSizeHe", "He3 mean ITS cluster size", 60, 0., 15.))
    booked = {}
    for tag, column, title, ybins, ymin, ymax in observables:
        for category, frame, _ in frames:
            name = f"hQA_{tag}_{category}"
            booked[tag, category] = frame.Histo2D(
                (name, f";p_{{T}}(hypertriton) (GeV/c);{title}",
                 80, edges[0], edges[-1], ybins, ymin, ymax), "hypPt", column)
    png_directory.mkdir(parents=True, exist_ok=True)
    qa_directory = output.Get("data").mkdir("qa")
    ROOT.gStyle.SetOptStat(0)
    for tag, _, title, _, _, _ in observables:
        canvas = ROOT.TCanvas(f"cQA_{tag}", title, 1500, 500)
        canvas.Divide(3, 1)
        lines = []
        for index, (category, _, heading) in enumerate(frames, 1):
            histogram = booked[tag, category].GetValue()
            histogram.SetTitle(f"{heading};p_{{T}}(hypertriton) (GeV/c);{title}")
            pad = canvas.cd(index)
            pad.SetLeftMargin(0.14)
            pad.SetRightMargin(0.14)
            pad.SetBottomMargin(0.12)
            pad.SetLogz()
            histogram.SetStats(0)
            histogram.Draw("COLZ")
            line = ROOT.TLine(edges[1], histogram.GetYaxis().GetXmin(),
                              edges[1], histogram.GetYaxis().GetXmax())
            line.SetLineColor(ROOT.kRed + 1)
            line.SetLineWidth(2)
            line.Draw()
            lines.append(line)
            qa_directory.cd()
            histogram.Write()
        qa_directory.cd()
        canvas.Write()
        canvas.SaveAs(str(png_directory / f"data_{tag}_vs_pt.png"))
        canvas.Close()


def draw_mc_generated_efficiencies(cfg, input_path, edges, output, png_path):
    """Count each generated two-body mother once, including antimatter."""
    if not cfg.get("reco_column"):
        raise ValueError("MC generated efficiencies require a reconstructed-row filter")
    chain = make_chain(input_path, cfg["tree"])
    pt_column = cfg["generated_pt_column"]
    max_rapidity = float(cfg["generated_abs_rapidity_max"])
    generated_mass = float(cfg["generated_mass"])
    if not math.isfinite(max_rapidity) or max_rapidity <= 0 or not math.isfinite(generated_mass) or generated_mass <= 0:
        raise ValueError("Invalid generated rapidity cut or hypertriton mass")
    truth_cut = f"{cfg['signal_column']} && {cfg['two_body_column']}"
    identity_columns = ("fRunNumber", pt_column, "fGenPhi", "fGenEta",
                        "fGenXDecVtx", "fGenYDecVtx", "fGenZDecVtx")
    generated_rows = ROOT.RDataFrame(chain).Filter(truth_cut).AsNumpy(list(identity_columns))
    selected_rows = (prepare_frame(ROOT.RDataFrame(chain), cfg)
                     .Filter(truth_cut)
                     .AsNumpy([*identity_columns, cfg["tracked_column"]]))

    def identity(rows, index):
        return tuple(rows[column][index].item() for column in identity_columns)

    def in_generated_rapidity_range(rows, index):
        # fGenPt carries the hypertriton charge sign; rapidity needs |pT|.
        pt = abs(float(rows[pt_column][index]))
        eta = float(rows["fGenEta"][index])
        pz = pt * math.sinh(eta)
        rapidity = math.asinh(pz / math.hypot(generated_mass, pt))
        return math.isfinite(rapidity) and abs(rapidity) < max_rapidity

    generated = {}
    for index in range(len(generated_rows[pt_column])):
        if not in_generated_rapidity_range(generated_rows, index):
            continue
        key = identity(generated_rows, index)
        generated[key] = float(generated_rows[pt_column][index])
    found = set()
    tracked = set()
    for index in range(len(selected_rows[pt_column])):
        if not in_generated_rapidity_range(selected_rows, index):
            continue
        key = identity(selected_rows, index)
        if key not in generated:
            raise ValueError("Selected MC candidate has no generated two-body mother")
        found.add(key)
        if selected_rows[cfg["tracked_column"]][index] > 0:
            tracked.add(key)
    print(f"MC generated two-body mothers with |y| < {max_rapidity:g}: {len(generated)} "
          f"(matter={sum(pt > 0 for pt in generated.values())}, "
          f"antimatter={sum(pt < 0 for pt in generated.values())}); "
          f"found={len(found)}, tracked={len(tracked)}", flush=True)

    directory = output.Get("mc")
    histograms = {
        name: ROOT.TH1D(name, ";p_{T}^{gen} (GeV/c);Candidates", len(edges) - 1, edges)
        for name in ("hGeneratedTwoBody", "hGeneratedMatter", "hGeneratedAntimatter",
                     "hFoundTruth", "hTrackedTruth", "hFoundOverGenerated",
                     "hTrackedOverGenerated", "hGeneratedEffValid")
    }
    for key, signed_pt in generated.items():
        pt = abs(signed_pt)
        histograms["hGeneratedTwoBody"].Fill(pt)
        histograms["hGeneratedMatter" if signed_pt > 0 else "hGeneratedAntimatter"].Fill(pt)
        if key in found:
            histograms["hFoundTruth"].Fill(pt)
        if key in tracked:
            histograms["hTrackedTruth"].Fill(pt)

    graphs = {}
    for category, count_name, efficiency_name in (("found", "hFoundTruth", "hFoundOverGenerated"),
                                                   ("tracked", "hTrackedTruth", "hTrackedOverGenerated")):
        graph = ROOT.TGraphErrors()
        graph.SetName(f"g{category.capitalize()}OverGenerated")
        for i in range(1, len(edges)):
            denominator = histograms["hGeneratedTwoBody"].GetBinContent(i)
            numerator = histograms[count_name].GetBinContent(i)
            if denominator == 0:
                continue
            if numerator > denominator:
                raise ValueError(f"MC {category} count exceeds generated count in pT bin {i}")
            efficiency = numerator / denominator
            error = math.sqrt(efficiency * (1 - efficiency) / denominator)
            histograms[efficiency_name].SetBinContent(i, efficiency)
            histograms[efficiency_name].SetBinError(i, error)
            histograms["hGeneratedEffValid"].SetBinContent(i, 1)
            point = graph.GetN()
            graph.SetPoint(point, histograms[efficiency_name].GetBinCenter(i), efficiency)
            graph.SetPointError(point, histograms[efficiency_name].GetBinWidth(i) / 2, error)
        graphs[category] = graph

    directory.cd()
    for histogram in histograms.values():
        histogram.Write()
    for graph in graphs.values():
        graph.Write()

    canvas = ROOT.TCanvas("cMCEffGenerated", "MC efficiencies relative to generated", 900, 700)
    canvas.SetLeftMargin(0.13)
    canvas.SetBottomMargin(0.12)
    axis = ROOT.TH1D("mcGeneratedEfficiencyAxis", ";p_{T}^{gen} (GeV/c);Efficiency",
                     len(edges) - 1, edges)
    axis.SetMinimum(0.)
    highest = max((histograms[name].GetBinContent(i) + histograms[name].GetBinError(i)
                   for name in ("hFoundOverGenerated", "hTrackedOverGenerated")
                   for i in range(1, len(edges))), default=0.)
    axis.SetMaximum(min(1., max(0.05, highest * 1.3)))
    axis.GetYaxis().SetTitleOffset(1.5)
    axis.SetStats(0)
    axis.Draw("AXIS")
    rapidity_label = ROOT.TLatex()
    rapidity_label.SetNDC(True)
    rapidity_label.SetTextSize(0.035)
    rapidity_label.DrawLatex(0.18, 0.84, f"|#it{{y}}_{{gen}}| < {max_rapidity:g}")
    legend = ROOT.TLegend(0.52, 0.69, 0.88, 0.88)
    legend.SetBorderSize(0)
    legend.SetTextSize(0.033)
    legend.SetHeader(cfg.get("legend_label", "MC"), "C")
    for category, color, marker, title in (("found", ROOT.kAzure + 2, 20, "Found / generated"),
                                           ("tracked", ROOT.kRed + 1, 24, "Tracked / generated")):
        graph = graphs[category]
        graph.SetMarkerStyle(marker)
        graph.SetMarkerColor(color)
        graph.SetLineColor(color)
        graph.SetLineWidth(2)
        graph.Draw("P SAME")
        legend.AddEntry(graph, title, "lep")
    legend.Draw()
    output.cd()
    canvas.Write()
    canvas.SaveAs(str(png_path))


def draw_comparison(output, results, configs, edges, png_path):
    ROOT.gStyle.SetOptStat(0)
    canvas = ROOT.TCanvas("cTrackingEff", "Hypertriton tracking efficiency", 900, 850)
    upper = ROOT.TPad("effUpper", "Efficiencies", 0., 0.32, 1., 1.)
    lower = ROOT.TPad("effLower", "Data over MC", 0., 0., 1., 0.32)
    upper.SetLeftMargin(0.13)
    upper.SetRightMargin(0.05)
    upper.SetBottomMargin(0.02)
    lower.SetLeftMargin(0.13)
    lower.SetRightMargin(0.05)
    lower.SetTopMargin(0.03)
    lower.SetBottomMargin(0.30)
    upper.Draw()
    lower.Draw()

    upper.cd()
    axis = ROOT.TH1D("efficiencyAxis", ";;Tracked / All found", len(edges) - 1, edges)
    axis.SetMinimum(0.)
    axis.SetMaximum(1.)
    axis.GetYaxis().SetTitleOffset(1.5)
    axis.GetXaxis().SetLabelSize(0.)
    axis.SetStats(0)
    axis.Draw("AXIS")
    legend = ROOT.TLegend(0.48, 0.73, 0.88, 0.87)
    legend.SetBorderSize(0)
    legend.SetTextSize(0.034)
    graphs = []
    for label, color, marker in (("data", ROOT.kAzure + 2, 20),
                                 ("mc", ROOT.kRed + 1, 24)):
        histograms, _ = results[label]
        graph = ROOT.TGraphErrors()
        graph.SetName(f"gTrackingEff_{label}")
        for i in range(1, len(edges)):
            if histograms["hFitValid"].GetBinContent(i):
                j = graph.GetN()
                graph.SetPoint(j, axis.GetBinCenter(i), histograms["hTrackingEff"].GetBinContent(i))
                graph.SetPointError(j, axis.GetBinWidth(i) / 2,
                                    histograms["hTrackingEff"].GetBinError(i))
        graph.SetMarkerStyle(marker)
        graph.SetMarkerColor(color)
        graph.SetLineColor(color)
        graph.SetLineWidth(2)
        graph.Draw("P SAME")
        graphs.append(graph)
        output.Get(label).cd()
        graph.Write()
        default_label = "MC" if label == "mc" else "Data"
        legend.AddEntry(graph, configs[label][0].get("legend_label", default_label), "lep")
    legend.Draw()

    ratio = ROOT.TGraphErrors()
    ratio.SetName("gDataOverMCEff")
    ratio.SetTitle("Data / MC tracking efficiency")
    data = results["data"][0]
    mc = results["mc"][0]
    ratio_max = 1.
    for i in range(1, len(edges)):
        if not (data["hFitValid"].GetBinContent(i) and mc["hFitValid"].GetBinContent(i)):
            continue
        d = data["hTrackingEff"].GetBinContent(i)
        m = mc["hTrackingEff"].GetBinContent(i)
        if d <= 0 or m <= 0:
            continue
        d_err = data["hTrackingEff"].GetBinError(i)
        m_err = mc["hTrackingEff"].GetBinError(i)
        value = d / m
        error = math.hypot(d_err / m, d * m_err / (m * m))
        j = ratio.GetN()
        ratio.SetPoint(j, axis.GetBinCenter(i), value)
        ratio.SetPointError(j, axis.GetBinWidth(i) / 2, error)
        ratio_max = max(ratio_max, value + error)
    ratio.SetMarkerStyle(20)
    ratio.SetMarkerColor(ROOT.kBlack)
    ratio.SetLineColor(ROOT.kBlack)
    ratio.SetLineWidth(2)
    output.cd()
    ratio.Write("", ROOT.TObject.kOverwrite)

    lower.cd()
    ratio_axis = ROOT.TH1D("ratioAxis", ";p_{T} (GeV/c);Data / MC", len(edges) - 1, edges)
    ratio_axis.SetMinimum(0.)
    ratio_axis.SetMaximum(1.25 * ratio_max)
    ratio_axis.GetYaxis().SetTitleOffset(0.65)
    ratio_axis.GetYaxis().SetTitleSize(0.09)
    ratio_axis.GetYaxis().SetLabelSize(0.08)
    ratio_axis.GetXaxis().SetTitleSize(0.11)
    ratio_axis.GetXaxis().SetLabelSize(0.09)
    ratio_axis.GetXaxis().SetTitleOffset(1.05)
    ratio_axis.SetStats(0)
    ratio_axis.Draw("AXIS")
    unity = ROOT.TLine(edges[0], 1., edges[-1], 1.)
    unity.SetLineStyle(2)
    unity.SetLineColor(ROOT.kGray + 2)
    unity.Draw()
    ratio.Draw("P SAME")
    canvas.cd()
    output.cd()
    canvas.Write("", ROOT.TObject.kOverwrite)
    canvas.SaveAs(str(png_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_config = Path(__file__).resolve().parent / "configs" / "tracking_efficiency_h3l.yaml"
    parser.add_argument("--config", default=str(default_config))
    parser.add_argument("--output", help="Override the output path in the config")
    parser.add_argument("--redraw-comparison", action="store_true",
                        help="Redraw the efficiency canvas from an existing ROOT output")
    args = parser.parse_args()
    configs, configured_output = read_config(Path(args.config).resolve())
    edges = configs["data"][2]
    output_path = Path(args.output).resolve() if args.output else configured_output
    if output_path in (configs["data"][1], configs["mc"][1]):
        raise ValueError("Output must differ from both inputs")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    if args.redraw_comparison:
        output = ROOT.TFile.Open(str(output_path), "UPDATE")
        if not output or output.IsZombie():
            raise OSError(f"Cannot open existing {output_path}")
        try:
            results = {}
            for label in ("data", "mc"):
                histograms = {name: output.Get(f"{label}/{name}")
                              for name in ("hTrackingEff", "hFitValid")}
                if not all(histograms.values()):
                    raise ValueError(f"Missing efficiency histograms for {label} in {output_path}")
                results[label] = (histograms, [])
            draw_comparison(output, results, configs, edges, output_path.with_suffix(".png"))
        finally:
            output.Close()
        print(f"Updated comparison in {output_path}", flush=True)
        return 0
    output = ROOT.TFile.Open(str(output_path), "RECREATE")
    if not output or output.IsZombie():
        raise OSError(f"Cannot create {output_path}")
    try:
        results = {label: fit_sample(label, *configs[label], output)
                   for label in ("data", "mc")}
        for label in ("data", "mc"):
            draw_fit_panels(output, label, edges, output_path.parent / "fit_panels")
        draw_data_qa(configs["data"][0], configs["data"][1], edges,
                     output, output_path.parent / "qa")
        draw_comparison(output, results, configs, edges, output_path.with_suffix(".png"))
        draw_mc_generated_efficiencies(configs["mc"][0], configs["mc"][1], edges,
                                       output, output_path.with_name(output_path.stem + "_mc_generated.png"))
    finally:
        output.Close()
    invalid = {label: bins for label, (_, bins) in results.items() if bins}
    print(f"Saved {output_path}; invalid fit bins: {invalid}", flush=True)
    return 2 if invalid else 0


if __name__ == "__main__":
    raise SystemExit(main())
